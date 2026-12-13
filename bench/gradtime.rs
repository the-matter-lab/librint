//! librint autodiff benchmark + correctness harness. Rust only, no Python.
//!
//!   gradtime time <mol.txt>...   wall time of dHcoreg / dRg / dSg (min of N)
//!   gradtime fd   <mol.txt>...   central finite differences vs the analytic gradient
//!   gradtime fp   <mol.txt>...   FNV-1a fingerprint of dH / dR / dS
//!
//! Reps for `time` come from ADB_REPS (default 5).
//!
//! What is being differentiated: `utils::split` returns (s1, s2) bracketing the
//! basis *exponents and contraction coefficients* in `env` -- not the nuclear
//! coordinates. So env2 = env[s1..s2] and every gradient here is d/d(basis
//! parameter), with the density matrix P frozen at its converged value.
//!
//! Why `fd` is not optional: -Zautodiff=Enable,LooseTypes is mandatory for this
//! crate (without it Enzyme cannot deduce the type of the memsets in dscf::kin
//! and eri::eri_cart), and LooseTypes has silently produced a wrong gradient on
//! this codebase before. Bit-exactness alone does not catch it, and is not even
//! available for changes that let LLVM reassociate inside the reverse.

#![feature(autodiff)]
#![allow(non_snake_case)]

use std::hint::black_box;
use std::process::ExitCode;
use std::time::Instant;

use librint::dscf::{coords, dHcoreg, dRg, dSg, dSg_all, getF, gradenergy, gradenergy_all};
use librint::linalg::matmult;
use librint::scf::{angl, density, energyfast, integral1e, nmol, ATM_SLOTS};
use librint::utils::{read_basis, split};

struct Mol {
    name: String,
    atm: Vec<i32>,
    bas: Vec<i32>,
    env: Vec<f64>,
    /// env2 = env[s1..s2] -- the differentiated slice.
    s1: usize,
    s2: usize,
    nshells: usize,
    /// Converged density matrix, frozen for every gradient below.
    P: Vec<f64>,
}

impl Mol {
    fn n2(&self) -> usize {
        self.s2 - self.s1
    }
}

fn load(path: &str) -> Result<Mol, String> {
    let mut atm = Vec::new();
    let mut bas = Vec::new();
    let mut env = Vec::new();
    read_basis(path, &mut atm, &mut bas, &mut env).map_err(|e| format!("read_basis: {e}"))?;

    // read_basis is happy to return empty vectors for a file without the `|`
    // delimiters; the downstream cint calls then index out of bounds or
    // segfault. Catch it here instead. (molecules/{c,h4,hf,lih} are like this.)
    if atm.is_empty() || bas.is_empty() || env.is_empty() {
        return Err("empty atm/bas/env -- file is probably missing its `|` delimiters".into());
    }

    let (natm, _nbas) = nmol(&atm, &bas);
    // Neutral molecule: nelec = sum of nuclear charges. atm[i * ATM_SLOTS] is Z.
    let nelec: usize = (0..natm).map(|i| atm[i * ATM_SLOTS] as usize).sum();

    let (s1, s2) = split(&bas);
    let nshells = angl(&bas, 0);

    let P = density(&mut atm, &mut bas, &mut env, nelec, 100, 1e-10)
        .map_err(|e| format!("SCF did not converge (nelec={nelec}): {e}"))?;

    Ok(Mol { name: path.to_string(), atm, bas, env, s1, s2, nshells, P })
}

#[derive(Clone, Copy, PartialEq)]
enum Part {
    H,
    R,
    S,
}

impl Part {
    fn label(self) -> &'static str {
        match self {
            Part::H => "dHcoreg",
            Part::R => "dRg",
            Part::S => "dSg",
        }
    }
}

fn run(m: &mut Mol, p: Part) -> Vec<f64> {
    let Mol { atm, bas, env, P, .. } = m;
    match p {
        Part::H => dHcoreg(atm, bas, env, P),
        Part::R => dRg(atm, bas, env, P),
        Part::S => dSg(atm, bas, env, P),
    }
}

/// Min of `reps`. Min, not mean: this box drifts several percent over tens of
/// minutes, so only the fastest observation is a stable estimate of the work.
fn timed(m: &mut Mol, p: Part, reps: usize) -> (f64, Vec<f64>) {
    let mut best = f64::INFINITY;
    let mut out = Vec::new();
    for _ in 0..reps {
        let t = Instant::now();
        // reborrow: black_box takes by value and `&mut Mol` is not Copy
        let v = black_box(run(black_box(&mut *m), p));
        let dt = t.elapsed().as_secs_f64();
        if dt < best {
            best = dt;
        }
        out = v;
    }
    (best, out)
}

fn fnv1a(v: &[f64]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for x in v {
        for b in x.to_bits().to_le_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

/// Worst relative difference, with an absolute floor so near-zero entries do
/// not dominate. Returns (worst_rel, index, a, b).
fn worst_rel(a: &[f64], b: &[f64]) -> (f64, usize, f64, f64) {
    let scale = a.iter().chain(b.iter()).fold(0.0f64, |m, x| m.max(x.abs()));
    let floor = (scale * 1e-10).max(1e-14);
    let mut worst = 0.0;
    let mut at = 0;
    for i in 0..a.len() {
        let d = (a[i] - b[i]).abs() / (a[i].abs().max(b[i].abs()).max(floor));
        if d > worst {
            worst = d;
            at = i;
        }
    }
    (worst, at, a.get(at).copied().unwrap_or(0.0), b.get(at).copied().unwrap_or(0.0))
}

// ---------------------------------------------------------------- subcommands

fn cmd_time(m: &mut Mol, reps: usize) {
    let (tH, _) = timed(m, Part::H, reps);
    let (tR, _) = timed(m, Part::R, reps);
    let (tS, _) = timed(m, Part::S, reps);
    let tot = tH + tR + tS;
    println!("{}  (env2 = {} params, {} shells, min of {})", m.name, m.n2(), m.nshells, reps);
    for (p, t) in [(Part::H, tH), (Part::R, tR), (Part::S, tS)] {
        println!("  {:<8} {:>9.4} s   {:>5.1}%", p.label(), t, 100.0 * t / tot);
    }
    println!("  {:<8} {:>9.4} s", "total", tot);
}

fn cmd_fp(m: &mut Mol) {
    let dH = run(m, Part::H);
    let dR = run(m, Part::R);
    let dS = run(m, Part::S);
    println!("{}", m.name);
    println!("  dH {:016x}  dR {:016x}  dS {:016x}", fnv1a(&dH), fnv1a(&dR), fnv1a(&dS));
}

/// Two independent finite-difference gates.
///
/// (a) `gradenergy` = dH + dR is the adjoint of the frozen-P energy
///     tr(PH) + 1/2 tr(PGP) + Enuc, which is exactly what `scf::energyfast`
///     evaluates. Enuc depends only on the coordinates, so it drops out of
///     d/d(env2) and does not need special handling.
///
/// (b) `dSg` is the adjoint of sum_{mu,nu} Q_{nu,mu} S_{mu,nu} with Q = PFP
///     frozen (see the seed loop in dscf::dSf). Q and S are symmetric, so the
///     primal is just the elementwise dot of Q with the overlap matrix.
///
/// Central differences, so the expected floor is O(h^2) truncation ~1e-6
/// relative, not machine epsilon. A failure looks like 1e-1 or all-zero, not
/// like 1e-5.
fn cmd_fd(m: &mut Mol) -> bool {
    let n = m.n2();
    let s1 = m.s1;
    let nshells = m.nshells;

    // (a) energy gradient -----------------------------------------------------
    let ana_hr = {
        let Mol { atm, bas, env, P, .. } = m;
        gradenergy(atm, bas, env, P)
    };

    let mut fd_hr = vec![0.0; n];
    for l in 0..n {
        let x0 = m.env[s1 + l];
        let h = 1e-6 * x0.abs().max(1.0);
        m.env[s1 + l] = x0 + h;
        let ep = {
            let Mol { atm, bas, env, P, .. } = m;
            energyfast(atm, bas, env, P)
        };
        m.env[s1 + l] = x0 - h;
        let em = {
            let Mol { atm, bas, env, P, .. } = m;
            energyfast(atm, bas, env, P)
        };
        m.env[s1 + l] = x0;
        fd_hr[l] = (ep - em) / (2.0 * h);
    }

    // (b) overlap / Pulay term ------------------------------------------------
    let ana_s = run(m, Part::S);

    let Q = {
        let Mol { atm, bas, env, P, .. } = m;
        let F = getF(atm, bas, env, P);
        let pf = matmult(nshells, P, &F);
        matmult(nshells, &pf, P)
    };
    let trQS = |m: &mut Mol| -> f64 {
        let Mol { atm, bas, env, .. } = m;
        let S = integral1e(atm, bas, env, 0, 0);
        Q.iter().zip(S.iter()).map(|(q, s)| q * s).sum()
    };

    let mut fd_s = vec![0.0; n];
    for l in 0..n {
        let x0 = m.env[s1 + l];
        let h = 1e-6 * x0.abs().max(1.0);
        m.env[s1 + l] = x0 + h;
        let ep = trQS(m);
        m.env[s1 + l] = x0 - h;
        let em = trQS(m);
        m.env[s1 + l] = x0;
        fd_s[l] = (ep - em) / (2.0 * h);
    }

    // (c), (d): the same two gates with respect to the atom coordinates ------
    // The analytic side now includes dEnuc, which `energyfast` contains too.
    let cslots: Vec<usize> = (0..m.atm.len() / ATM_SLOTS)
        .flat_map(|a| {
            let p = m.atm[a * ATM_SLOTS + 1] as usize;
            [p, p + 1, p + 2]
        })
        .collect();
    let (ana_hr_x, ana_s_x) = {
        let Mol { atm, bas, env, P, .. } = m;
        let g = gradenergy_all(atm, bas, env, P);
        let gs = dSg_all(atm, bas, env, P);
        (coords(atm, &g.env1), coords(atm, &gs.env1))
    };
    let mut fd_hr_x = vec![0.0; cslots.len()];
    let mut fd_s_x = vec![0.0; cslots.len()];
    for (t, &slot) in cslots.iter().enumerate() {
        let x0 = m.env[slot];
        let h = 1e-5;
        m.env[slot] = x0 + h;
        let (ep, sp) = {
            let s = trQS(m);
            let Mol { atm, bas, env, P, .. } = m;
            (energyfast(atm, bas, env, P), s)
        };
        m.env[slot] = x0 - h;
        let (em, sm) = {
            let s = trQS(m);
            let Mol { atm, bas, env, P, .. } = m;
            (energyfast(atm, bas, env, P), s)
        };
        m.env[slot] = x0;
        fd_hr_x[t] = (ep - em) / (2.0 * h);
        fd_s_x[t] = (sp - sm) / (2.0 * h);
    }
    // Many coordinate derivatives are zero by symmetry, so compare against
    // the largest component instead of entry by entry.
    let rel_to_max = |a: &[f64], b: &[f64]| -> (f64, f64) {
        let scale = a.iter().chain(b.iter()).fold(0.0f64, |m, x| m.max(x.abs()));
        let diff = a.iter().zip(b).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
        (if scale > 0.0 { diff / scale } else { 0.0 }, scale)
    };
    let (whr_x, shr_x) = rel_to_max(&ana_hr_x, &fd_hr_x);
    let (ws_x, ss_x) = rel_to_max(&ana_s_x, &fd_s_x);
    let allzero_x = ana_hr_x.iter().all(|x| *x == 0.0) || ana_s_x.iter().all(|x| *x == 0.0);

    // ------------------------------------------------------------------------
    let allzero_hr = ana_hr.iter().all(|x| *x == 0.0);
    let allzero_s = ana_s.iter().all(|x| *x == 0.0);
    let (whr, ihr, ahr, bhr) = worst_rel(&ana_hr, &fd_hr);
    let (ws, is_, as_, bs) = worst_rel(&ana_s, &fd_s);

    const TOL: f64 = 1e-4; // central-difference truncation, generously bounded

    let ok = whr < TOL && ws < TOL && !allzero_hr && !allzero_s
        && whr_x < TOL && ws_x < TOL && !allzero_x;
    println!("{}  ({} params)  {}", m.name, n, if ok { "OK" } else { "FAIL" });
    println!(
        "  dH+dR vs FD(energyfast)   worst rel {:.3e} at [{}]  ana {:+.9e}  fd {:+.9e}{}",
        whr,
        ihr,
        ahr,
        bhr,
        if allzero_hr { "   <-- ANALYTIC IS ALL ZERO" } else { "" }
    );
    println!(
        "  dS    vs FD(tr(Q S))      worst rel {:.3e} at [{}]  ana {:+.9e}  fd {:+.9e}{}",
        ws,
        is_,
        as_,
        bs,
        if allzero_s { "   <-- ANALYTIC IS ALL ZERO" } else { "" }
    );
    println!(
        "  d/dxyz of dH+dR+Enuc vs FD   max diff / max {:.3e}  (max {:.3e}){}",
        whr_x,
        shr_x,
        if allzero_x { "   <-- ANALYTIC IS ALL ZERO" } else { "" }
    );
    println!("  d/dxyz of dS vs FD           max diff / max {:.3e}  (max {:.3e})", ws_x, ss_x);
    ok
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: {} <time|fd|fp> <molecule.txt>...", args[0]);
        eprintln!("       ADB_REPS=<n> controls the rep count for `time` (default 5)");
        return ExitCode::from(2);
    }
    let mode = args[1].as_str();
    let reps: usize = std::env::var("ADB_REPS").ok().and_then(|s| s.parse().ok()).unwrap_or(5);

    let mut all_ok = true;
    for path in &args[2..] {
        let mut m = match load(path) {
            Ok(m) => m,
            Err(e) => {
                eprintln!("{path}: {e}");
                all_ok = false;
                continue;
            }
        };
        match mode {
            "time" => cmd_time(&mut m, reps),
            "fp" => cmd_fp(&mut m),
            "fd" => all_ok &= cmd_fd(&mut m),
            other => {
                eprintln!("unknown mode `{other}` (want time|fd|fp)");
                return ExitCode::from(2);
            }
        }
    }
    if all_ok {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}
