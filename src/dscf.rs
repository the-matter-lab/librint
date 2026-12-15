#![allow(non_snake_case, non_upper_case_globals, non_camel_case_types)]

use crate::cint1e::{
    cint1e_nuc_cart_cached, cint1e_ovlp_cart_cached, int1e_cache_size_max, int1e_cache_size_query,
    Int1eOp,
};
use crate::cint_bas::CINTcgto_cart;
use crate::intor1::cint1e_kin_cart_cached;
use std::autodiff::*;

use crate::linalg::matmult;
use crate::scf::{angl, integral1e, integral2e_fock_sym, nmol};
use crate::utils::{combine, split};

// The 1e scratch arena holds f64 and i32 regions; hand it to the differentiated
// functions as untyped bytes so no element type is claimed for it.
fn arena_bytes(v: &mut [f64]) -> &mut [std::mem::MaybeUninit<u8>] {
    unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr().cast(), v.len() * 8) }
}

/// A gradient split the way `utils::split` splits `env`: `env2` holds the basis
/// exponents and contraction coefficients, `env1` everything before them,
/// which includes the atom coordinates (see `coords`). The other `env1` slots
/// are settings; their entries here mean nothing.
pub struct EnvGrad {
    pub env2: Vec<f64>,
    pub env1: Vec<f64>,
}

/// The atom-coordinate entries of an `env1` gradient, [x0, y0, z0, x1, ...].
pub fn coords(atm: &[i32], g1: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(atm.len() / 6 * 3);
    for a in 0..atm.len() / 6 {
        let p = atm[6 * a + 1] as usize;
        out.extend_from_slice(&g1[p..p + 3]);
    }
    out
}

// Nuclear repulsion energy, as in scf::energyfast.
#[autodiff_reverse(denuc, Const, Duplicated, Active)]
pub fn enuc(atm: &[i32], env1: &[f64]) -> f64 {
    let natm = atm.len() / 6;
    let mut e = 0.0;
    for i in 0..natm {
        let pi = atm[6 * i + 1] as usize;
        for j in 0..i {
            let pj = atm[6 * j + 1] as usize;
            let d = [env1[pi] - env1[pj], env1[pi + 1] - env1[pj + 1], env1[pi + 2] - env1[pj + 2]];
            e += (atm[6 * i] * atm[6 * j]) as f64 / (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        }
    }
    e
}

// `env1` is Duplicated in all four reverses below: with the coordinates active
// the reverse costs the same (measured ratio 0.97-1.02) and the env2 gradient
// is bit-identical, so there is no Const variant. The reverse adds into the
// env1 shadow, so the drivers pass their accumulator straight in.
//
// `cache` is CINT1e_drv's scratch arena, passed in rather than malloc'd inside.
// It is Duplicated, not Const: the drv puts its gctr accumulator at the front of
// the arena, so the adjoint of `out` flows back to `env2` *through* the cache --
// marking it Const would silently drop that path. Callers must zero the shadow
// (`dcache`) before each reverse; the driver loops below do.
#[autodiff_reverse(dovlp, Duplicated, Const, Const, Const, Duplicated, Duplicated, Duplicated)]
#[autodiff_forward(fovlp, Dual, Const, Const, Const, Const, Dual, Dual)]
pub fn ovlp(
    out: &mut [f64],
    shls: &mut [i32],
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    cache: &mut [std::mem::MaybeUninit<u8>],
) {
    let (natm, nbas) = nmol(atm, bas);
    let mut env: Vec<f64> = combine(env1, env2);
    cint1e_ovlp_cart_cached(
        out,
        shls,
        atm,
        natm as i32,
        bas,
        nbas as i32,
        &mut env,
        std::ptr::null_mut(),
        cache,
    );
}

#[autodiff_reverse(dkin, Duplicated, Const, Const, Const, Duplicated, Duplicated, Duplicated)]
#[autodiff_forward(fkin, Dual, Const, Const, Const, Const, Dual, Dual)]
pub fn kin(
    out: &mut [f64],
    shls: &mut [i32],
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    cache: &mut [std::mem::MaybeUninit<u8>],
) {
    let (natm, nbas) = nmol(atm, bas);
    let mut env: Vec<f64> = combine(env1, env2);
    cint1e_kin_cart_cached(
        out,
        shls,
        atm,
        natm as i32,
        bas,
        nbas as i32,
        &mut env,
        std::ptr::null_mut(),
        cache,
    );
}

#[autodiff_reverse(dnuc, Duplicated, Const, Const, Const, Duplicated, Duplicated, Duplicated)]
#[autodiff_forward(fnuc, Dual, Const, Const, Const, Const, Dual, Dual)]
pub fn nuc(
    out: &mut [f64],
    shls: &mut [i32],
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    cache: &mut [std::mem::MaybeUninit<u8>],
) {
    let (natm, nbas) = nmol(atm, bas);
    let mut env: Vec<f64> = combine(env1, env2);
    cint1e_nuc_cart_cached(
        out,
        shls,
        atm,
        natm as i32,
        bas,
        nbas as i32,
        &mut env,
        std::ptr::null_mut(),
        cache,
    );
}

// 2e integral block on the AD-friendly rys kernel (src/eri.rs) -- the memory-
// safe path for the Enzyme reverse (dtwo_ad): one shell quartet per reverse.
// NOTE on combine(): this allocates a Vec inside the differentiated region on
// every call, which the earlier perf notes flagged as the most promising
// autodiff-overhead fix. It was tried and it is NOT the problem. Replacing it
// with a caller-owned Duplicated scratch buffer filled by copy_from_slice drove
// the in-region allocation count to a measured 0 per call and left the 2e
// reverse unchanged (6.19s vs 6.08s, i.e. within noise) -- so the ~36% of the
// reverse that perf attributes to glibc malloc is Enzyme's own tape, not this.
// Worse, that version silently produced an all-zero gradient: Enzyme did not
// propagate the adjoint back through the memcpy into env2. Keep combine().
#[autodiff_reverse(dtwo_ad, Duplicated, Const, Const, Const, Duplicated, Duplicated)]
pub fn two_ad(
    out: &mut [f64],
    shls: &mut [i32],
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
) {
    let env: Vec<f64> = combine(env1, env2);
    #[cfg(feature = "eri-shape-spec")]
    crate::eri_spec::eri_cart(out, shls, atm, bas, &env);
    #[cfg(not(feature = "eri-shape-spec"))]
    crate::eri::eri_cart(out, shls, atm, bas, &env);
}

/// How `dS_uncontracted_with` differentiates a shell pair's block.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PairMode {
    /// one reverse pass per integral of the block
    Reverse,
    /// one forward pass per exponent/coefficient of the two shells
    Forward,
    /// whichever needs less work for the pair
    Auto,
}

// Measured cost of one reverse pass of `ovlp` in units of one forward pass
// (s and p shells, 3 to 20 primitives: 9.5 to 12).
const REV_PASS_COST: usize = 10;

/// d(integral)/d(env2) for every overlap integral: dS[(nu*n + mu)*nenv2 + l].
pub fn dS_uncontracted(atm: &mut [i32], bas: &mut [i32], env: &mut [f64]) -> Vec<f64> {
    d1e_uncontracted_with(Int1eOp::Ovlp, PairMode::Auto, atm, bas, env)
}

/// Same layout as `dS_uncontracted`, kinetic energy integrals.
pub fn dT_uncontracted(atm: &mut [i32], bas: &mut [i32], env: &mut [f64]) -> Vec<f64> {
    d1e_uncontracted_with(Int1eOp::Kin, PairMode::Auto, atm, bas, env)
}

/// Same layout as `dS_uncontracted`, nuclear attraction integrals.
pub fn dV_uncontracted(atm: &mut [i32], bas: &mut [i32], env: &mut [f64]) -> Vec<f64> {
    d1e_uncontracted_with(Int1eOp::Nuc, PairMode::Auto, atm, bas, env)
}

pub fn dS_uncontracted_with(
    mode: PairMode,
    atm: &mut [i32],
    bas: &mut [i32],
    env: &mut [f64],
) -> Vec<f64> {
    d1e_uncontracted_with(Int1eOp::Ovlp, mode, atm, bas, env)
}

pub fn d1e_uncontracted_with(
    op: Int1eOp,
    mode: PairMode,
    atm: &mut [i32],
    bas: &mut [i32],
    env: &mut [f64],
) -> Vec<f64> {
    let (nshells, (s1, s2)) = (angl(bas, 0), split(bas));
    let mut dS = vec![0.0; nshells * nshells * (s2 - s1)];
    d1e_uncontracted_into(op, mode, atm, bas, env, &mut dS);
    dS
}

/// As `d1e_uncontracted_with`, into a zeroed buffer of the caller, so a
/// binding can hand in its own array and skip a copy of the tensor.
pub fn d1e_uncontracted_into(
    op: Int1eOp,
    mode: PairMode,
    atm: &mut [i32],
    bas: &mut [i32],
    env: &mut [f64],
    dS: &mut [f64],
) {
    let (natm, nbas) = nmol(atm, bas);
    let nshells = angl(bas, 0);
    let (s1, s2) = split(bas);
    let env1: Vec<f64> = env[0..s1].to_vec();
    let env2: Vec<f64> = env[s1..s2].to_vec();
    let nenv2 = env2.len();

    assert_eq!(dS.len(), nshells * nshells * nenv2);

    let envc: Vec<f64> = combine(&env1, &env2);

    // env2 indices of the exponents and coefficients of each shell
    let params: Vec<Vec<usize>> = (0..nbas)
        .map(|sh| {
            let nprim = bas[8 * sh + 2] as usize;
            let nctr = bas[8 * sh + 3] as usize;
            let pa = bas[8 * sh + 5] as usize;
            let pc = bas[8 * sh + 6] as usize;
            (pa..pa + nprim)
                .chain(pc..pc + nprim * nctr)
                .filter(|t| *t >= s1 && *t < s2)
                .map(|t| t - s1)
                .collect()
        })
        .collect();

    // S, T and V are symmetric: only shell pairs i >= j are differentiated.
    let mut pairs: Vec<(usize, usize, usize, usize)> = Vec::with_capacity(nbas * (nbas + 1) / 2);
    let mut mu = 0;
    for i in 0..nbas {
        let mut nu = 0;
        for j in 0..=i {
            pairs.push((i, j, mu, nu));
            nu += CINTcgto_cart(j, bas) as usize;
        }
        mu += CINTcgto_cart(i, bas) as usize;
    }

    // Parallel over shell pairs like d1ef: scratch is private to a chunk, and
    // every pair owns its block of the tensor, so a chunk returns the entries
    // it computed and the result does not depend on scheduling.
    let (atm0, bas0) = (&*atm, &*bas);
    let worker = |chunk: &[(usize, usize, usize, usize)]| -> Vec<(usize, f64)> {
        let (mut atm_l, mut bas_l) = (atm0.to_vec(), bas0.to_vec());
        let (atm, bas) = (&mut atm_l[..], &mut bas_l[..]);
        let (mut env1, mut env2, mut envc) = (env1.clone(), env2.clone(), envc.clone());
        let mut shls = vec![0; 4];
        // scratch arena sized for the largest pair of this chunk
        let mut csize = 0;
        for &(i, j, _, _) in chunk {
            (shls[0], shls[1]) = (i as i32, j as i32);
            let q = int1e_cache_size_query(op, &mut shls, atm, natm as i32, bas, nbas as i32, &mut envc);
            csize = csize.max(q as usize);
        }
        let mut cache = vec![0.0; csize];
        let mut dcache = vec![0.0; csize];
        let mut denv = vec![0.0; nenv2];
        // env1 shadow for the reverse; its contents are not used here
        let mut denv1 = vec![0.0; env1.len()];
        let mut out = Vec::new();
        for &(i, j, mu, nu) in chunk {
            shls[0] = i as i32;
            shls[1] = j as i32;
            let di = CINTcgto_cart(i, bas) as usize;
            let dj = CINTcgto_cart(j, bas) as usize;
            // the part of the arena this pair uses; only its shadow is zeroed
            let used =
                int1e_cache_size_query(op, &mut shls, atm, natm as i32, bas, nbas as i32, &mut envc)
                    as usize;
            let mut buf = vec![0.0; di * dj];
            let mut dbuf = vec![0.0; di * dj];

            let mut ls: Vec<usize> = params[i].iter().chain(&params[j]).copied().collect();
            ls.sort_unstable();
            ls.dedup();

            let forward = match mode {
                PairMode::Forward => true,
                PairMode::Reverse => false,
                PairMode::Auto => ls.len() <= REV_PASS_COST * di * dj,
            };

            if forward {
                for &l in &ls {
                    buf.fill(0.0);
                    dbuf.fill(0.0);
                    dcache[..used].fill(0.0);
                    denv[l] = 1.0;
                    let (ca, dca) = (arena_bytes(&mut cache), arena_bytes(&mut dcache));
                    let (e1, e2) = (&mut env1, &mut env2);
                    match op {
                        Int1eOp::Ovlp => {
                            fovlp(&mut buf, &mut dbuf, &mut shls, atm, bas, e1, e2, &mut denv, ca, dca)
                        }
                        Int1eOp::Kin => {
                            fkin(&mut buf, &mut dbuf, &mut shls, atm, bas, e1, e2, &mut denv, ca, dca)
                        }
                        Int1eOp::Nuc => {
                            fnuc(&mut buf, &mut dbuf, &mut shls, atm, bas, e1, e2, &mut denv, ca, dca)
                        }
                    }
                    denv[l] = 0.0;
                    let mut c = 0;
                    for nuj in nu..(nu + dj) {
                        for mui in mu..(mu + di) {
                            out.push(((nuj * nshells + mui) * nenv2 + l, dbuf[c]));
                            c += 1;
                        }
                    }
                }
            } else {
                let mut c = 0;
                for nuj in nu..(nu + dj) {
                    for mui in mu..(mu + di) {
                        buf.fill(0.0);
                        dbuf[c] = 1.0;
                        denv.fill(0.0);
                        dcache[..used].fill(0.0);
                        let (ca, dca) = (arena_bytes(&mut cache), arena_bytes(&mut dcache));
                        let (e1, d1, e2) = (&mut env1, &mut denv1, &mut env2);
                        let sh = &mut shls;
                        match op {
                            Int1eOp::Ovlp => {
                                dovlp(&mut buf, &mut dbuf, sh, atm, bas, e1, d1, e2, &mut denv, ca, dca)
                            }
                            Int1eOp::Kin => {
                                dkin(&mut buf, &mut dbuf, sh, atm, bas, e1, d1, e2, &mut denv, ca, dca)
                            }
                            Int1eOp::Nuc => {
                                dnuc(&mut buf, &mut dbuf, sh, atm, bas, e1, d1, e2, &mut denv, ca, dca)
                            }
                        }
                        for &l in &ls {
                            out.push(((nuj * nshells + mui) * nenv2 + l, denv[l]));
                        }
                        dbuf[c] = 0.0;
                        c += 1;
                    }
                }
                denv.fill(0.0);
            }
        }
        out
    };
    // The tensor is sparse (a row only has entries for the parameters of its
    // two shells), so the other triangle is filled from the entries, not by
    // copying rows. Within a diagonal shell block the upper element is kept.
    for part in crate::utils::par_chunks(&pairs, worker) {
        for (k, v) in part {
            let (r, l) = (k / nenv2, k % nenv2);
            let (nuj, mui) = (r / nshells, r % nshells);
            if nuj <= mui {
                dS[k] = v;
                dS[(mui * nshells + nuj) * nenv2 + l] = v;
            }
        }
    }
}

fn dSf(
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    Q: &[f64],
) -> EnvGrad {
    d1ef(Int1eOp::Ovlp, atm, bas, env1, env2, Q)
}

fn dTf(
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    P: &[f64],
) -> EnvGrad {
    d1ef(Int1eOp::Kin, atm, bas, env1, env2, P)
}

// The three 1e adjoint drivers (overlap, kinetic, nuclear) were identical apart
// from which reverse they call and which weight matrix seeds the block, so they
// share one implementation.
//
// Batched adjoint: seed a whole shell-pair block with its weights and run ONE
// reverse; by linearity denv is the already-contracted sum_c W_c d(op)_c/denv.
//
// Parallel over shell pairs, same shape as dRf: one contiguous block of pairs per
// thread, private accumulator per thread, reduced in block order so the result is
// independent of thread scheduling. Honours LIBRINT_NUM_THREADS (1 = serial).
fn d1ef(
    op: Int1eOp,
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    W: &[f64],
) -> EnvGrad {
    let (natm, nbas) = nmol(atm, bas);
    let nshells = angl(bas, 0);
    let nenv2 = env2.len();

    let mut offs = vec![0usize; nbas + 1];
    for s in 0..nbas {
        offs[s + 1] = offs[s] + CINTcgto_cart(s, bas) as usize;
    }

    // scratch arena size for CINT1e_drv + its shadow, so the reverse never
    // malloc's one internally (see the comment on `ovlp`)
    let mut envc: Vec<f64> = combine(env1, env2);
    let csize = int1e_cache_size_max(op, atm, natm as i32, bas, nbas as i32, &mut envc);

    // the three operators are symmetric, so (j, i) is folded into the seed of
    // (i, j)
    let pairs: Vec<(usize, usize)> = (0..nbas)
        .flat_map(|i| (0..=i).map(move |j| (i, j)))
        .collect();

    let offs_ref: &[usize] = &offs;
    let atm_ro: &[i32] = atm;
    let bas_ro: &[i32] = bas;
    let env1_ro: &[f64] = env1;
    let env2_ro: &[f64] = env2;

    let worker = move |ps: &[(usize, usize)]| -> (Vec<f64>, Vec<f64>) {
        let mut atm_l = atm_ro.to_vec();
        let mut bas_l = bas_ro.to_vec();
        let mut env1_l = env1_ro.to_vec();
        let mut env2_l = env2_ro.to_vec();

        let mut acc = vec![0.0; nenv2];
        let mut acc1 = vec![0.0; env1_ro.len()];
        let mut shls = vec![0; 4];
        let dmax = (0..nbas).map(|s| offs_ref[s + 1] - offs_ref[s]).max().unwrap_or(0);
        let mut buf = vec![0.0; dmax * dmax];
        let mut dbuf = vec![0.0; dmax * dmax];
        let mut denv = vec![0.0; nenv2];
        let mut cache = vec![0.0; csize];
        let mut dcache = vec![0.0; csize];

        for &(i, j) in ps {
            let di = offs_ref[i + 1] - offs_ref[i];
            let mu = offs_ref[i];
            let dj = offs_ref[j + 1] - offs_ref[j];
            let nu = offs_ref[j];
            shls[0] = i as i32;
            shls[1] = j as i32;

            let sz = di * dj;
            buf[..sz].fill(0.0);
            let mut c: usize = 0;
            for nuj in nu..(nu + dj) {
                for mui in mu..(mu + di) {
                    dbuf[c] = if i == j {
                        W[nuj * nshells + mui]
                    } else {
                        W[nuj * nshells + mui] + W[mui * nshells + nuj]
                    };
                    c += 1;
                }
            }
            denv.fill(0.0);
            dcache.fill(0.0);
            let (b, db) = (&mut buf[..sz], &mut dbuf[..sz]);
            let (c, dc) = (arena_bytes(&mut cache), arena_bytes(&mut dcache));
            let (a, s, e1, e2) = (&mut atm_l, &mut bas_l, &mut env1_l, &mut env2_l);
            match op {
                Int1eOp::Ovlp => {
                    dovlp(b, db, &mut shls, a, s, e1, &mut acc1, e2, &mut denv, c, dc)
                }
                Int1eOp::Kin => dkin(b, db, &mut shls, a, s, e1, &mut acc1, e2, &mut denv, c, dc),
                Int1eOp::Nuc => dnuc(b, db, &mut shls, a, s, e1, &mut acc1, e2, &mut denv, c, dc),
            }
            for l in 0..nenv2 {
                acc[l] += denv[l];
            }
        }

        (acc, acc1)
    };

    let partials: Vec<(Vec<f64>, Vec<f64>)> = crate::utils::par_chunks(&pairs, |c| worker(c));
    sum_partials(&partials, nenv2, env1_ro.len())
}

// reduce per-chunk gradients in chunk order, so the result does not depend on
// thread scheduling
fn sum_partials(partials: &[(Vec<f64>, Vec<f64>)], nenv2: usize, nenv1: usize) -> EnvGrad {
    let mut g = EnvGrad { env2: vec![0.0; nenv2], env1: vec![0.0; nenv1] };
    for (p2, p1) in partials {
        for l in 0..nenv2 {
            g.env2[l] += p2[l];
        }
        for l in 0..nenv1 {
            g.env1[l] += p1[l];
        }
    }
    g
}

fn dVf(
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    P: &[f64],
) -> EnvGrad {
    d1ef(Int1eOp::Nuc, atm, bas, env1, env2, P)
}

pub fn dHcoreg(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> Vec<f64> {
    dHcoreg_all(atm, bas, env, P).env2
}

pub fn dHcoreg_all(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> EnvGrad {
    let (s1, s2) = split(bas);

    let mut env1: Vec<f64> = env[0..s1].to_vec();
    let mut env2: Vec<f64> = env[s1..s2].to_vec();

    let mut dT = dTf(atm, bas, &mut env1, &mut env2, P);
    let dV = dVf(atm, bas, &mut env1, &mut env2, P);
    add(&mut dT, 1.0, &dV);
    dT
}

fn add(g: &mut EnvGrad, f: f64, h: &EnvGrad) {
    for i in 0..g.env2.len() {
        g.env2[i] += f * h.env2[i];
    }
    for i in 0..g.env1.len() {
        g.env1[i] += f * h.env1[i];
    }
}

pub fn getF(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> Vec<f64> {
    // F = H + G, with G the 2e Fock part accumulated directly in O(n^2) by
    // integral2e_fock_sym. The frozen-P gradient needs F only to form Q=PFP, and
    // building the full n^4 ERI tensor for that was the old memory wall.
    //
    // The _sym build exploits 8-fold permutational symmetry: same G to round-off,
    // measured 7.0x faster on benzene/STO-3G (0.944s -> 0.134s), which is the
    // largest single primal block inside the gradient.
    let T = integral1e(atm, bas, env, 0, 1);
    let V = integral1e(atm, bas, env, 0, 2);
    let G = integral2e_fock_sym(atm, bas, env, P, 0);

    let mut F = vec![0.0; T.len()];
    for i in 0..F.len() {
        F[i] = T[i] + V[i] + G[i];
    }

    F
}

pub fn dSg(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> Vec<f64> {
    dSg_all(atm, bas, env, P).env2
}

pub fn dSg_all(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> EnvGrad {
    let nshells = angl(bas, 0);

    let F = getF(atm, bas, env, P);

    let (s1, s2) = split(bas);

    let pf = matmult(nshells, P, &F);
    let Q = matmult(nshells, &pf, P); // PFP

    let mut env1: Vec<f64> = env[0..s1].to_vec();
    let mut env2: Vec<f64> = env[s1..s2].to_vec();

    dSf(atm, bas, &mut env1, &mut env2, &Q)
}

pub fn dRf(
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    P: &[f64],
) -> Vec<f64> {
    dRf_all(atm, bas, env1, env2, P).env2
}

pub fn dRf_all(
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    P: &[f64],
) -> EnvGrad {
    dRf_fock(atm, bas, env1, env2, P, false).0
}

/// `dRf_all`, and with `want_fock` also the 2e Fock part G(P), built from the
/// integrals each reverse computes anyway. Without it the second value is
/// empty.
pub fn dRf_fock(
    atm: &mut [i32],
    bas: &mut [i32],
    env1: &mut [f64],
    env2: &mut [f64],
    P: &[f64],
    want_fock: bool,
) -> (EnvGrad, Vec<f64>) {
    // 8-fold permutational symmetry: only canonical quartets (i>=j, k>=l,
    // (i,j)>=(k,l)) are differentiated; each element seed sums the energy-
    // expression weight over the quartet's permutation images, so by adjoint
    // linearity this equals the full nbas^4 loop with ~8x fewer reverse passes.
    // Seeds stay OUTSIDE the reverse -- one cint call per reverse is the only
    // shape Enzyme compiles correctly.
    // The quartet loop is embarrassingly parallel: each canonical quartet's
    // reverse writes only into its own denv, and dR is a plain sum over them. So
    // enumerate the quartets, split them into one contiguous block per thread,
    // and reduce the per-thread partial sums IN BLOCK ORDER -- that keeps the
    // result independent of thread scheduling, so repeated runs are bit-identical
    // to each other (they differ from the serial version only by summation
    // order, at round-off).
    //
    // Each thread gets its own copies of atm/bas/env1/env2. The kernels only read
    // them, but dtwo_ad takes &mut, and they are under a kilobyte, so copying is
    // free next to a 45150-quartet reverse.
    let (_, nbas) = nmol(atm, bas);
    let nshells = angl(bas, 0);

    let mut offs = vec![0usize; nbas + 1];
    for s in 0..nbas {
        offs[s + 1] = offs[s] + CINTcgto_cart(s, bas) as usize;
    }

    let mut quartets: Vec<(usize, usize, usize, usize)> = Vec::new();
    for i in 0..nbas {
        for j in 0..=i {
            for k in 0..=i {
                let lmax = if k == i { j } else { k };
                for l in 0..=lmax {
                    quartets.push((i, j, k, l));
                }
            }
        }
    }

    let nenv2 = env2.len();
    let dmax = (0..nbas).map(|s| offs[s + 1] - offs[s]).max().unwrap_or(0);
    let bufmax = dmax * dmax * dmax * dmax;
    let offs_ref: &[usize] = &offs;

    // one canonical-quartet block, run on its own thread
    let worker = move |qs: &[(usize, usize, usize, usize)],
                       atm: &mut [i32],
                       bas: &mut [i32],
                       env1: &mut [f64],
                       env2: &mut [f64]|
          -> ((Vec<f64>, Vec<f64>), Vec<f64>) {
        let mut G = vec![0.0; if want_fock { nshells * nshells } else { 0 }];
        let w = |a: usize, b: usize, c: usize, d: usize| -> f64 {
            0.5 * (P[a * nshells + b] * P[c * nshells + d]
                - 0.5 * P[a * nshells + c] * P[b * nshells + d])
        };

        let mut dR = vec![0.0; nenv2];
        let mut dR1 = vec![0.0; env1.len()];
        let mut shls = vec![0; 4];
        let mut buf = vec![0.0; bufmax];
        let mut dbuf = vec![0.0; bufmax];
        let mut denv = vec![0.0; nenv2];

        for &(i, j, k, l) in qs {
            let di = offs_ref[i + 1] - offs_ref[i];
            let mu = offs_ref[i];
            let dj = offs_ref[j + 1] - offs_ref[j];
            let nu = offs_ref[j];
            let dk = offs_ref[k + 1] - offs_ref[k];
            let sig = offs_ref[k];
            let dl = offs_ref[l + 1] - offs_ref[l];
            let lam = offs_ref[l];
            shls[0] = i as i32;
            shls[1] = j as i32;
            shls[2] = k as i32;
            shls[3] = l as i32;

                    // the 8 permutation images of (i, j, k, l); keep only the
                    // first occurrence of each distinct ordered tuple so
                    // degenerate quartets (i==j, k==l, ij==kl) are not
                    // double-counted
                    let imgs = [
                        (i, j, k, l),
                        (j, i, k, l),
                        (i, j, l, k),
                        (j, i, l, k),
                        (k, l, i, j),
                        (l, k, i, j),
                        (k, l, j, i),
                        (l, k, j, i),
                    ];
                    let mut keep = [true; 8];
                    for a in 1..8 {
                        for b in 0..a {
                            if imgs[a] == imgs[b] {
                                keep[a] = false;
                                break;
                            }
                        }
                    }

                    let sz = di * dj * dk * dl;
                    buf[..sz].fill(0.0);
                    dbuf[..sz].fill(0.0);

                    let mut c: usize = 0;
                    for laml in lam..(lam + dl) {
                        for sigk in sig..(sig + dk) {
                            for nuj in nu..(nu + dj) {
                                for mui in mu..(mu + di) {
                                    let mut ws = 0.0;
                                    if keep[0] {
                                        ws += w(mui, nuj, sigk, laml);
                                    }
                                    if keep[1] {
                                        ws += w(nuj, mui, sigk, laml);
                                    }
                                    if keep[2] {
                                        ws += w(mui, nuj, laml, sigk);
                                    }
                                    if keep[3] {
                                        ws += w(nuj, mui, laml, sigk);
                                    }
                                    if keep[4] {
                                        ws += w(sigk, laml, mui, nuj);
                                    }
                                    if keep[5] {
                                        ws += w(laml, sigk, mui, nuj);
                                    }
                                    if keep[6] {
                                        ws += w(sigk, laml, nuj, mui);
                                    }
                                    if keep[7] {
                                        ws += w(laml, sigk, nuj, mui);
                                    }
                                    dbuf[c] = ws;
                                    c += 1;
                                }
                            }
                        }
                    }
                    denv.fill(0.0);
                    // The only memory-safe 2e reverse is the eri.rs rys kernel
                    // (cartesian, l <= LMAX, any nctr, omega == 0). Outside that
                    // domain the c2rust reverse corrupts memory, so fail loud
                    // rather than smash the heap (primal keeps the full domain).
                    let lmax_sh = (bas[8 * i + 1])
                        .max(bas[8 * j + 1])
                        .max(bas[8 * k + 1])
                        .max(bas[8 * l + 1]);
                    if lmax_sh as usize > crate::eri::LMAX || env1[8] != 0.0 {
                        panic!(
                            "2e gradient unsupported for this quartet (max l = {}, \
                             omega = {}): the memory-safe reverse (eri.rs) covers \
                             only cartesian l <= {}, no range separation.",
                            lmax_sh,
                            env1[8],
                            crate::eri::LMAX,
                        );
                    }
                    dtwo_ad(
                        &mut buf[..sz],
                        &mut dbuf[..sz],
                        &mut shls,
                        atm,
                        bas,
                        env1,
                        &mut dR1,
                        env2,
                        &mut denv,
                    );
                    for t in 0..nenv2 {
                        dR[t] += denv[t];
                    }
                    if want_fock {
                        // G[a,b] += P[c,d] (ab|cd) - 0.5 P[b,d] (ac|bd), once per
                        // distinct image of the quartet
                        let mut c: usize = 0;
                        for laml in lam..(lam + dl) {
                            for sigk in sig..(sig + dk) {
                                for nuj in nu..(nu + dj) {
                                    for mui in mu..(mu + di) {
                                        let v = buf[c];
                                        c += 1;
                                        let el = [
                                            (mui, nuj, sigk, laml),
                                            (nuj, mui, sigk, laml),
                                            (mui, nuj, laml, sigk),
                                            (nuj, mui, laml, sigk),
                                            (sigk, laml, mui, nuj),
                                            (laml, sigk, mui, nuj),
                                            (sigk, laml, nuj, mui),
                                            (laml, sigk, nuj, mui),
                                        ];
                                        for m in 0..8 {
                                            if keep[m] {
                                                let (a, b, cc, d) = el[m];
                                                G[a * nshells + b] += P[cc * nshells + d] * v;
                                                G[a * nshells + cc] -= 0.5 * P[b * nshells + d] * v;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
        }

        ((dR, dR1), G)
    };

    let atm: &[_] = &*atm;
    let bas: &[_] = &*bas;
    let env1: &[_] = &*env1;
    let env2: &[_] = &*env2;
    let results: Vec<((Vec<f64>, Vec<f64>), Vec<f64>)> = crate::utils::par_chunks(&quartets, |c| {
        let mut atm_l = atm.to_vec();
        let mut bas_l = bas.to_vec();
        let mut env1_l = env1.to_vec();
        let mut env2_l = env2.to_vec();
        worker(c, &mut atm_l, &mut bas_l, &mut env1_l, &mut env2_l)
    });

    let (partials, gs): (Vec<(Vec<f64>, Vec<f64>)>, Vec<Vec<f64>>) = results.into_iter().unzip();
    let mut G = vec![0.0; if want_fock { nshells * nshells } else { 0 }];
    for g in &gs {
        for t in 0..G.len() {
            G[t] += g[t];
        }
    }
    (sum_partials(&partials, nenv2, env1.len()), G)
}

pub fn dRg(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> Vec<f64> {
    dRg_all(atm, bas, env, P).env2
}

pub fn dRg_all(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> EnvGrad {
    let (s1, s2) = split(bas);

    let mut env1: Vec<f64> = env[0..s1].to_vec();
    let mut env2: Vec<f64> = env[s1..s2].to_vec();

    dRf_all(atm, bas, &mut env1, &mut env2, P)
}

pub fn danalyticalg(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> Vec<f64> {
    danalyticalg_all(atm, bas, env, P).env2
}

/// dH + dR - 0.5 dS, plus the nuclear repulsion term in the `env1` part. With
/// a converged density its coordinate entries are the RHF nuclear gradient.
pub fn danalyticalg_all(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> EnvGrad {
    let nshells = angl(bas, 0);
    let (s1, s2) = split(bas);
    let mut env1: Vec<f64> = env[0..s1].to_vec();
    let mut env2: Vec<f64> = env[s1..s2].to_vec();

    let mut g = dHcoreg_all(atm, bas, env, P);
    let (dR, G) = dRf_fock(atm, bas, &mut env1, &mut env2, P, true);
    add(&mut g, 1.0, &dR);
    denuc(atm, &env[0..s1], &mut g.env1, 1.0);

    // F = T + V + G for Q = PFP, with G taken from the 2e reverse above
    let T = integral1e(atm, bas, env, 0, 1);
    let V = integral1e(atm, bas, env, 0, 2);
    let F: Vec<f64> = (0..G.len()).map(|t| T[t] + V[t] + G[t]).collect();
    let pf = matmult(nshells, P, &F);
    let Q = matmult(nshells, &pf, P);
    let dS = dSf(atm, bas, &mut env1, &mut env2, &Q);
    add(&mut g, -0.5, &dS);
    g
}

// The fused whole-energy Enzyme reverses (of `energywrap` and `energyf`) used
// to live here. They were miscompiled on nightly-2026-05-13 -- wrong gradients
// for any multi-shell system -- so every caller was moved to the part-wise
// batched adjoints below, and the fused primals were left behind with no
// callers while Enzyme kept differentiating them on every build. They are gone
// now; `python -c "librint.dscf.denergyf"` is denergy_c -> denergyfast, an
// assembled path, and shares nothing but a name with the old reverse.

pub fn gradenergy(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> Vec<f64> {
    gradenergy_all(atm, bas, env, P).env2
}

/// Gradient of the frozen-P energy `scf::energyfast`:
/// 1/2 tr(P(H+F)) + Enuc = tr(PH) + 1/2 tr(PGP) + Enuc, assembled from the
/// batched part-wise adjoints (each of which IS an Enzyme reverse).
pub fn gradenergy_all(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> EnvGrad {
    let mut g = dHcoreg_all(atm, bas, env, P);
    let dR = dRg_all(atm, bas, env, P);
    add(&mut g, 1.0, &dR);
    let (s1, _) = split(bas);
    denuc(atm, &env[0..s1], &mut g.env1, 1.0);
    g
}

pub fn denergyfast(atm: &mut [i32], bas: &mut [i32], env: &mut [f64], P: &[f64]) -> Vec<f64> {
    // Kept as a separate C entry point (denergy_c) for compatibility only: it
    // had inlined the same dH + dR - 0.5 dS expression as danalyticalg, in the
    // same order, so the two returned bitwise-identical values. Delegate rather
    // than maintain the duplicate.
    danalyticalg(atm, bas, env, P)
}
