# bench — Rust-only autodiff benchmark and correctness harness

No Python, no `.so`, no pyscf. Calls the Enzyme reverses in `src/dscf.rs`
directly from a Rust binary.

## Why this is a separate package

The root package is `crate-type = ["cdylib"]` (autodiff needs fat LTO, and cargo
will not apply fat LTO to a cdylib+rlib mix), and **a bin cannot link a
cdylib**. So `bench/Cargo.toml` re-declares `../src/lib.rs` as an rlib and hangs
its bins off that. Nothing in the root manifest has to change, and `cargo build`
at the root ignores this directory (`bench`, not `benches`, so cargo does not
auto-discover it).

The path to `../src/lib.rs` is relative, so every run measures the live working
tree with no copy step.

## Build

```sh
cd bench
RUSTFLAGS="-Z autodiff=Enable,LooseTypes" cargo +nightly-2026-05-13 build --release
```

`LooseTypes` is **mandatory**. Without it Enzyme fails with `Cannot deduce type
of memset` in `dscf::kin` and `eri::eri_cart`. First build is ~2 min: fat LTO
plus Enzyme differentiating every monomorphization.

Ignore Enzyme's `freeing without malloc` warnings.

## Run

```sh
M=../molecules
./target/release/gradtime fd   $M/h2/sto3g.txt $M/h2o/sto3g.txt $M/ch4/sto3g.txt
./target/release/gradtime time $M/c6h6/sto3g.txt
./target/release/gradtime fp   $M/c6h6/sto3g.txt
```

| mode | what |
|---|---|
| `fd` | central finite differences vs the analytic gradient. **The gate.** Exits nonzero on failure. |
| `time` | wall time of `dHcoreg` / `dRg` / `dSg`, min of `ADB_REPS` (default 5) |
| `fp` | FNV-1a fingerprint of `dH`/`dR`/`dS` — bit-exactness gate |

## What is being differentiated

`utils::split` brackets the basis **exponents and contraction coefficients** in
`env`, not the nuclear coordinates. So `env2 = env[s1..s2]` and every gradient
here is d/d(basis parameter), with the density matrix `P` frozen at its
converged value. h2/STO-3G has 6 such parameters, which makes it a fast `fd`
smoke test.

`nelec` is derived as the sum of nuclear charges (`atm[i * ATM_SLOTS]`), i.e.
neutral molecules only.

## Always run `fd`

`LooseTypes` has silently produced an **all-zero** gradient on this codebase
before. Bit-exactness alone does not catch that, and `fp` is not even
meaningful for changes that let LLVM reassociate inside the reverse. `fd`
flags all-zero output explicitly rather than letting a loose tolerance pass it.

Two independent checks:

- `dHcoreg + dRg` (= `dscf::gradenergy`) against FD of `scf::energyfast`. Same
  expression: `tr(PH) + ½tr(PGP) + Enuc`, P frozen. `Enuc` depends only on the
  coordinates, so it drops out of d/d(env2).
- `dSg` against FD of `Σ Q∘S` with `Q = PFP` frozen — that is literally the
  adjoint seed loop in `dscf::dSf`.

Expect worst relative error ~1e-6: that is central-difference truncation, not
Enzyme error. Tolerance is 1e-4. A real failure looks like 1e-1 or all-zero.

## Usable molecules

Only those whose files carry the `|` delimiters:

    h2/sto3g  O/sto3g  h2o/sto3g  h2o/def2svp  ch4/sto3g  nh3/sto3g
    c6h6/sto3g  c6h6/631g

`c/`, `h4/`, `hf/`, `lih/` are missing them; `read_basis` returns empty vectors
and the cint calls then segfault. `gradtime` rejects those at load with a
message and continues to the next file, rather than crashing.

## Measurement hygiene

`time` reports the **min** of N reps, not the mean: this machine drifts several
percent over tens of minutes, so only interleaved or back-to-back comparisons
between two builds are trustworthy.
