# Librint
Librint computes molecular integrals (a Rust port of libcint) and their
gradients with respect to basis-set parameters, using Enzyme automatic
differentiation in rustc (`#[autodiff_reverse]`).

## Toolchain

Librint needs a rustc with Enzyme, and currently one fix in rustc's LLVM, so
no rustup nightly works. In short:

1. check out rust-lang/rust at the commit named in `toolchain/README.md`,
2. apply `toolchain/llvm-gvn-pr219929.patch` to `src/llvm-project`,
3. set `llvm.enzyme = true` and `llvm.download-ci-llvm = false` in
   `bootstrap.toml`,
4. `./x build --stage 1 library --set build.submodules=false`,
5. `rustup toolchain link enzyme build/host/stage1`.

The exact commits, the full `bootstrap.toml` and what was tested are in
[`toolchain/README.md`](toolchain/README.md).

## Build

Shared library (used by the Python package):
```
cargo +enzyme rustc --release --lib -- -Zautodiff=Enable,LooseTypes
```
`LooseTypes` is required. Do not put the flag in `RUSTFLAGS`: it must reach
only the librint crate.

Rust-only benchmark and correctness gate (see [`bench/README.md`](bench/README.md)):
```
cd bench
RUSTC_WRAPPER=../toolchain/rustc-wrapper.sh cargo +enzyme build --release
./target/release/gradtime fd   ../molecules/h2o/sto3g.txt
./target/release/gradtime time ../molecules/c6h6/sto3g.txt
```

## Features

- **Basis-parameter gradients** of the frozen-density Hartree-Fock energy
  (exponents and contraction coefficients), 1e and 2e parts, by Enzyme reverse
  mode. Checked against finite differences by `gradtime fd`.
- **Nuclear (geometry) gradients**: the atom coordinates are active in the
  same reverses at no extra cost. `dscf.danalyticalf_xyz(mol, P)` returns the
  RHF nuclear gradient, shape `(natm, 3)`; checked against finite differences
  and PySCF.
- **Parameters per angular component**: `components.split_components(mol)`
  gives px, py, pz (and the d, f components) exponents and coefficients of
  their own, and the ordinary gradients then return their derivatives
  separately. Functions on centres without a nucleus (PySCF ghost atoms) get
  their position gradient from `dscf.danalyticalf_xyz`.
- **Full derivative tensors** of the overlap, kinetic and nuclear attraction
  integrals with respect to every basis parameter (`dscf.dSu`, `dTu`, `dVu`,
  shape `(nparams, nao, nao)`). Forward or reverse mode is picked per shell
  pair.
- **Spherical and cartesian bases**: every function that takes a density
  accepts it in either basis (`mol.cart = False` or `True`) and tells them
  apart by its size. The derivative tensors (`dSu`, `dTu`, `dVu`) are
  cartesian only.
- **Memory-safe 2e kernel** for the reverse (`src/eri.rs`): cartesian,
  l <= 4, any contraction.
- **Threaded gradient, Fock build and derivative tensors** on rayon. `LIBRINT_NUM_THREADS` caps
  the thread count (1 = serial); unset uses all cores.
- **`eri-shape-spec`** (cargo feature, off by default): 2e kernels specialized
  on the s/p quartet shape. Experimental; add `--features eri-shape-spec` to
  either build command.

## Python interface
We use uv. To install it:
```
curl -LsSf https://astral.sh/uv/install.sh | sh
```
then
```
uv sync
```
The package loads `python/librint/librint.so`; set `LIBRINT_SO` to use a fresh
build, e.g. `LIBRINT_SO=target/release/librint.so`.
