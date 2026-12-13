# Toolchain for librint (verified 2026-12-12)

No rustup nightly builds librint at the moment: LLVM's GVN pass segfaults on
the module Enzyme produces (llvm/llvm-project#219885, fixed on LLVM main by PR
219929, not in the 23.x release branch that rustc uses). The toolchain is
rustc built from source with that one fix applied to its LLVM.

## Versions

| | commit |
|---|---|
| rust-lang/rust `main` | `a271f94d36d` (2026-12-12) |
| Enzyme (submodule `src/tools/enzyme`, as recorded by that commit) | `1856e5531` |
| LLVM (submodule `src/llvm-project`, as recorded by that commit) | `bd7951a39a64`, 23.1.7 |
| LLVM patch | `llvm-gvn-pr219929.patch` in this directory |

No changes to rustc or Enzyme.

The build this was verified with also had two unrelated local LLVM changes
(LoopIdiomRecognize, libc hdrgen). A build with only the GVN patch has not
been run on 23.1.7; on 23.1.6 the GVN patch alone was sufficient.

## Build

```sh
git clone https://github.com/rust-lang/rust && cd rust
git checkout a271f94d36d
git submodule update --init src/llvm-project src/tools/enzyme
git -C src/llvm-project apply /path/to/librint/toolchain/llvm-gvn-pr219929.patch
```

`bootstrap.toml`:

```toml
profile = "compiler"

[llvm]
download-ci-llvm = false
enzyme = true
link-shared = true
ninja = true
assertions = true
targets = "X86"

[rust]
channel = "nightly"
lld = true
```

```sh
./x build --stage 1 library --set build.submodules=false
rustup toolchain link enzyme build/host/stage1
```

`build.submodules=false` stops bootstrap from resetting the patched LLVM
submodule. A full build (LLVM, Enzyme, rustc, std) took 32 minutes on 16
threads with a warm ccache; expect about an hour cold.

`assertions = true` is what was tested; it is not required. The local build
also had `clang = true` and more LLVM targets, neither needed for librint.

## Building librint

The autodiff flag must reach only the librint crates; in `RUSTFLAGS` it makes
rustc crash on faer's gemm crates. `LooseTypes` is required.

Shared library (Python bindings):

```sh
cargo +enzyme rustc --release --lib -- -Zautodiff=Enable,LooseTypes
```

Bench harness and finite-difference gate:

```sh
cd bench
RUSTC_WRAPPER=../toolchain/rustc-wrapper.sh cargo +enzyme build --release
M=../molecules
./target/release/gradtime fd $M/h2/sto3g.txt $M/h2o/sto3g.txt $M/ch4/sto3g.txt
```

## What was checked with this toolchain

- `gradtime fd`: h2, h2o, ch4 (STO-3G) and h2o/def2-SVP pass.
- `python/tests/test_gradient_fd.py`, `test_energy_pyscf.py`: 11 passed
  (`LIBRINT_SO=target/release/librint.so`; the tracked
  `python/librint/librint.so` is stale).
- Benzene/STO-3G gradient: 1.45 s on one thread, 0.22 s on 16 (Ryzen laptop).
