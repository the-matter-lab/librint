#!/bin/bash
# Add the autodiff flag only for the librint crates (faer's gemm crates ICE with it).
rustc="$1"; shift
# rustup puts the toolchain lib dir on LD_LIBRARY_PATH; rustc then takes its sysroot (and the Enzyme plugin) from there.
export LD_LIBRARY_PATH="$(dirname "$rustc")/../lib"
name=""; prev=""
for a in "$@"; do [ "$prev" = "--crate-name" ] && name="$a"; prev="$a"; done
case "$name" in
  librint|gradtime|librint_bench|primaltime|adcmp|xyz) exec "$rustc" "$@" -Z "autodiff=Enable,LooseTypes${AD_EXTRA:+,$AD_EXTRA}" $EXTRA_FLAGS ;;
  *) exec "$rustc" "$@" ;;
esac
