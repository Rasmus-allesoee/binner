#!/usr/bin/env bash
# E057: build strobealign 0.20.0 with strobealign-em.patch (EM over tied placements in
# --aemb, `--aemb-em N` and `--aemb-classes PATH`). The release tarball is checked against
# its sha256; the toolchain comes from conda-forge through `pixi exec`, so the project's
# environments do not change. Crates come from crates.io, pinned by the release's Cargo.lock.
#
# Usage: bash build-strobealign-em.sh DEST_DIR   -> DEST_DIR/strobealign (the patched binary)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$1"
DEST="$(cd "$1" && pwd)"  # absolute: the build runs in another folder
URL=https://github.com/ksahlin/strobealign/archive/refs/tags/v0.20.0.tar.gz
SHA=651439789346c297b58f7774db6242b475eac9d38e7f16894b5b9eb17296447b
PIXI="${PIXI:-pixi}"
WORK="$(mktemp -d)"
curl -sL --max-time 300 -o "$WORK/src.tar.gz" "$URL"
echo "$SHA  $WORK/src.tar.gz" | sha256sum -c - 2> /dev/null || echo "$SHA  $WORK/src.tar.gz" | shasum -a 256 -c -
tar -xzf "$WORK/src.tar.gz" -C "$WORK"
cd "$WORK/strobealign-0.20.0"
if command -v patch > /dev/null; then
  patch -p1 < "$HERE/strobealign-em.patch"
else
  git apply -p1 "$HERE/strobealign-em.patch"
fi
SPECS=(-s rust -s c-compiler -s cxx-compiler)
[ "$(uname)" = Linux ] && SPECS+=(-s binutils)  # cc-rs needs `ar`, which a bare VM lacks
# pixi exec runs no activation scripts, so the compilers and `ar` are named explicitly.
"$PIXI" exec "${SPECS[@]}" -- bash -c '
  pick() { for t in "$@"; do command -v "$t" && return; done; ls "$CONDA_PREFIX"/bin/*-"$1" 2> /dev/null | head -1; }
  export CC="${CC:-$(pick cc gcc clang)}" CXX="${CXX:-$(pick c++ g++ clang++)}" AR="${AR:-$(pick ar)}"
  echo "CC=$CC CXX=$CXX AR=$AR"
  cargo build --release --locked'
cp target/release/strobealign "$DEST/strobealign"
"$DEST/strobealign" --version
rm -rf "$WORK"
