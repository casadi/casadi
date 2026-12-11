#!/bin/bash
# Haskell binding checks against a build tree, as CI runs them.
#
# Usage: check.sh <build dir>|<casadi dir> [example ...]
#   <build dir>  a cmake build with -DWITH_HASKELL=ON: <build>/swig/haskell holds gen/ (the modules)
#                and libcasadi_haskell_wrap, <build>/lib libcasadi and the plugins
#   <casadi dir> an unpacked casadi-<os>-haskell.zip: the package in <casadi dir>/haskell
# Compiles the modules once with ghc, runs test/haskell (Main.hs), then every docs/examples/haskell
# example in a scratch directory. CASADI_HASKELL_CHECK_OUT keeps the objects and logs.
set -e -o pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
build=$(cd "$1" && pwd); shift
ext=so; [ "$(uname)" = Darwin ] && ext=dylib
if [ -d "$build/haskell/src" ]; then
  src=$build/haskell/src
  export CASADI_HASKELL_LIB=$build/libcasadi_haskell_wrap.$ext
else
  src=$build/swig/haskell/gen
  export CASADI_HASKELL_LIB=$build/swig/haskell/libcasadi_haskell_wrap.$ext CASADI_PLUGIN_SEARCH_PATH=$build/lib
  # plugins built from external projects (uno -> libhighs) find their dependencies here
  export LD_LIBRARY_PATH=$build/lib:$build/external_projects/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
fi
out=${CASADI_HASKELL_CHECK_OUT:-$(mktemp -d)}
mkdir -p "$out/bin"
ghc --version
ghc -O0 -i"$src" -outputdir "$out/obj" --make -c "$src"/Casadi.hs "$src"/Casadi/*.hs "$src"/Casadi/*/*.hs > "$out/modules.log" 2>&1 || { grep -v '^\[' "$out/modules.log"; exit 1; }

# Each program gets a copy of the module objects, so that builds do not race on them
build_prog() {
  rm -rf "$out/obj_$1" && cp -r "$out/obj" "$out/obj_$1"
  ghc -O0 -rtsopts -Wno-x-partial -i"$src" -i"$root/test/haskell" -outputdir "$out/obj_$1" -o "$out/bin/$1" "$2" > "$out/$1.build.log" 2>&1 \
    || { grep -v '^\[\|^Linking' "$out/$1.build.log"; return 1; }
  rm -rf "$out/obj_$1"
}

build_prog tests "$root/test/haskell/Main.hs"
(cd "$out" && CASADI_TEST_DATA=$root/test/data "$out/bin/tests")

run=$(mktemp -d)
cp "$root"/docs/examples/python/*.mo "$run/"
export CASADI_SRC=$root CASADI_FMI_HEADERS=$root/external_packages/FMI-Standard-3.0/headers CASADI_NL_FILES=$root/docs/examples/nl_files
fail=0
# macOS has no timeout(1)
to=$(command -v timeout || command -v gtimeout || true)
[ $# -eq 0 ] && set -- $(cd "$root/docs/examples/haskell" && ls *.hs | sed 's/\.hs$//')
for n in "$@"; do
  if [ "$n" = modelica_fmu_import ] && ! command -v omc > /dev/null; then
    echo "skip $n (no omc)"
    continue
  fi
  if ! build_prog "$n" "$root/docs/examples/haskell/$n.hs"; then
    echo "FAIL $n (build)"
    fail=1
  elif (cd "$run" && ${to:+$to 1200} "$out/bin/$n" > "$n.log" 2>&1); then
    echo "ok   $n"
  else
    echo "FAIL $n"
    tail -30 "$run/$n.log"
    fail=1
  fi
done
exit $fail
