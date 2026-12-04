#!/usr/bin/env bash
# run_tests.sh -- top-level harness for the wasm+TS bindings.
#
# Two layers:
#   (1) TypeScript declaration-file typechecking via `tsc --noEmit`
#       against test_typecheck.ts + casadi.d.ts.  This is the main
#       guardrail when extending typemap macros / casadi.i type
#       annotations -- a regression in `xTsStub` plumbing surfaces
#       here as a tsc error.
#   (2) Node runtime smoke check via test_runtime.cjs.  Loads the
#       generated module, asserts module shape + a small symbolic
#       eval (SX.sym -> sin -> jacobian -> Func).
#
# Both layers depend on a populated build-wasm/swig/wasm-js
# directory; the script bails with SKIP if .d.ts / .js are missing.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WASM_DIR="$(cd "$HERE/../../build-wasm/swig/wasm-js" 2>/dev/null && pwd || true)"

if [[ -z "$WASM_DIR" || ! -f "$WASM_DIR/casadi.d.ts" || ! -f "$WASM_DIR/casadi.js" ]]; then
  echo "SKIP: build-wasm output missing.  Build it first:"
  echo "  (cd $(realpath "$HERE/../../build-wasm") && ./run.sh build)"
  exit 2
fi

# Windows runners have python, not python3
"$(command -v python3 || command -v python)" "$HERE/wasm_staging.py"
node "$HERE/wasm_manifest.cjs"
node "$HERE/wasm_loader.cjs"
node "$HERE/wasm_plugins.cjs"

echo "==> casadi.d.ts: $(wc -l < "$WASM_DIR/casadi.d.ts") lines"
echo "==> tsc typecheck (test_typecheck.ts)"
cd "$HERE"
tsc --noEmit -p tsconfig.json
echo "ok -- typecheck passed"
echo

echo "==> node runtime test (test_runtime.cjs)"
node "$HERE/test_runtime.cjs"
echo

# Every test file, so that none can be left out by accident.  Modules
# shared with other tests (_helpers.js, wasm_plugins.js) are not tests.
failed=()
for f in "$HERE"/*.js; do
  name=$(basename "$f")
  case "$name" in _*.js|wasm_plugins.js|tsc_stubs.js) continue ;; esac
  echo "==> node $name"
  node "$f" || failed+=("$name")
  echo
done

# casadi.d.ts against tsc: the bare declarations, the types/ fixtures,
# and the .js suite above with --checkJs.
echo "==> node tsc_stubs.js"
node "$HERE/tsc_stubs.js" || failed+=("tsc_stubs.js")

if (( ${#failed[@]} )); then
  echo "FAILED: ${failed[*]}"
  exit 1
fi
