#!/usr/bin/env bash
# Everything, in the order that fails fastest: the library's formatting,
# lint and tests, then the module the page loads, then the page.
#
# The page's tools come from `playground/node_modules` (`npm install` there
# once), and wasm-pack from the PATH (`cargo install wasm-pack`, or npm).
# Playwright's Chromium once too (`npx playwright install chromium` there).
# WASM_PACK, TSC, VITE and PLAYWRIGHT override where each is found.
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.cargo/bin:$PATH"
bin="$PWD/playground/node_modules/.bin"
WASM_PACK=${WASM_PACK:-$(command -v wasm-pack || echo wasm-pack)}
TSC=${TSC:-$bin/tsc}
VITE=${VITE:-$bin/vite}
PLAYWRIGHT=${PLAYWRIGHT:-$bin/playwright}
for tool in "$WASM_PACK" "$TSC" "$VITE" "$PLAYWRIGHT"; do
  [ -x "$tool" ] || { echo "$tool is missing: run \`npm install\` in playground/" >&2; exit 1; }
done

echo "── format and lint ───────────────────────────────────────────"
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings

echo "── the library ───────────────────────────────────────────────"
cargo test --workspace

echo "── the module the page loads ─────────────────────────────────"
rustup target list --installed | grep -qx wasm32-unknown-unknown \
  || rustup target add wasm32-unknown-unknown
"$WASM_PACK" build crates/nurbs-wasm --target web \
  --out-dir ../../playground/src/pkg --out-name nurbs

echo "── the page ──────────────────────────────────────────────────"
(cd playground && "$TSC" --noEmit -p .)
(cd playground && "$VITE" build)

echo "── the page, in a browser ────────────────────────────────────"
# On NURBS_PORT, 4174 if unset. A preview left over on it would be tested
# instead of this build: stopped first — so to keep one's own preview
# running, give the check another port.
port=${NURBS_PORT:-4174}
lsof -ti tcp:"$port" | xargs kill 2>/dev/null || true
(cd playground && NURBS_PORT=$port "$PLAYWRIGHT" test)
