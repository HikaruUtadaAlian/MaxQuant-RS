#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
mkdir -p "$ROOT/target/test_scratch"
export TMPDIR="$ROOT/target/test_scratch"
export TMP="$ROOT/target/test_scratch"
export TEMP="$ROOT/target/test_scratch"
unset MAXQUANT_RS_SCRATCH_DIR || true

echo "=== [Gate 1/4] cargo fmt --all -- --check ==="
cargo fmt --all -- --check

echo "=== [Gate 2/4] cargo clippy --workspace --all-targets -- -D warnings ==="
cargo clippy --workspace --all-targets -- -D warnings

echo "=== [Gate 3/4] cargo test --workspace ==="
cargo test --workspace

echo "=== [Gate 4/4] Library panic/unwrap hygiene & feature_list.json schema check ==="
python3 - << 'PY'
import json, pathlib, re, sys

root = pathlib.Path(".")
fl = json.loads((root / "harness/feature_list.json").read_text())
features = fl.get("features", [])
assert len(features) == 24, f"Expected 24 features in feature_list.json, got {len(features)}"
passed = sum(1 for f in features if f.get("passes") is True)

# Check library crates (exclude mq-cli and #[cfg(test)] blocks) for bare .unwrap()
bad_hits = []
for rs in sorted((root / "crates").rglob("src/*.rs")):
    if "mq-cli" in rs.parts:
        continue
    txt = rs.read_text()
    prod_part = txt.split("#[cfg(test)]")[0]
    for lineno, line in enumerate(prod_part.splitlines(), 1):
        stripped = line.strip()
        if stripped.startswith("//"):
            continue
        if ".unwrap(" in stripped:
            bad_hits.append(f"{rs}:{lineno}: {stripped}")

if bad_hits:
    print("ERROR: Found bare .unwrap() in library production code:", file=sys.stderr)
    for h in bad_hits:
        print("  " + h, file=sys.stderr)
    sys.exit(1)

print(f"HARNESS_GATE_OK: {passed}/{len(features)} features currently marked passing; 0 bare .unwrap() in library crates.")
PY
