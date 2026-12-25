#!/usr/bin/env bash
# Build pinned upstream SAT/proof-checking binaries (cadical, drat-trim, lrat-check)
# into <target_dir>/bin without installing anything system-wide.
#
# Usage:
#   bash scripts/build_proofcheck_tools.sh [/tmp/proofcheck_tools]
set -euo pipefail

DEST="${1:-/tmp/proofcheck_tools}"
mkdir -p "$DEST/src" "$DEST/bin"

CADICAL_COMMIT="601d873c26b9061c6f35a5a39d59a18ed175010e"
DRATTRIM_COMMIT="2e3b2dc0ecf938addbd779d42877b6ed69d9a985"

if [ ! -d "$DEST/src/cadical" ]; then
  git clone https://github.com/arminbiere/cadical.git "$DEST/src/cadical"
fi
(
  cd "$DEST/src/cadical"
  git checkout "$CADICAL_COMMIT"
  ./configure
  make -j"$(nproc 2>/dev/null || sysctl -n hw.ncpu)"
  cp build/cadical "$DEST/bin/cadical"
)

if [ ! -d "$DEST/src/drat-trim" ]; then
  git clone https://github.com/marijnheule/drat-trim.git "$DEST/src/drat-trim"
fi
(
  cd "$DEST/src/drat-trim"
  git checkout "$DRATTRIM_COMMIT"
  make
  cp drat-trim lrat-check "$DEST/bin/"
)

echo "Built binaries in: $DEST/bin"
echo "Run proof-checks with: PROOFCHECK_BIN_DIR=$DEST/bin python3 -B scripts/run_proofcheck_table2.py --out /tmp/table2_recheck.json"
