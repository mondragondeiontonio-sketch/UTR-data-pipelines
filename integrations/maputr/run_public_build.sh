#!/usr/bin/env bash
# One-command reproduction of the MapUTR single-sequence activity tables from
# public sources only.
#
#   ./run_public_build.sh [OUT_ROOT] [SOURCES_DIR]
#
# Defaults:
#   OUT_ROOT     ./output_public
#   SOURCES_DIR  ./sources
#
# Steps: fetch (git @ pinned commit, 10 GEO FASTA, Supplementary Data 1)
#        build (allele sequences + own UMI + PASS3 + per-replicate-mean label)
#        verify (independent re-derivation, bit-exact, checksum manifest)
#
# Any failure leaves INCOMPLETE_DO_NOT_USE in OUT_ROOT and exits non-zero.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${1:-$HERE/output_public}"
SOURCES="${2:-$HERE/sources}"
PYTHON="${PYTHON:-python3}"

if [[ -e "$OUT_ROOT" && -n "$(ls -A "$OUT_ROOT" 2>/dev/null || true)" ]]; then
  echo "ERROR: OUT_ROOT is not empty: $OUT_ROOT" >&2
  echo "       choose a new directory; this pipeline never overwrites outputs." >&2
  exit 2
fi

mkdir -p "$OUT_ROOT"
echo "== sources: $SOURCES"
echo "== output : $OUT_ROOT"

echo
echo "== [1/3] fetch"
"$PYTHON" -I "$HERE/build_maputr_public.py" \
  --stage fetch --sources "$SOURCES" --out "$OUT_ROOT/fetch"

echo
echo "== [2/3] build"
"$PYTHON" -I "$HERE/build_maputr_public.py" \
  --stage build --sources "$SOURCES" --out "$OUT_ROOT/build"

echo
echo "== [3/3] independent verification"
"$PYTHON" -I "$HERE/verify_public_build.py" \
  --out "$OUT_ROOT/build" --sources "$SOURCES" 2>&1 | tee "$OUT_ROOT/build/VERIFY.log"

cat <<EOF

Done.
  tables:     $OUT_ROOT/build/3UTR/MapUTR/*/
  report:     $OUT_ROOT/build/BUILD_REPORT.json
  checksums:  $OUT_ROOT/build/SOURCE_SHA256SUMS.txt
  verify log: $OUT_ROOT/build/VERIFY.log

The build is deterministic: two runs from the same inputs are byte-identical.
EOF
