#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd -- "$HERE/../.." && pwd)"
OUT="${1:?Supply a new independent output directory}"
export PYTHONDONTWRITEBYTECODE=1
[[ ! -e "$OUT" ]] || { echo 'Choose a new output directory; history is preserved' >&2;exit 3; }
PYTHON_BIN="${PYTHON_CORE_BIN:-python3}" bash "$REPO/experiments/rabani/run.sh" --data-root "$OUT/Aminus"
PYTHON_BIN="${PYTHON_CORE_BIN:-python3}" bash "$REPO/extensions/rabani_plus/run.sh" --data-root "$OUT/Aplus"
