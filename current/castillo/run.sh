#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd -- "$HERE/../.." && pwd)"
OUT="${1:?Supply a new independent output directory}"
export PYTHONDONTWRITEBYTECODE=1
[[ ! -e "$OUT" ]] || { echo 'Choose a new output directory; history is preserved' >&2;exit 3; }
PYTHON_BIN="${PYTHON_CORE_BIN:-python3}" bash "$REPO/extensions/castillo_defined/run.sh" --data-root "$OUT/defined"
PYTHON_BIN="${PYTHON_CORE_BIN:-python3}" bash "$REPO/extensions/castillo_random_public/run.sh" --data-root "$OUT/random"
