#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd -- "$HERE/../.." && pwd)"
OUT="${1:?Supply a new independent output directory}"
export PYTHONDONTWRITEBYTECODE=1
[[ ! -e "$OUT" ]] || { echo 'Choose a new output directory; history is preserved' >&2;exit 3; }
PYTHON_BIN="${PYTHON_SOURCE_BIN:-python3}" bash "$REPO/integrations/rabani_native_median/run.sh" --data-root "$OUT"
