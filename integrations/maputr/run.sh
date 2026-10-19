#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
OUT="${1:?usage: run.sh NEW_WORKSPACE}"
export PYTHONDONTWRITEBYTECODE=1
export PYTHON="${PYTHON_BIN:-python3}"
[[ ! -e "$OUT" ]] || { echo 'Use a new independent workspace' >&2;exit 3; }
bash "$HERE/run_public_build.sh" "$OUT/public" "$OUT/sources"
"$PYTHON" "$HERE/finalize_tasks.py" --build-root "$OUT/public/build" --data-root "$OUT/tasks"
