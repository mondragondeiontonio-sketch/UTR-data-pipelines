#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
OUT="${1:?usage: run.sh NEW_WORKSPACE [--offline]}"
PY="${PYTHON_BIN:-python3}"
export PYTHONDONTWRITEBYTECODE=1
[[ ! -e "$OUT" ]] || { echo 'Use a new independent workspace' >&2;exit 3; }
export SABETI_WORKSPACE="$OUT/source"
if [[ "${2:-}" == --offline ]];then export SABETI_OFFLINE=1;fi
"$PY" "$HERE/fetch_minimal.py"
"$PY" "$HERE/build_sabeti_official_datasets.py"
"$PY" "$HERE/verify_sabeti_sources.py"
"$PY" "$HERE/finalize_tasks.py" --source-workspace "$SABETI_WORKSPACE" --data-root "$OUT/tasks"
