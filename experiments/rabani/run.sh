#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd -- "$HERE/../.." && pwd)"
PY="${PYTHON_BIN:-python3}"
export PYTHONDONTWRITEBYTECODE=1
stage=all
root="$REPO/../work/rabani"
extra=()
while (($#)); do
  case "$1" in
    --stage) stage="${2:?}"; shift 2;;
    --data-root) root="${2:?}"; shift 2;;
    --offline|--resume|--force-download|--verify-download) extra+=("$1"); shift;;
    --dataset-version) extra+=("$1" "${2:?}"); shift 2;;
    --help) echo 'Usage: run.sh --stage {download|qc|split|verify|all} --data-root DIR [--offline]. CPython3.12.3 + numpy2.2.6 required.'; exit 0;;
    *) echo "Unknown argument: $1" >&2; exit 2;;
  esac
done
case "$stage" in download|qc|split|verify|all) ;; *) exit 2;; esac
stages=("$stage")
[[ "$stage" != all ]] || stages=(download qc split verify)
for current in "${stages[@]}"; do
  "$PY" "$REPO/tools/runner.py" --experiment-dir "$HERE" --stage "$current" --data-root "$root" "${extra[@]}"
  if [[ "$current" == qc ]]; then
    # Separate post-QC verification: never reads a legacy target/cohort/manifest.
    "$PY" "$REPO/tools/verify_logical_reference.py" --experiment-dir "$HERE" --data-root "$root"
  fi
done
