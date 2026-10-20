#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd -- "$HERE/../.." && pwd)"
OUT="${1:?Supply a new independent output directory}"
MODE="${2:-run}"
PY="${PYTHON_SOURCE_BIN:-python3}"
export PYTHONDONTWRITEBYTECODE=1

case "$MODE" in
  run)
    [[ ! -e "$OUT" ]] || { echo 'Choose a new output directory; history is preserved' >&2; exit 3; }
    "$PY" "$REPO/integrations/runner.py" --profile sample_full_libraries --data-root "$OUT"
    PYTHON_BIN="$PY" bash "$REPO/integrations/sample_varying_merged/run.sh" --data-root "$OUT"
    ;;
  --verify-only)
    [[ -d "$OUT" ]] || { echo 'Output directory does not exist' >&2; exit 3; }
    "$PY" "$REPO/integrations/runner.py" --profile sample_full_libraries --data-root "$OUT" --stage verify
    PYTHON_BIN="$PY" bash "$REPO/integrations/sample_varying_merged/run.sh" --data-root "$OUT" --verify-only
    ;;
  *)
    echo 'Usage: current/sample/run.sh NEW_OUTPUT [--verify-only]' >&2
    exit 2
    ;;
esac

"$PY" - "$OUT" <<'PY'
import json, pathlib, sys

root = pathlib.Path(sys.argv[1])
expected = {
    'F136____rl': 100017,
    'F139____rl': 308882,
    'F140____rl': 210641,
    'F141__varying_length_25to100__rl': 106530,
}
total = 0
for task, n in expected.items():
    report = json.loads((root / 'processed' / task / 'VALIDATION.json').read_text())
    if report.get('training') is not False:
        raise SystemExit(f'{task}: training flag is not false')
    if report.get('N') != n:
        raise SystemExit(f'{task}: N={report.get("N")} expected {n}')
    if report.get('status') not in ('PASS', 'DECLARED_SOURCE_LAYER_QC_SPLIT_VERIFIED'):
        raise SystemExit(f'{task}: unexpected status {report.get("status")}')
    total += n
print(f'Sample R3 verification PASS: 4 tasks, {total:,} sequence-label rows')
PY
