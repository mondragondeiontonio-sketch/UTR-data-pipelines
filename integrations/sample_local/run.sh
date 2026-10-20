#!/usr/bin/env bash
# Historical R2 profile: five varying-length subsets plus three full libraries.
# Current R3 four-task route: current/sample/run.sh.
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONDONTWRITEBYTECODE=1
exec "${PYTHON_BIN:-python3}" "$HERE/../runner.py" --profile sample_local "$@"
