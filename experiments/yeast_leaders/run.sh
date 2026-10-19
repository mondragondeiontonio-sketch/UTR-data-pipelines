#!/usr/bin/env bash
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd -- "$HERE/../.." && pwd)"
export PYTHONDONTWRITEBYTECODE=1
exec "${PYTHON_BIN:-python3}" "$REPO/tools/source_only_entry.py" --experiment yeast_leaders "$@"
