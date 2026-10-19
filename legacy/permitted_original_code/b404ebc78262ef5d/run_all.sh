#!/usr/bin/env bash
printf "%s\n" "SOURCE_ONLY_LEGACY: see metadata/additional_source_index.json" >&2
exit 3
#!/usr/bin/env bash
set -euo pipefail
pipeline_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
work_dir="${1:?usage: run_all.sh NEW_WORKSPACE_DIRECTORY}"
"${PYTHON_BIN:-/usr/bin/python}" "$pipeline_dir/scripts/00_download.py" --workspace "$work_dir"
"${PYTHON_BIN:-/usr/bin/python}" "$pipeline_dir/scripts/01_qc.py" --workspace "$work_dir"
"${PYTHON_BIN:-/usr/bin/python}" "$pipeline_dir/scripts/02_labels.py" --workspace "$work_dir"
"${PYTHON_BIN:-/usr/bin/python}" "$pipeline_dir/scripts/03_export.py" --workspace "$work_dir"
"${PYTHON_BIN:-/usr/bin/python}" "$pipeline_dir/scripts/04_validate.py" --workspace "$work_dir"
