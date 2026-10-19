#!/usr/bin/env bash
# Author-published QC tables. Download code lives here; raw data stay outside code.
set -Eeuo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd -- "$HERE/../.." && pwd)"
PY="${PYTHON_BIN:-python3}"
export PYTHONDONTWRITEBYTECODE=1
stage=all
version=DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1
root="$REPO/../work/david"
offline=0
resume=0
force=0
while (($#)); do
  case "$1" in
    --dataset-version) version="${2:?missing version}"; shift 2;;
    --stage) stage="${2:?missing stage}"; shift 2;;
    --data-root) root="${2:?missing data-root}"; shift 2;;
    --offline|--verify-download) offline=1; shift;;
    --resume) resume=1; shift;;
    --force-download) force=1; shift;;
    --help) echo 'Usage: run.sh --stage {download|qc|split|verify|all} --data-root DIR [--offline] [--resume] [--force-download]'; exit 0;;
    *) echo "Unknown argument: $1" >&2; exit 2;;
  esac
done
[[ "$version" == DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1 ]] || { echo "BLOCKED_VERSION: legacy version is audit-only; use strict comparator" >&2; exit 3; }
case "$stage" in download|qc|split|verify|all) ;; *) echo 'Invalid stage' >&2; exit 2;; esac
if [[ "$stage" == download || "$stage" == all ]]; then
  # Build a fresh, bounded workspace; never fall back to historical files.
  "$PY" - "$REPO" "$root" "$HERE/sources.yaml" <<'PY'
import sys,json
from pathlib import Path
sys.dont_write_bytecode=True
if sys.version_info[:3]!=(3,12,3):raise SystemExit('BLOCKED_RUNTIME_VERSION: CPython 3.12.3 required')
repo=Path(sys.argv[1]);sys.path.insert(0,str(repo))
from runtime.core import dump,js,validate_asset,Blocked
root=Path(sys.argv[2])
if root.is_symlink() or 'private_resources' in str(root.resolve()).lower():raise SystemExit('BLOCKED_PRIVATE_PATH')
root.mkdir(parents=True,exist_ok=True);marker=root/'.noncom_workspace.json'
if not marker.exists():
 if any(root.iterdir()):raise SystemExit('BLOCKED_LEGACY_WORKSPACE: new empty workspace required')
 dump(marker,{'kind':'INDEPENDENT_PUBLIC_DOWNLOAD_WORKSPACE','version':1})
elif js(marker).get('kind')!='INDEPENDENT_PUBLIC_DOWNLOAD_WORKSPACE':raise SystemExit('BLOCKED_LEGACY_WORKSPACE')
if any(p.is_symlink() for p in root.rglob('*')):raise SystemExit('BLOCKED_PRIVATE_PATH')
for a in js(sys.argv[3])['assets']:validate_asset(a)
(root/'raw/david').mkdir(parents=True,exist_ok=True);(root/'receipts/david').mkdir(parents=True,exist_ok=True)
PY
  records="$root/receipts/david/shell_download_records.jsonl"
  : > "$records"
  while IFS=$'\t' read -r id filename expected_bytes expected_sha url; do
    destination="$root/raw/david/$filename"
    method=NETWORK_DOWNLOADED
    resolved="$url"
    http_status=200
    if [[ "$offline" == 1 || ( "$resume" == 1 && "$force" == 0 && -f "$destination" ) ]]; then
      method=CACHED_VERIFIED
      http_status=0
    else
      command -v curl >/dev/null || { echo 'curl is required for download' >&2; exit 3; }
      response="$(curl --fail --location --silent --show-error --proto '=https' --proto-redir '=https' --retry 2 --connect-timeout 20 --max-time 180 --output "$destination.part" --write-out '%{url_effective}\t%{http_code}' "$url")"
      IFS=$'\t' read -r resolved http_status <<< "$response"
    fi
    checked="$destination"
    [[ "$method" == NETWORK_DOWNLOADED ]] && checked="$destination.part"
    "$PY" - "$checked" "$expected_bytes" "$expected_sha" <<'PY'
import sys,hashlib
from pathlib import Path
p=Path(sys.argv[1])
if not p.is_file() or p.is_symlink():raise SystemExit('BLOCKED_REQUIRED_ASSET')
h=hashlib.sha256()
with p.open('rb') as f:
 for b in iter(lambda:f.read(1048576),b''):h.update(b)
if p.stat().st_size!=int(sys.argv[2]) or h.hexdigest()!=sys.argv[3]:raise SystemExit('BLOCKED_SOURCE_HASH')
PY
    [[ "$method" != NETWORK_DOWNLOADED ]] || mv -- "$destination.part" "$destination"
    "$PY" - "$records" "$id" "$filename" "$url" "$resolved" "$method" "$http_status" "$expected_bytes" "$expected_sha" <<'PY'
import sys,json,datetime
r=dict(zip(['source_id','filename','requested_URL','resolved_URL','method','HTTP_status','bytes','sha256'],sys.argv[2:]));r['bytes']=int(r['bytes']);r['HTTP_status']=int(r['HTTP_status']);r['UTC']=datetime.datetime.now(datetime.timezone.utc).isoformat();r['runtime']=sys.version.split()[0];r['downloader']='curl in experiments/david/run.sh'
with open(sys.argv[1],'a') as f:f.write(json.dumps(r)+'\n')
PY
  done < <("$PY" - "$HERE/sources.yaml" <<'PY'
import sys,json
for a in json.load(open(sys.argv[1]))['assets']:print('\t'.join(str(a[k]) for k in ['source_id','filename','bytes','sha256','url']))
PY
  )
  "$PY" - "$records" "$root/receipts/david/download_receipt.json" <<'PY'
import sys,json
from pathlib import Path
r=[json.loads(x) for x in Path(sys.argv[1]).read_text().splitlines()];assert len(r)==4
Path(sys.argv[2]).write_text(json.dumps({'status':'ALL_DECLARED_ASSETS_VERIFIED','assets':r,'required_unresolved':[],'dataset_version':'DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1','replay_level':'AUTHOR_PROCESSED_SOURCE_TO_BENCHMARK_QC_AND_IID','author_QC_start':'RESEARCHER_ACCEPTED','publish':'NOT_AUTHORIZED'},indent=2)+'\n')
PY
fi
if [[ "$stage" != download ]]; then
  stages=("$stage")
  [[ "$stage" != all ]] || stages=(qc split verify)
  for current in "${stages[@]}"; do
    if [[ "$current" == verify ]]; then
      "$PY" "$REPO/tools/check_david_determinism.py" --experiment-dir "$HERE" --data-root "$root"
    fi
    "$PY" "$REPO/tools/runner.py" --experiment-dir "$HERE" --stage "$current" --data-root "$root" --offline --dataset-version "$version"
  done
fi
