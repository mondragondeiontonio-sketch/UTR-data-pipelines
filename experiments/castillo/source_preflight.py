"""Original public acquisition interface; scientific reconstruction stays blocked."""
import argparse,json,sys
from pathlib import Path
sys.dont_write_bytecode=True;ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from runtime.core import js,download_asset,asset_path,verify_asset,Blocked,fail,dump
p=argparse.ArgumentParser();p.add_argument('--stage',choices=['download','qc','split','verify','all'],default='all');p.add_argument('--data-root',type=Path);p.add_argument('--offline',action='store_true');a=p.parse_args()
try:
 if a.stage not in ['download','verify']:fail('BLOCKED_COHORT_AND_SPLIT_PROVENANCE','No scientific QC/split executed: approved cohort derivation and per-UID global assignment dependencies are not closed')
 if a.data_root is None:fail('BLOCKED_DATA_ROOT','supply fresh dedicated data-root')
 raw=a.data_root.absolute()
 if any(x.is_symlink() for x in [raw,*raw.parents]):fail('BLOCKED_RESTRICTED_PATH','symlink root')
 root=raw.resolve()
 if root==Path('/') or root.is_relative_to(ROOT) or root.is_relative_to(Path('/mnt/g')) or root.is_relative_to(Path('/mnt/d')):fail('BLOCKED_RESTRICTED_PATH','historical/private/code root forbidden')
 assets=js(Path(__file__).with_name('sources.yaml'))['assets']
 if a.stage=='download':
  result={'source_status':'PUBLIC_SOURCE_VERIFIED','scientific_reconstruction':'BLOCKED','assets':[download_asset(root,'castillo',x,offline=a.offline) for x in assets]};dump(root/'receipts/castillo/download.json',result);print(json.dumps(result));raise SystemExit(0)
 for x in assets:verify_asset(asset_path(root,'castillo',x),x)
 fail('BLOCKED_COHORT_AND_SPLIT_PROVENANCE','Source checks alone do not verify labels/QC/splits')
except (Blocked,FileNotFoundError) as e:
 print(json.dumps({'experiment':'castillo','status':e.code if isinstance(e,Blocked) else 'BLOCKED_REQUIRED_ASSET','detail':e.detail if isinstance(e,Blocked) else str(e)}));raise SystemExit(3)
