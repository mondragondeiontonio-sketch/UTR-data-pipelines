import argparse,json,sys
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]));from runtime.core import js,validate_asset,Blocked
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('manifest');a=p.parse_args()
 try:
  m=js(a.manifest)
  for asset in m['assets']:validate_asset(asset)
  print(json.dumps({'asset_schema_valid':True,'unresolved':m['required_unresolved'],'public_cold_start':'NOT_TESTED'}))
 except Blocked as e:print(e,file=sys.stderr);raise SystemExit(3)
