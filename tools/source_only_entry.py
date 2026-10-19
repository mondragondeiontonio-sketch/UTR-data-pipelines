"""Inspect historical code without falsely claiming public reconstruction."""
import argparse,json,sys
from pathlib import Path
sys.dont_write_bytecode=True
p=argparse.ArgumentParser();p.add_argument('--experiment',required=True);p.add_argument('--stage',choices=['download','qc','split','verify','all'],default='all');p.add_argument('--data-root');p.add_argument('--offline',action='store_true');a=p.parse_args()
root=Path(__file__).resolve().parents[1]
if a.experiment not in {'castillo','danio','geisberg','maputr','penta','sabeti','sample','su','tria','virus197','yeast_leaders'}:p.error('unknown source-only experiment')
print(json.dumps({'experiment':a.experiment,'stage':a.stage,'source_code_status':'PROTECTED_EMPTY_INTERFACE' if a.experiment=='penta' else 'SOURCE_CODE_AVAILABLE_WITH_EXPLICIT_REFERENCE_EXCLUSIONS','public_reconstruction_status':'PUBLIC_RECONSTRUCTION_BLOCKED','reason':'Independent public source/QC/split adapter is not connected; historical source is indexed in metadata/legacy_code_index.csv; no cohort or old-fold fallback'}));raise SystemExit(3)
