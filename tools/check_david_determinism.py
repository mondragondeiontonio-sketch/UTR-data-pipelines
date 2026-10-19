"""Detached, network-disabled second derivation, then exact output comparison."""
import argparse,json,sys,shutil,tempfile,subprocess,hashlib
from pathlib import Path
sys.dont_write_bytecode=True;REPO=Path(__file__).resolve().parents[1];sys.path.insert(0,str(REPO))
from runtime.core import digest,dump,js
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--data-root',type=Path,required=True);p.add_argument('--experiment-dir',type=Path,required=True);a=p.parse_args();cfg=js(a.experiment_dir/'experiment.yaml');source=a.data_root.resolve();second=Path(tempfile.mkdtemp(prefix='david_offline_',dir=source.parent));shutil.copy2(source/'.noncom_workspace.json',second/'.noncom_workspace.json');shutil.copytree(source/'raw',second/'raw');logs=[]
 for stage in ['download','qc','split']:
  r=subprocess.run([sys.executable,str(REPO/'tools/runner.py'),'--experiment-dir',str(a.experiment_dir),'--stage',stage,'--data-root',str(second),'--offline'],capture_output=True,text=True);logs.append({'stage':stage,'exit':r.returncode,'output':r.stdout+r.stderr})
  if r.returncode:dump(source/'receipts/david/OFFLINE_DETERMINISM.json',{'status':'BLOCKED_OFFLINE_REBUILD','logs':logs});raise SystemExit(3)
 checks=[]
 for t in cfg['tasks']:
  left=source/'processed/david'/t['task_id'];right=second/'processed/david'/t['task_id']
  for name in ['seq_label.csv','LABEL_LINEAGE.csv','candidate_ledger.csv','QC_REJECTION_LEDGER.csv','qc_summary.json','rebuild_provenance.json','split/iid_10fold_manifest.csv','split/split_protocol.json']:
   checks.append({'task_id':t['task_id'],'path':name,'first_sha256':digest(left/name),'second_sha256':digest(right/name),'equal':digest(left/name)==digest(right/name)})
 scan=subprocess.run([sys.executable,str(REPO/'tools/verify_no_private_content.py'),'--root',str(REPO),'--exclude-git','--out',str(source/'receipts/david/CODE_PRIVACY_SCAN.json')],capture_output=True,text=True)
 ok=all(r['equal'] for r in checks) and scan.returncode==0;dump(source/'receipts/david/OFFLINE_DETERMINISM.json',{'status':'DETERMINISTIC_EXACT' if ok else 'BLOCKED_DETERMINISM_OR_PRIVACY','dataset_version':cfg['dataset_version'],'second_workspace_id':second.name,'network_enabled_in_second_rebuild':False,'checks':checks,'code_privacy_exit':scan.returncode,'logs':logs});raise SystemExit(0 if ok else 3)
