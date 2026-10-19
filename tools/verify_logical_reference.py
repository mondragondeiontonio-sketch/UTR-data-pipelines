"""Post-rebuild frozen logical oracle check. Never a source/cohort selector."""
import argparse,csv,json,sys
from pathlib import Path
sys.dont_write_bytecode=True;sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from runtime.core import H,digest,dump,js
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--experiment-dir',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);a=p.parse_args();cfg=js(a.experiment_dir/'experiment.yaml');results=[];hashes={}
 for t in cfg['tasks']:
  path=a.data_root/'processed/rabani'/t['task_id']/'seq_label.csv';rows=list(csv.DictReader(open(path)));mapping={r['sequence_sha256']:(float(r['label']),r['sample_uid']) for r in rows};logical=H(''.join(k+'|'+mapping[k][1]+'|'+format(mapping[k][0],'.17g')+'\n' for k in sorted(mapping)));reference=cfg['frozen_logical_reference'][t['task_id']];ok=logical==reference['logical_sha256'] and len(mapping)==reference['N'] and len(rows)==len(mapping);results.append({'task_id':t['task_id'],'N':len(rows),'logical_sha256':logical,'expected_logical_sha256':reference['logical_sha256'],'match':ok});hashes[t['task_id']]=digest(path)
 status='LABEL_AND_COHORT_REPRODUCED' if all(r['match'] for r in results) else 'BLOCKED_LABEL_OR_COHORT_REPRODUCTION';dump(a.data_root/'receipts/rabani/R3_RECONCILIATION.json',{'status':status,'generated_hashes':hashes,'evidence':'FROZEN_LOGICAL_REFERENCE_EXACT_VERIFICATION_AFTER_INDEPENDENT_QC','tasks':results,'legacy_rows_read':False,'reference_hashes_used_for_generation':False,'numerical_tolerance_fallback':'none; if hash differs, run separately authorized full-row comparator'});print(json.dumps({'stage':'R3_LOGICAL_ORACLE','status':status}));raise SystemExit(0 if status=='LABEL_AND_COHORT_REPRODUCED' else 3)
