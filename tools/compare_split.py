"""Explicit comparison only; never imported by runner/generator."""
import argparse,csv,gzip,json,sys
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]));from runtime.core import table,dump,Blocked,digest,H

def compare(generated,reference,out):
 def load(p):
  with (gzip.open(p,'rt',newline='') if str(p).endswith('.gz') else open(p,newline='')) as f:
   result={}
   for r in csv.DictReader(f):
    key=r.get('sequence_sha256') or r.get('sample_uid') or r.get('record_id');fold=r.get('fold',r.get('outer_fold',''))
    if key in result and result[key]!=fold:raise ValueError('reference duplicate crossfold identity')
    result[key]=(fold,r.get('sample_uid') or r.get('record_id') or '')
   return result
 a=load(generated);b=load(reference);diff=[]
 for key in sorted(a.keys()|b.keys()):
  if key not in a:reason='REFERENCE_ONLY'
  elif key not in b:reason='GENERATED_ONLY'
  elif a[key][0]!=b[key][0]:reason='FOLD_REASSIGNED'
  elif a[key][1]!=b[key][1]:reason='STABLE_ID_DIFF'
  else:continue
  diff.append({'sequence_sha256':key,'generated_fold':a.get(key,('',''))[0],'reference_fold':b.get(key,('',''))[0],'reason':reason})
 table(Path(out)/'split_diff.csv',diff,['sequence_sha256','generated_fold','reference_fold','reason']);result={'status':'HISTORICAL_FOLD_ASSIGNMENTS_REPRODUCED' if not diff else 'HISTORICAL_SPLIT_MISMATCH','N_generated':len(a),'N_reference':len(b),'N_diffs':len(diff),'reference_used_for_generation':False};result.update(generated_file_sha256=digest(generated),reference_file_sha256=digest(reference),BYTE_IDENTICAL_MANIFEST=digest(generated)==digest(reference),generated_logical_sha256=H(''.join(k+'|'+a[k][1]+'|'+a[k][0]+'\n' for k in sorted(a))),reference_logical_sha256=H(''.join(k+'|'+b[k][1]+'|'+b[k][0]+'\n' for k in sorted(b))));dump(Path(out)/'split_comparison.json',result);return result
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--generated',required=True);p.add_argument('--reference',required=True);p.add_argument('--out',required=True);p.add_argument('--policy',choices=['strict-historical','informational-new-version'],default='strict-historical');p.add_argument('--dataset-version',default='');a=p.parse_args()
 if a.policy=='informational-new-version' and a.dataset_version!='DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1':raise SystemExit('BLOCKED_VERSION')
 r=compare(a.generated,a.reference,a.out)
 if a.policy=='informational-new-version':
  r.update(status='DIFFERENT_EXPECTED_NEW_VERSION' if r['N_diffs'] else 'HISTORICAL_FOLD_ASSIGNMENTS_REPRODUCED',historical_fold_status='HISTORICAL_FOLD_NOT_APPLICABLE_TO_NEW_VERSION',policy=a.policy,dataset_version=a.dataset_version);dump(Path(a.out)/'split_comparison.json',r)
 print(json.dumps(r));raise SystemExit(0 if r['N_diffs']==0 or a.policy=='informational-new-version' else 3)
