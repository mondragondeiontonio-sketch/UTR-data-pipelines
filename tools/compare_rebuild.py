"""Isolated legacy comparison. Never imported by reconstruction or split code."""
import argparse,csv,gzip,json,sys,hashlib,math
from pathlib import Path
sys.dont_write_bytecode=True;sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from runtime.core import H,digest,dump,table,Blocked

def quantile(v,p):
 if not v:return None
 v=sorted(v);x=(len(v)-1)*p;i=int(x);return v[i]+(v[min(i+1,len(v)-1)]-v[i])*(x-i)
def load(path,new):
 result={};duplicates=0
 with (gzip.open(path,'rt',newline='') if str(path).endswith('.gz') else open(path,newline='')) as f:
  for r in csv.DictReader(f):
   s=r['sequence'];h=H(s);label=float(r['label'] if new else r['y_raw']);uid=r.get('sample_uid') or r.get('record_uid') or r.get('record_id','')
   if h in result:duplicates+=1
   result[h]=(label,uid)
 return result,duplicates

def compare(generated,reference,out,task,atol=1e-10,rtol=1e-12,informational=False):
 a,da=load(generated,True);b,db=load(reference,False);diff=[];errs=[];exact=0;bad=0;identity=0
 for h in sorted(a.keys()|b.keys()):
  reason=[]
  if h not in a:reason.append('LEGACY_ONLY')
  elif h not in b:reason.append('NEW_ONLY')
  else:
   err=abs(a[h][0]-b[h][0]);errs.append(err);exact+=a[h][0]!=b[h][0]
   if err>atol+rtol*abs(b[h][0]):bad+=1;reason.append('LABEL_BEYOND_APPROVED_TOLERANCE')
   if a[h][1]!=b[h][1]:identity+=1;reason.append('STABLE_ID_DIFF')
  if reason:diff.append({'sequence_sha256':h,'new_sample_uid':a.get(h,(None,''))[1],'legacy_sample_uid':b.get(h,(None,''))[1],'new_label':a.get(h,('',))[0],'legacy_label':b.get(h,('',))[0],'reason':';'.join(reason)})
 pass_r3=not(a.keys()!=b.keys() or bad or identity or da or db)
 def logical(x):return H(''.join(h+'|'+x[h][1]+'|'+format(x[h][0],'.17g')+'\n' for h in sorted(x)))
 result={'task_id':task,'status':'LABEL_AND_COHORT_REPRODUCED' if pass_r3 else 'DIFFERENT_EXPECTED_NEW_VERSION' if informational else 'BLOCKED_LABEL_OR_COHORT_REPRODUCTION','N_new':len(a),'N_reference':len(b),'new_only':len(a.keys()-b.keys()),'legacy_only':len(b.keys()-a.keys()),'duplicates_new':da,'duplicates_reference':db,'shared_exact_numeric_diff':exact,'shared_beyond_tolerance':bad,'stable_ID_diff':identity,'atol':atol,'rtol':rtol,'max_abs_diff':max(errs,default=0),'p50_abs_diff':quantile(errs,.5),'p95_abs_diff':quantile(errs,.95),'generated_file_sha256':digest(generated),'reference_file_sha256':digest(reference),'generated_logical_sha256':logical(a),'reference_logical_sha256':logical(b),'reference_used_for_generation':False,'policy':'informational-new-version' if informational else 'strict-historical'}
 table(Path(out)/'legacy_diff.csv',diff,['sequence_sha256','new_sample_uid','legacy_sample_uid','new_label','legacy_label','reason']);dump(Path(out)/'REBUILD_VS_REFERENCE.json',result);return result
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--generated',required=True);p.add_argument('--reference',required=True);p.add_argument('--out',required=True);p.add_argument('--task-id',required=True);p.add_argument('--policy',choices=['strict-historical','informational-new-version'],default='strict-historical');p.add_argument('--dataset-version',default='');a=p.parse_args()
 if a.policy=='informational-new-version' and a.dataset_version!='DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1':raise SystemExit('BLOCKED_VERSION')
 r=compare(a.generated,a.reference,a.out,a.task_id,informational=a.policy=='informational-new-version');print(json.dumps(r));raise SystemExit(0 if r['status'] in ['LABEL_AND_COHORT_REPRODUCED','DIFFERENT_EXPECTED_NEW_VERSION'] else 3)
