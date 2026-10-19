"""Original implementation of the approved combined-depth/equal-replicate MRL rule."""
from runtime.core import *
import collections,re

def qc(root,cfg):
 result=[];exp=cfg['experiment']
 for t in cfg['tasks']:
  depth=collections.defaultdict(float);any_rep_pass=set();per=collections.defaultdict(lambda:collections.defaultdict(list));N=0;invalid=0
  for a in cfg['assets']:
   if t['token'] not in a['source_id']:continue
   p=asset_path(root,exp,a);verify_asset(p,a);rep=re.search(r'_r(\d+)\.csv',a['filename']).group(1)
   with gzip.open(p,'rt',newline='') as f:
    rd=csv.DictReader(f);sc='UTR' if 'UTR' in rd.fieldnames else 'utr'
    for i,r in enumerate(rd,1):
     N+=1;s=canon(r[sc])[:50]
     try:y=float(r['rl']);w=float(r['total'])
     except (ValueError,TypeError):invalid+=1;continue
     if not s or not set(s)<=set('ACGT') or not math.isfinite(y) or not math.isfinite(w) or w<=0:invalid+=1;continue
     depth[s]+=w;per[s][rep].append(y)
     if w>=100:any_rep_pass.add(s)
  rows=[]
  for s,byrep in per.items():
   if t['token']=='N25' and s not in any_rep_pass:continue
   if t['token']=='N50' and depth[s]<100:continue
   y=sum(sum(v)/len(v) for v in byrep.values())/len(byrep);h=H(s);rows.append(dict(task_id=t['task_id'],task_uid=t['task_uid'],sample_uid=H(t['task_uid']+'|'+h),sequence=s,sequence_sha256=h,label=format(y,'.17g'),label_unit='MRL',rep_support=len(byrep),combined_total=depth[s],dataset_version=cfg['dataset_version']))
  rows.sort(key=lambda r:r['sample_uid']);validate_seq_rows(rows);d=root/'processed'/exp/t['task_id'];table(d/'seq_label.csv',rows,list(rows[0]));q=dict(N_source_rows=N,N=len(rows),invalid_observation_rows=invalid,label_sha256=digest(d/'seq_label.csv'),QC_rule=cfg['QC_rule'],rank=False,zscore=False,historical_cohort_selection=False);dump(d/'qc_summary.json',q);result.append(q)
 return result
