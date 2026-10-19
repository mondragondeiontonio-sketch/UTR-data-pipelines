"""Original source-to-QC code for released ARC matrices, without model training.
Fixed Student t two-sided95% criticals (df1..4) for 3..6 positive timepoints.
"""
import csv,gzip,math,collections
import numpy as np
from runtime.core import *
T=np.array([0.,2.,4.,6.,12.,24.]);TCRIT={1:12.706204736432095,2:4.302652729696142,3:3.182446305284263,4:2.7764451051977987}
def numeric(v):
 try:return float(v)
 except (ValueError,TypeError):return float('nan')
def write_task(root,cfg,t,sequences,values,indices):
 rows=[]
 for s,y,i in zip(sequences,values,indices):
  h=H(s);rows.append(dict(task_id=t['task_id'],task_uid=t['task_uid'],sample_uid=H(t['task_uid']+'|'+h),sequence=s,sequence_sha256=h,label=format(float(y),'.17g'),label_unit=cfg['label_unit'],source_row=int(i)+1,dataset_version=cfg['dataset_version']))
 rows.sort(key=lambda r:r['sample_uid']);validate_seq_rows(rows);assert len({r['sequence'] for r in rows})==len(rows)
 d=root/'processed'/cfg['experiment']/t['task_id'];table(d/'seq_label.csv',rows,list(rows[0]));q=dict(N=len(rows),label_sha256=digest(d/'seq_label.csv'),source_QC=cfg['source_QC'],formula=cfg['label_formula'],zscore=False,rank=False,admission_retrained=False,historical_id_selection_used=False);dump(d/'qc_summary.json',q);return q

def qc(root,cfg):
 exp=cfg['experiment'];assets=cfg['assets'];summaries=[]
 if exp=='penta_public':
  a=assets[0];p=asset_path(root,exp,a);verify_asset(p,a)
  with p.open(newline='') as f:rd=csv.DictReader(f);source=list(rd)
  seq=[canon(r['sequence']) for r in source];freq=collections.Counter(seq);good=np.array([len(s)==50 and set(s)<=set('ACGT') and freq[s]==1 and numeric(r['DNA_T0_pooled_count'])>=600 for s,r in zip(seq,source)])
  assert len(source)==27846 and int(good.sum())==27631,'unexpected Penta source cohort'
  for t in cfg['tasks']:
   vals=np.array([numeric(r[t['cell']+'__24h']) for r in source]);keep=good&np.isfinite(vals)&(vals>0);idx=np.flatnonzero(keep);summaries.append(write_task(root,cfg,t,[seq[i] for i in idx],np.log1p(vals[keep]),idx))
  return dict(source_rows=len(source),sequence_QC_pass=int(good.sum()),tasks=summaries)
 ratea=next(a for a in assets if 'decay_rates' in a['source_id']);counta=next(a for a in assets if 'mean_counts' in a['source_id'])
 with asset_path(root,exp,ratea).open(newline='') as f:
  rd=csv.DictReader(f);cells=rd.fieldnames[1:];rate={canon(r['sequence']):np.array([numeric(r[c]) for c in cells]) for r in rd}
 assert len(rate)==26958 and len(cells)==47
 with asset_path(root,exp,counta).open(newline='') as f:
  rd=csv.DictReader(f);seq=[];ys=[]
  columns=[f'{c}__{int(t)}h' for c in cells for t in T]
  for r in rd:seq.append(canon(r['sequence']));ys.append([numeric(r[c]) for c in columns])
 assert len(seq)==30006 and len(set(seq))==30006
 y=np.asarray(ys,dtype=float).reshape(len(seq),len(cells),6);del ys
 official=np.stack([rate.get(s,np.full(len(cells),np.nan)) for s in seq]);positive=y>0;n=positive.sum(-1);tt=T[None,None,:];safe=np.where(positive,y,1.);logs=np.where(positive,np.log(safe),0.)
 with np.errstate(invalid='ignore',divide='ignore'):
  tb=(positive*tt).sum(-1)/np.maximum(n,1);yb=logs.sum(-1)/np.maximum(n,1);dx=np.where(positive,tt-tb[...,None],0.);den=(dx*dx).sum(-1);slope=(dx*logs).sum(-1)/den;intercept=yb-slope*tb;res=np.where(positive,logs-(intercept[...,None]+slope[...,None]*tt),0.);sse=(res**2).sum(-1);dof=n-2;se=np.sqrt(np.where(dof>0,sse/np.maximum(dof,1)/den,np.nan))
 tc=np.full(n.shape,np.nan)
 for df,v in TCRIT.items():tc[dof==df]=v
 ci=-slope-tc*se;struct=np.array([len(s)==240 for s in seq])[:,None]&(n>=4)&((y[...,0]>0)|(y[...,1]>0));finite=np.isfinite(official);strict=struct&finite&(official>0)&np.isfinite(ci)&(ci>0)
 facts=dict(design_positions=int(official.size),official_finite_k=int(finite.sum()),structural_PASS=int(struct.sum()),PASS_and_positive_k=int((struct&finite&(official>0)).sum()),strict_retained=int(strict.sum()))
 assert facts==dict(design_positions=1410282,official_finite_k=1218278,structural_PASS=1160067,PASS_and_positive_k=1155880,strict_retained=902287),facts
 for t in cfg['tasks']:
  j=cells.index(t['cell']);idx=np.flatnonzero(strict[:,j]);summaries.append(write_task(root,cfg,t,[seq[i] for i in idx],-np.log1p(official[idx,j]),idx))
 return dict(facts=facts,tasks=summaries)

def split_or_verify(stage,root,cfg,network):
 results=[]
 for t in cfg['tasks']:
  d=root/'processed'/cfg['experiment']/t['task_id'];p=d/'seq_label.csv';q=js(d/'qc_summary.json');assert digest(p)==q['label_sha256'];rows=list(csvrows(p));byhash={r['sequence_sha256']:r for r in rows};assert len(byhash)==len(rows)
  asset=Path(__file__).resolve().parents[1]/t['split_bundle_path'];assert digest(asset)==t['split_sha256']
  with gzip.open(asset,'rt',newline='') as f:fixed=list(csv.DictReader(f))
  assert len(fixed)==len(rows) and {r['sequence_sha256'] for r in fixed}==set(byhash),'independently reconstructed cohort differs from fixed IID; no filtering by manifest allowed'
  mm=[];counts=[0]*10;lockbox=0
  for r in fixed:
   seqhash=r['sequence_sha256'];fold=r['outer_fold'];role=r['partition_role']
   if role=='PROTECTED_HISTORICAL_LOCKBOX':assert (cfg['experiment']=='penta_public' or t.get('allow_protected_lockbox',False)) and fold=='';lockbox+=1
   else:assert int(fold) in range(10);counts[int(fold)]+=1
   mm.append(dict(task_id=t['task_id'],sample_uid=byhash[seqhash]['sample_uid'],sequence_sha256=seqhash,outer_fold=fold,partition_role=role))
  assert all(counts);out=d/'split/iid_10fold_manifest.csv'
  if stage=='split':table(out,mm,list(mm[0]));dump(d/'split/SPLIT_PROVENANCE.json',dict(mode='EXACT_FROZEN_PUBLIC_ARTIFACT_REUSE',bundle_sha256=t['split_sha256'],manifest_sha256=digest(out),qc_table_sha256=digest(p),fold_counts=counts,N_lockbox=lockbox,labels_or_performance_used_in_assignment=False,exact_crossfold_duplicates=0,official_replacement=False))
  else:
   sp=js(d/'split/SPLIT_PROVENANCE.json');assert sp['qc_table_sha256']==digest(p) and sp['manifest_sha256']==digest(out);assert list(csvrows(out))==[{k:str(v) for k,v in r.items()} for r in mm]
   r=dict(task_id=t['task_id'],N=len(rows),N_unique=len(byhash),fold_counts=counts,N_lockbox=lockbox,exact_crossfold_duplicates=0,pipeline_self_check='PASS',public_end_to_end_status='PUBLIC_SOURCE_TO_QC_TO_FROZEN_IID_VERIFIED' if network else 'OFFLINE_REPLAY_PASS',admission_status=t['admission_status'],active_benchmark=False,training=False);dump(d/'VALIDATION.json',r);results.append(r)
 return results
