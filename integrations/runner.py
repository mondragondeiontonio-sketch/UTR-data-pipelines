"""Researcher source-layer integrations; no historical cohort whitelist in QC."""
import argparse,csv,gzip,hashlib,json,math,sys,statistics,collections
from pathlib import Path
sys.dont_write_bytecode=True
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R))
from runtime.core import H,canon,independent_folds,table,dump,digest

def source(a):
 p=R/a['path'];assert digest(p)==a['sha256'] and p.stat().st_size==a['bytes'];return p

def read(p,sep=','):
 with (gzip.open(p,'rt',newline='') if p.suffix=='.gz' else p.open(newline='')) as f:return list(csv.DictReader(f,delimiter=sep))

def emit(root,profile,t,observations,meta):
 groups=collections.defaultdict(list);bad=collections.Counter()
 for s,y in observations:
  s=canon(s)
  if not s or not set(s)<=set('ACGT'):bad['INVALID_SEQUENCE']+=1;continue
  if not math.isfinite(y):bad['NONFINITE_LABEL']+=1;continue
  groups[s].append(y)
 rows=[]
 for s,vs in groups.items():
  h=H(s);rows.append(dict(task_id=t['task_id'],task_uid=t['task_uid'],sample_uid=H(t['task_uid']+'|'+h),sequence=s,sequence_sha256=h,label=format(statistics.fmean(vs),'.17g'),label_unit=t['unit'],n_observations=len(vs),dataset_version=profile['version']))
 rows.sort(key=lambda r:r['sample_uid']);d=root/'processed'/t['task_id'];assert rows;table(d/'seq_label.csv',rows,list(rows[0]));q=dict(task_id=t['task_id'],N=len(rows),N_unique=len(rows),invalid=dict(bad),duplicate_observations_consolidated=sum(len(v)-1 for v in groups.values()),input_observations=sum(len(v) for v in groups.values())+sum(bad.values()),label_zscore=False,label_rank=False,label_unit=t['unit'],source_layer=profile['acquisition'],seq_label_sha256=digest(d/'seq_label.csv'),**meta);dump(d/'QC_REPORT.json',q);return rows

def qc_native(root,profile):
 for t in profile['tasks']:
  raw=read(source(t['source']),t.get('delimiter',','));obs=[]
  for r in raw:
   y=float(r[t['label_col']]) if t.get('label_col') else None
   if t.get('assert_ln_column'):assert abs(math.log(float(r[t['assert_ln_column']]))-y)<1e-9
   if t.get('assert_log2_column'):assert abs(math.log2(float(r[t['assert_log2_column']]))-y)<2e-9
   if t.get('assert_beta_column'):
    beta=float(r[t['assert_beta_column']]);assert beta>0 and abs(math.log(math.log(2)/beta)-y)<1e-9
   if profile['processing'] in ['virus4508','virus_mutation_matrix']:
    if profile['processing']=='virus4508':assert len(raw)==4508 and float(r['baseMean'])>10
    else:assert len(raw)==4655
    # Full-library CPM denominators are experimental constants, not recomputed on the QC subset.
    depth=profile['full_library_depths'];m0=sum(float(r['0h_'+str(j)])/depth['0h_'+str(j)]*1e6 for j in range(1,5))/4;m36=sum(float(r['36h_'+str(j)])/depth['36h_'+str(j)]*1e6 for j in range(1,5))/4
    val=math.log2((m36+1)/(m0+1))
    if y is not None:assert abs(val-y)<2e-9
    y=val
   obs.append((r[t['seq_col']],y))
  emit(root,profile,t,obs,dict(raw_rows=len(raw),formula=t.get('formula','Native supplied annotation verified; same-sequence observation AM'),source_asset_sha256=t['source']['sha256']))

def qc_sample(root,profile):
 import pandas as pd
 def get(fn,trim=False,threshold=None):
  a=profile['inputs'][fn];d=pd.read_csv(source(a),low_memory=False);sc=d['utr'].astype(str);d['sequence']=sc.str[:50] if trim else sc
  wc='total_reads' if 'total_reads' in d else 'total';d['depth']=pd.to_numeric(d[wc],errors='coerce');d['value']=pd.to_numeric(d.rl,errors='coerce');valid=d.sequence.str.fullmatch('[ACGT]+') & d.depth.gt(0)&d.depth.notna()&d.value.notna()
  if threshold is not None:valid &=d.depth.ge(threshold)
  return d.loc[valid].copy()
 cache={}
 for t in profile['tasks']:
  tid=t['task_id'];rep_frames=[]
  if tid.startswith('F139'):
   for j in [1,2]:rep_frames.append(get(f'egfp_unmod_{j}.csv',True,100))
  elif tid.startswith('F140'):
   for j in [1,2]:rep_frames.append(get(f'mcherry_{j}.csv',True,100))
  elif tid.startswith('F136'):rep_frames=[get('designed_library.csv')]
  else:
   if 'varying' not in cache:cache['varying']=get('varying_length_25to100.csv')
   d=cache['varying'];rep_frames=[d.loc[d['set']==tid.split('__')[1]]]
  obs=[]
  for d in rep_frames:
   # Equal within-file canonical observation means; then equal between available files.
   per=d.groupby('sequence',sort=False).value.mean();obs.extend(per.items())
  emit(root,profile,t,obs,dict(formula='QC then within-file sequence AM, then available-replicate equal AM; source rl, not fraction reconstruction',weighting='NO_READ_WEIGHTING',chemistry='UNMODIFIED_OR_SINGLE_VERSION_LIBRARY',raw_source_2018_claim=False))

def split(root,profile):
 allrows={t['task_id']:read(root/'processed'/t['task_id']/'seq_label.csv') for t in profile['tasks']};union={r['sequence_sha256'] for rr in allrows.values() for r in rr};fresh=independent_folds(union,42)
 for t in profile['tasks']:
  d=root/'processed'/t['task_id'];rr=allrows[t['task_id']];hashes={r['sequence_sha256'] for r in rr};old=None
  if t.get('old_split_path'):
   p=R/t['old_split_path'];assert digest(p)==t['old_split_sha256'];old=read(p)
  equal=old is not None and len(old)==len(rr) and {r['sequence_sha256'] for r in old}==hashes
  if profile.get('require_old_cohort') and not equal:raise ValueError(t['task_id']+' independent cohort differs; no old whitelist filtering permitted')
  byhash={r['sequence_sha256']:r for r in rr};mm=[]
  if equal:
   for o in old:mm.append(dict(task_uid=t['task_uid'],sample_uid=byhash[o['sequence_sha256']]['sample_uid'],sequence_sha256=o['sequence_sha256'],outer_fold=o['outer_fold'],partition_role=o['partition_role']))
  else:
   for r in rr:mm.append(dict(task_uid=t['task_uid'],sample_uid=r['sample_uid'],sequence_sha256=r['sequence_sha256'],outer_fold=fresh[r['sequence_sha256']],partition_role='IID_CV_ELIGIBLE'))
  table(d/'iid_10fold_manifest.csv',mm,list(mm[0]));folds=[sum(str(m['outer_fold'])==str(i) for m in mm) for i in range(10)];protected=sum(m['outer_fold']=='' for m in mm)
  assert all(folds) and len({m['sequence_sha256'] for m in mm})==len(mm)
  dump(d/'SPLIT_PROVENANCE.json',dict(N=len(rr),fold_counts=folds,N_protected=protected,method='REUSE_EXACT_IMMUTABLE_IID' if equal else 'NEW_VERSION_SHARED_EXACT_SEQUENCE_MT19937_42_RANDOM10',historical_cohort_equal=equal,old_manifest_not_replaced=True,labels_used_in_assignment=False,exact_crossfold_duplicates=0,manifest_sha256=digest(d/'iid_10fold_manifest.csv'),label_sha256=digest(d/'seq_label.csv')))

def verify(root,profile):
 for t in profile['tasks']:
  d=root/'processed'/t['task_id'];sp=json.loads((d/'SPLIT_PROVENANCE.json').read_text());assert sp['manifest_sha256']==digest(d/'iid_10fold_manifest.csv') and sp['label_sha256']==digest(d/'seq_label.csv');rows=read(d/'seq_label.csv');mm=read(d/'iid_10fold_manifest.csv');assert {r['sequence_sha256'] for r in rows}=={r['sequence_sha256'] for r in mm};assert len(rows)==len({r['sequence'] for r in rows})
  for r in rows:assert math.isfinite(float(r['label'])) and H(r['sequence'])==r['sequence_sha256']
  dump(d/'VALIDATION.json',dict(task_id=t['task_id'],version=profile['version'],N=len(rows),N_unique=len(rows),fold_counts=sp['fold_counts'],N_protected=sp['N_protected'],status='DECLARED_SOURCE_LAYER_QC_SPLIT_VERIFIED',acquisition=profile['acquisition'],public_network_reproduction=profile['acquisition']=='FRESH_PUBLIC_NETWORK',exact_crossfold_duplicates=0,scientific_promotion=False,training=False))

def main():
 p=argparse.ArgumentParser();p.add_argument('--profile',required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--stage',choices=['acquire','qc','split','verify','all'],default='all');a=p.parse_args();profiles=json.loads((Path(__file__).with_name('profiles.json')).read_text());profile=profiles[a.profile];root=a.data_root.resolve()
 if root.is_relative_to(R) or a.data_root.is_symlink():raise ValueError('independent output directory required')
 root.mkdir(parents=True,exist_ok=True);marker=root/'INTEGRATION_WORKSPACE.json'
 if not marker.exists():
  assert not any(root.iterdir());dump(marker,dict(profile=a.profile))
 assert json.loads(marker.read_text())['profile']==a.profile
 for stage in (['acquire','qc','split','verify'] if a.stage=='all' else [a.stage]):
  try:
   if stage=='acquire':
    assets=list(profile.get('inputs',{}).values())+[t['source'] for t in profile['tasks'] if t.get('source')]
    for asset in assets:source(asset)
    dump(root/'SOURCE_ACQUISITION.json',dict(method=profile['acquisition'],source_assets=assets,network_download=False))
   elif stage=='qc':qc_sample(root,profile) if profile['processing']=='sample' else qc_native(root,profile)
   elif stage=='split':split(root,profile)
   else:verify(root,profile)
   dump(root/(stage+'_RECEIPT.json'),dict(status='PASS',profile=a.profile,stage=stage,version=profile['version']));print(a.profile,stage,'PASS',flush=True)
  except Exception as e:dump(root/(stage+'_BLOCKED.json'),dict(reason=str(e)));raise
if __name__=='__main__':main()
