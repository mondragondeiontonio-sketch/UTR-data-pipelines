"""Independent extension stages. No legacy cohort or manifest access in generation."""
import argparse,collections,csv,gzip,hashlib,importlib.util,json,math,os,shutil,sys
from pathlib import Path
sys.dont_write_bytecode=True
REPO=Path(__file__).resolve().parents[1];sys.path.insert(0,str(REPO))
from runtime.core import H,canon,digest,dump,js,table,csvrows,validate_seq_rows,validate_folds,independent_folds,download_asset,verify_asset,asset_path,Blocked
ALLOWED=('rabani_plus','castillo_defined','geisberg_annotated','yeast_leaders_annotated','penta_public','tria_public','castillo_random_public')
def load(name):
 spec=importlib.util.spec_from_file_location(name,REPO/'extensions'/(name+'.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def native_qc(root,cfg):
 exp=cfg['experiment'];summaries=[]
 for t in cfg['tasks']:
  a=next(a for a in cfg['assets'] if t.get('source_contains','') in a['source_id']);p=asset_path(root,exp,a);verify_asset(p,a)
  groups={};N=0;reasons=collections.Counter();source_rows={}
  seqcol=t.get('sequence_column',cfg.get('sequence_column'));labelcol=cfg.get('label_column','rl')
  with gzip.open(p,'rt',newline='') as f:
   rd=csv.DictReader(f)
   if not {seqcol,labelcol}<=set(rd.fieldnames or []):raise ValueError('source schema changed')
   for i,r in enumerate(rd,1):
    N+=1
    if exp=='castillo_defined' and t['min_total'] is not None and float(r['total'])<t['min_total']:reasons['BELOW_APPROVED_TOTAL']+=1;continue
    s=canon(r[seqcol])
    try:y=float(r[labelcol])
    except (ValueError,TypeError):y=float('nan')
    if not s or not set(s)<=set('ACGT'):reasons['INVALID_SEQUENCE']+=1;continue
    if not math.isfinite(y):reasons['NONFINITE_LABEL']+=1;continue
    if s not in groups:groups[s]=[y,1];source_rows[s]=[i]
    else:groups[s][0]+=y;groups[s][1]+=1;source_rows[s].append(i)
    if N%2000000==0:print(json.dumps({'experiment':exp,'task':t['task_id'],'read_rows':N}),flush=True)
  rows=[]
  for s,(total,n) in groups.items():
   h=H(s);rows.append(dict(task_id=t['task_id'],task_uid=t['task_uid'],sample_uid=H(t['task_uid']+'|'+h),sequence=s,sequence_sha256=h,label=format(total/n,'.17g'),label_unit=cfg['label_unit'],source_id=a['source_id'],source_rows=';'.join(map(str,source_rows[s])),n_observations=n,dataset_version=cfg['dataset_version']))
  rows.sort(key=lambda r:r['sample_uid']);validate_seq_rows(rows);dest=root/'processed'/exp/t['task_id'];table(dest/'seq_label.csv',rows,list(rows[0]));summary=dict(task_id=t['task_id'],N_input=N,N_unique_sequences=len(rows),duplicate_observations_consolidated=sum(n-1 for _,n in groups.values()),rejections=dict(reasons),label_unit=cfg['label_unit'],zscore=False,rank=False,source_sha256=a['sha256'],label_sha256=digest(dest/'seq_label.csv'),QC_scope='SOURCE_ANNOTATED_TABLE_AND_APPROVED_COHORT; NO_FASTQ_REPROCESSING',historical_cohort_input_used=False)
  dump(dest/'qc_summary.json',summary);summaries.append(summary)
 return summaries

def run_stage(stage,root,cfg,offline):
 exp=cfg['experiment'];receipt=root/'receipts'/exp;dest=root/'processed'/exp
 if stage=='download':
  rows=[]
  for a in cfg['assets']:
   if a['access']=='PUBLIC_DIRECT':rows.append(download_asset(root,exp,a,offline=offline))
   else:
    p=asset_path(root,exp,a);p.parent.mkdir(parents=True,exist_ok=True);src=REPO/a['bundle_path'];verify_asset(src,a)
    if p.exists():verify_asset(p,a)
    else:shutil.copyfile(src,p)
    rows.append(dict(source_id=a['source_id'],method='BUNDLED_RESEARCHER_STARTPOINT; NOT_PUBLIC_NETWORK_DOWNLOAD',sha256=digest(p),bytes=p.stat().st_size))
  result=dict(assets=rows,public_network_download=all(r['method']=='NETWORK_DOWNLOADED' for r in rows))
 elif stage=='qc':
  if not (receipt/'download.json').exists():raise ValueError('download/acquisition receipt required')
  for a in cfg['assets']:verify_asset(asset_path(root,exp,a),a)
  result=load('castillo_random_qc').qc(root,cfg) if exp=='castillo_random_public' else load('arc').qc(root,cfg) if exp in ['penta_public','tria_public'] else load('rabani_plus_qc').main(root,cfg,{'assets':cfg['assets']}) if exp=='rabani_plus' else native_qc(root,cfg)
 elif stage in ['split','verify'] and exp in ['penta_public','tria_public','castillo_defined','castillo_random_public']:
  result=load('arc').split_or_verify(stage,root,cfg,js(receipt/'download.json')['result']['public_network_download'])
 elif stage=='split':
  result=[]
  for t in cfg['tasks']:
   d=dest/t['task_id'];p=d/'seq_label.csv';q=js(d/'qc_summary.json');expected=q.get('label_sha256',q.get('label_hash'));assert digest(p)==expected,'QC hash changed'
   rows=list(csvrows(p));validate_seq_rows(rows);alloc=independent_folds([r['sequence_sha256'] for r in rows],42)
   mm=[dict(task_id=t['task_id'],task_uid=t['task_uid'],sample_uid=r['sample_uid'],sequence_sha256=r['sequence_sha256'],fold=alloc[r['sequence_sha256']],split_protocol_id='NEW_VERSION_SORT_SHA256_MT19937_42_MOD10') for r in rows]
   counts=validate_folds(rows,mm);m=d/'split/iid_10fold_manifest.csv';table(m,mm,list(mm[0]));sp=dict(N=len(rows),fold_counts=counts,exact_crossfold_duplicates=0,label_or_performance_used=False,manifest_sha256=digest(m),qc_table_sha256=digest(p),historical_manifest_read=False,official_manifest_replacement=False)
   dump(d/'split/SPLIT_PROVENANCE.json',sp);result.append(sp)
 else:
  result=[]
  for a in cfg['assets']:verify_asset(asset_path(root,exp,a),a)
  for t in cfg['tasks']:
   d=dest/t['task_id'];rows=list(csvrows(d/'seq_label.csv'));mm=list(csvrows(d/'split/iid_10fold_manifest.csv'));sp=js(d/'split/SPLIT_PROVENANCE.json');assert sp['qc_table_sha256']==digest(d/'seq_label.csv') and sp['manifest_sha256']==digest(d/'split/iid_10fold_manifest.csv');validate_seq_rows(rows);counts=validate_folds(rows,mm)
   expected=independent_folds([r['sequence_sha256'] for r in rows],42);assert all(int(r['fold'])==expected[r['sequence_sha256']] for r in mm)
   network=js(receipt/'download.json')['result']['public_network_download'];r=dict(task_id=t['task_id'],N=len(rows),N_unique=len({r['sequence_sha256'] for r in rows}),fold_counts=counts,exact_crossfold_duplicates=0,source_acquisition='FRESH_PUBLIC_NETWORK' if network else 'VERIFIED_CACHE_OR_BUNDLED_SOURCE',pipeline_self_check='PASS',public_end_to_end_status='PUBLIC_SOURCE_TO_QC_TO_NEW_SPLIT_VERIFIED' if network else 'LOCAL_REPLAY_PASS_NOT_PUBLIC_DOWNLOAD_VERIFIED',historical_reference_equivalence='SEPARATE_COMPARISON_REQUIRED',active_benchmark=False,training=False)
   dump(d/'VALIDATION.json',r);result.append(r)
 return result

def main():
 p=argparse.ArgumentParser();p.add_argument('--experiment',choices=ALLOWED,required=True);p.add_argument('--stage',choices=['download','qc','split','verify','all'],default='all');p.add_argument('--data-root',type=Path,required=True);p.add_argument('--offline',action='store_true');p.add_argument('--task');a=p.parse_args();root=a.data_root.resolve();cfg=js(REPO/'extensions'/(a.experiment+'.json'))
 if a.task:
  selected=[t for t in cfg['tasks'] if t['task_id']==a.task]
  if not selected:raise ValueError('task is not in the experiment protocol')
  cfg={**cfg,'tasks':selected}
 if a.data_root.is_symlink() or root==REPO or root.is_relative_to(REPO):raise ValueError('data-root must be independent of release code')
 root.mkdir(parents=True,exist_ok=True);marker=root/'.extension_workspace.json'
 if not marker.exists():
  if any(root.iterdir()):raise ValueError('fresh empty workspace required')
  dump(marker,{'kind':'INDEPENDENT_EXTENSION_WORKSPACE','experiment':a.experiment})
 assert js(marker)['experiment']==a.experiment
 # Generation cannot inspect original D/G source paths, historical identities, or audit targets.
 def audit(event,args):
  if event=='open' and isinstance(args[0],(str,bytes)):
   x=Path(os.fsdecode(args[0])).resolve()
   if any(x.is_relative_to(z) for z in [REPO,root,Path(sys.prefix),Path('/usr'),Path('/etc'),Path('/dev')]):return
   raise PermissionError('outside independent code/workspace: '+str(x))
  if a.offline and event in ['socket.connect','socket.getaddrinfo']:raise PermissionError('offline network forbidden')
 sys.addaudithook(audit)
 for stage in (['download','qc','split','verify'] if a.stage=='all' else [a.stage]):
  try:
   r=run_stage(stage,root,cfg,a.offline);dump(root/'receipts'/a.experiment/(stage+'.json'),dict(stage=stage,selected_task_ids=[t['task_id'] for t in cfg['tasks']],config_sha256=digest(REPO/'extensions'/(a.experiment+'.json')),result=r));print(json.dumps({'stage':stage,'experiment':a.experiment,'status':'COMPLETE'}),flush=True)
  except Exception as e:
   dump(root/'receipts'/a.experiment/(stage+'_BLOCKED.json'),dict(status='BLOCKED',error=type(e).__name__,reason=str(e)));raise
if __name__=='__main__':main()
