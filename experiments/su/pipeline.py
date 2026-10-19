"""Original standalone SHSY5Y author-fit QC. No legacy cohort/reference inputs."""
import argparse,csv,gzip,json,math,sys,os
from pathlib import Path
sys.dont_write_bytecode=True
CODE=Path(__file__).resolve().parents[2];sys.path.insert(0,str(CODE))
from runtime.core import H,canon,digest,dump,table,js,Blocked,fail,verify_asset,asset_path,download_asset,MT19937,validate_seq_rows,validate_folds
F=['task_id','task_uid','sample_uid','sequence','sequence_sha256','label','label_unit','author_half_life_minutes','source_author_row','source_count_row','source_seqName','source_mean_020_count','dataset_version','source_asset_sha256','count_asset_sha256']
def validate_protocol(c):
 if c['condition']!='SHSY5Y_U3' or c['dataset_version']!='SU_SHSY5Y_AUTHOR_HL_COUNTQC_V1':fail('BLOCKED_CONDITION_OR_VERSION','only approved SH task')
 if c['min_mean_count']!=100 or c['count_gate_columns']!=['HS-3U-020-1','HS-3U-020-2','HS-3U-020-3']:fail('BLOCKED_PROTOCOL','count gate mutation')
 if c['task_uid']!='utr_8aa3daf4790ed43e' or c['task_id']!='F029____half_life_min' or c['split']['seed']!=42 or c['split']['backend']!='SORT_SHA256_LEGACY_MT19937_MODULO10' or c['split']['folds']!=10:fail('BLOCKED_PROTOCOL','task/split mutation')
 if c['label_unit']!='ln(half-life / 1 minute)' or c['training_authorization'] or c['active_benchmark'] or c['public_release_authorization']:fail('BLOCKED_ROLE_OR_UNIT','admission mutation')
def output(root,c):return root/'processed/su'/c['task_id']
def derive(root,c,assets):
 for a in assets:verify_asset(asset_path(root,'su',a),a)
 count_asset=next(a for a in assets if a['filename'].endswith('.gz'));author_asset=next(a for a in assets if not a['filename'].endswith('.gz'));counts={};countledger=[]
 with gzip.open(asset_path(root,'su',count_asset),'rt',newline='') as f:
  reader=csv.DictReader(f)
  if not all(k in (reader.fieldnames or []) for k in ['',*c['count_gate_columns']]):fail('BLOCKED_SOURCE_SCHEMA','SH count columns missing')
  for i,r in enumerate(reader,1):
   name=r[''].strip()
   if not name or name in counts:fail('BLOCKED_CONSTRUCT_IDENTITY','empty/duplicate count seqName')
   try:v=[float(r[k]) for k in c['count_gate_columns']]
   except ValueError:fail('BLOCKED_COUNT','nonnumeric count')
   if not all(math.isfinite(x) and x>=0 for x in v):fail('BLOCKED_COUNT','nonfinite/negative count')
   mean=sum(v)/3;counts[name]=(i,mean);countledger.append({'source_count_row':i,'seqName':name,'mean_020_count':format(mean,'.17g'),'library_gate_pass':mean>=100})
 rows=[];reject=[];seen=set();source_n=0
 with asset_path(root,'su',author_asset).open(newline='') as f:
  reader=csv.DictReader(f)
  if not {'seqName','sequence','halfLife','logHalfLife'}<=set(reader.fieldnames or []):fail('BLOCKED_SOURCE_SCHEMA','author fields missing')
  for i,r in enumerate(reader,1):
   source_n+=1;name=r['seqName'].strip();s=canon(r['sequence']);reason=[]
   if name not in counts:reason.append('MISSING_COUNT_CONSTRUCT')
   elif counts[name][1]<100:reason.append('LIBRARY_020_MEAN_BELOW_100')
   if not s or not set(s)<=set('ACGT'):reason.append('INVALID_CANONICAL_SEQUENCE')
   try:hl=float(r['halfLife']);ln=float(r['logHalfLife'])
   except ValueError:hl=ln=float('nan')
   if not math.isfinite(hl) or hl<=0:reason.append('NONPOSITIVE_OR_NONFINITE_AUTHOR_HALF_LIFE')
   elif not math.isfinite(ln) or abs(math.log(hl)-ln)>c['source_log_check_atol']:fail('BLOCKED_LABEL_FORMULA','author logHalfLife not ln(minutes)')
   if reason:reject.append({'source_author_row':i,'source_seqName':name,'reason':';'.join(reason)});continue
   h=H(s)
   if h in seen:fail('BLOCKED_DUPLICATE_SEQUENCE','approved source has unique canonical sequences; new duplicate requires review')
   seen.add(h);y=math.log(hl);rows.append(dict(zip(F,[c['task_id'],c['task_uid'],H(c['task_uid']+'|'+h),s,h,format(y,'.17g'),c['label_unit'],format(hl,'.17g'),i,counts[name][0],name,format(counts[name][1],'.17g'),c['dataset_version'],author_asset['sha256'],count_asset['sha256']])))
 rows.sort(key=lambda r:r['sample_uid']);return rows,reject,countledger,source_n

def qc(root,c,assets):
 rows,reject,ledger,n=derive(root,c,assets);o=output(root,c);table(o/'seq_label.csv',rows,F);table(o/'LABEL_LINEAGE.csv',rows,F);table(o/'QC_REJECTION_LEDGER.csv',reject,['source_author_row','source_seqName','reason']);table(o/'COUNT_GATE_LEDGER.csv',ledger,['source_count_row','seqName','mean_020_count','library_gate_pass']);summary={'status':'QC_REBUILT','N_author_rows':n,'N':len(rows),'N_unique':len(rows),'N_rejected':len(reject),'public_count_rows':len(ledger),'public_library_gate_pass':sum(x['library_gate_pass'] for x in ledger),'formula':'ln(author halfLife / 1 minute)','count_gate':'mean SH 20min replicate counts >=100','dataset_version':c['dataset_version'],'source_log_check_atol':c['source_log_check_atol'],'seq_label_sha256':digest(o/'seq_label.csv'),'label_unit':c['label_unit']};dump(o/'qc_summary.json',summary);return summary

def split(root,c):
 o=output(root,c);q=js(o/'qc_summary.json');p=o/'seq_label.csv'
 if q['status']!='QC_REBUILT' or digest(p)!=q['seq_label_sha256']:fail('BLOCKED_QC_HASH','independent QC output required')
 rows=list(csv.DictReader(p.open()));ids=sorted(r['sequence_sha256'] for r in rows);MT19937(42).shuffle(ids);alloc={h:i%10 for i,h in enumerate(ids)};mm=[{'task_uid':c['task_uid'],'sample_uid':r['sample_uid'],'sequence_sha256':r['sequence_sha256'],'fold':alloc[r['sequence_sha256']],'split_protocol_id':'SU_F029_SORT_SHA256_MT19937_42_MOD10_V1'} for r in rows];sizes=validate_folds(rows,mm);table(o/'split/iid_10fold_manifest.csv',mm,list(mm[0]));p=o/'split/iid_10fold_manifest.csv';result={'status':'VALID_IID_NEW_SPLIT_ONLY_PENDING_EXTERNAL_COMPARATOR','backend':c['split'],'fold_sizes':sizes,'manifest_sha256':digest(p),'logical_sha256':H(''.join(h+'|'+H(c['task_uid']+'|'+h)+'|'+str(alloc[h])+'\n' for h in sorted(alloc))),'historical_reference_read_by_generator':False};dump(o/'split/split_protocol.json',result);return result

def verify(root,c,assets):
 expected,reject,ledger,n=derive(root,c,assets);o=output(root,c);actual=list(csv.DictReader((o/'seq_label.csv').open()));expected=[{k:str(v) for k,v in r.items()} for r in expected]
 if actual!=expected or digest(o/'LABEL_LINEAGE.csv')!=digest(o/'seq_label.csv'):fail('BLOCKED_LABEL_OR_LINEAGE','independent source derivation mismatch')
 rr=list(csv.DictReader((o/'QC_REJECTION_LEDGER.csv').open()));exp=[{k:str(v) for k,v in r.items()} for r in reject]
 if rr!=exp:fail('BLOCKED_REJECTION_LEDGER','reject mismatch')
 cl=list(csv.DictReader((o/'COUNT_GATE_LEDGER.csv').open()));expected_cl=[{k:str(v) for k,v in r.items()} for r in ledger]
 if cl!=expected_cl:fail('BLOCKED_COUNT_LINEAGE','count-gate ledger mismatch')
 q=js(o/'qc_summary.json')
 if q['N']!=len(actual) or q['N_author_rows']!=n or q['N_rejected']!=len(reject) or q['seq_label_sha256']!=digest(o/'seq_label.csv'):fail('BLOCKED_QC_SUMMARY','QC receipt mismatch')
 mm=list(csv.DictReader((o/'split/iid_10fold_manifest.csv').open()));sizes=validate_folds(actual,mm);ids=sorted(r['sequence_sha256'] for r in expected);MT19937(42).shuffle(ids);alloc={h:i%10 for i,h in enumerate(ids)}
 if any(int(m['fold'])!=alloc[m['sequence_sha256']] for m in mm):fail('BLOCKED_SPLIT_PROTOCOL','seed/order/backend mismatch')
 sp=js(o/'split/split_protocol.json')
 if sp['backend']!=c['split'] or sp['manifest_sha256']!=digest(o/'split/iid_10fold_manifest.csv'):fail('BLOCKED_SPLIT_PROTOCOL','split receipt mismatch')
 result={'status':'INDEPENDENT_VALIDATION_PASS','N':len(actual),'fold_sizes':sizes,'duplicate_leakage':0,'label_formula':'ln(author halfLife / 1 minute)','scientific_admission':'UNCHANGED_EXTERNAL_METADATA','public_release_authorization':False,'training_authorization':False,'active_benchmark':False,'historical_reconciliation':'EXTERNAL_ONLY'};dump(o/'verification_report.json',result);return result

def audit_reads(root):
 allowed=[CODE,root,Path(sys.prefix).resolve(),Path(sys.base_prefix).resolve(),Path('/etc/ssl')]
 def hook(event,args):
  if event!='open' or isinstance(args[0],int):return
  try:p=Path(os.fsdecode(args[0])).resolve()
  except (ValueError,TypeError):return
  if not any(p.is_relative_to(x) for x in allowed):fail('BLOCKED_RESTRICTED_PATH','outside code/runtime/dedicated data-root')
 sys.addaudithook(hook)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--stage',choices=['download','qc','split','verify','all'],default='all');p.add_argument('--task',choices=['F028','F029','all'],default='all');p.add_argument('--data-root',type=Path);p.add_argument('--offline',action='store_true');p.add_argument('--dataset-version',default='SU_SHSY5Y_AUTHOR_HL_COUNTQC_V1');a=p.parse_args()
 try:
  if a.task!='F029':fail('BLOCKED_AUTHOR_SEQUENCE_AND_COHORT_RULE_CLOSURE','F028 is unresolved; use --task F029 for the independently reconstructed SH endpoint')
  if a.data_root is None:fail('BLOCKED_DATA_ROOT','supply a fresh dedicated data-root')
  original=a.data_root.absolute()
  if any(q.is_symlink() for q in [original,*original.parents]):fail('BLOCKED_RESTRICTED_PATH','symlink data-root')
  root=original.resolve()
  if root.is_relative_to(CODE) or root==Path('/') or root.is_relative_to(Path('/mnt/g')) or root.is_relative_to(Path('/mnt/d')):fail('BLOCKED_RESTRICTED_PATH','benchmark/private/code roots forbidden')
  root.mkdir(parents=True,exist_ok=True);c=js(Path(__file__).with_name('protocol.json'));assets=js(Path(__file__).with_name('sources.yaml'))['assets'];validate_protocol(c)
  if a.dataset_version!=c['dataset_version']:fail('BLOCKED_CONDITION_OR_VERSION','wrong CLI version')
  audit_reads(root)
  stages=['download','qc','split','verify'] if a.stage=='all' else [a.stage]
  for stage in stages:
   if stage=='download':result={'status':'PUBLIC_SOURCE_VERIFIED','assets':[download_asset(root,'su',x,offline=a.offline) for x in assets]}
   elif stage=='qc':result=qc(root,c,assets)
   elif stage=='split':result=split(root,c)
   else:result=verify(root,c,assets)
   dump(root/'receipts/su'/(stage+'.json'),result);print(json.dumps({'experiment':'su','task':'F029','stage':stage,'status':result['status']}),flush=True)
 except (Blocked,FileNotFoundError) as e:
  print(json.dumps({'experiment':'su','status':e.code if isinstance(e,Blocked) else 'BLOCKED_REQUIRED_ASSET','detail':e.detail if isinstance(e,Blocked) else str(e)}),flush=True);raise SystemExit(3)
