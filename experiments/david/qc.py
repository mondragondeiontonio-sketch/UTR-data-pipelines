"""Independent derivation from author processed sequence tables; no inherited cohort."""
from runtime.core import *
import collections,statistics

def derive(records,task,asset,cfg):
 groups=collections.defaultdict(list);rejects=[];N=0
 for i,r in enumerate(records,1):
  N+=1;s=canon(r.get('seq',''));reason=[]
  try:y=float(r.get('ratios_T4T0',''))
  except (ValueError,TypeError):y=float('nan')
  if not s or not set(s)<=set('ACGT'):reason.append('INVALID_CANONICAL_DNA')
  if not math.isfinite(y):reason.append('MISSING_OR_NONFINITE_AUTHOR_RATIO')
  elif not 0<=y<=1:fail('BLOCKED_LABEL_DOMAIN','finite author ratio outside stated [0,1], no silent filtering')
  if reason:rejects.append({'source_id':asset['source_id'],'source_row_ids':str(i),'source_construct_ids':r.get('ids',''),'qc_decision':'REJECTED','qc_reason':';'.join(reason)});continue
  groups[s].append((i,r.get('ids',''),y))
 out=[]
 for s,g in groups.items():
  h=H(s);y=statistics.mean(v for i,c,v in g);ids=';'.join(str(i) for i,c,v in g);constructs=';'.join(c for i,c,v in g)
  row=dict(zip(FIELDS,[asset['source_id'],ids,'david',task['task_id'],H(task['task_uid']+'|'+h),s,h,format(y,'.17g'),cfg['label_unit'],task['cell'],'AUTHOR_POOLED_CLONE_ENDPOINT; within-cell exact-sequence endpoint AM','CANDIDATE','AUTHOR_TABLE_ROW_QC_PASS',asset['sha256'],'AUTHOR_RATIOS_T4T0_NATIVE_V1']))
  row.update(dataset_version=cfg.get('dataset_version','DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1'),task_uid=task['task_uid'],source_construct_ids=constructs,N_source_observations=len(g));out.append(row)
 out.sort(key=lambda r:r['sample_uid'])
 return out,rejects,{'raw_author_rows':N,'parsed_rows':N,'valid_measurement_rows':sum(len(g) for g in groups.values()),'candidate_unique':len(out),'rejected_source_rows':len(rejects),'duplicate_observations_consolidated':sum(len(g)-1 for g in groups.values())}

def main(root,cfg,sources):
 results=[]
 for task in cfg['tasks']:
  asset=next(a for a in sources['assets'] if a['source_id']==task['source_id']);p=asset_path(root,'david',asset);verify_asset(p,asset);rows,rej,count=derive(csvrows(p),task,asset,cfg);out=root/'processed/david'/task['task_id'];fields=FIELDS+['dataset_version','task_uid','source_construct_ids','N_source_observations'];table(out/'seq_label.csv',rows,fields);table(out/'LABEL_LINEAGE.csv',rows,fields);table(out/'qc_rejections.csv',rej,['source_id','source_row_ids','source_construct_ids','qc_decision','qc_reason']);table(out/'QC_REJECTION_LEDGER.csv',rej,['source_id','source_row_ids','source_construct_ids','qc_decision','qc_reason']);table(out/'candidate_ledger.csv',[{'task_uid':task['task_uid'],'sample_uid':r['sample_uid'],'status':'CANDIDATE_ONLY'} for r in rows],['task_uid','sample_uid','status'])
  summary={'dataset_version':cfg['dataset_version'],'replay_level':cfg['replay_level'],'status':'QC_INDEPENDENTLY_REBUILT','scope':'AUTHOR_PROCESSED_NATIVE_ENDPOINT_TABLE_ONLY','task_id':task['task_id'],'counts':count,'label_formula':cfg['label_formula'],'label_unit':cfg['label_unit'],'label_hash':digest(out/'seq_label.csv'),'no_global_scaling':True,'no_reference_read':True,'scientific_admission_status':'CANDIDATE_ONLY','public_release_authorization':'NOT_AUTHORIZED'};dump(out/'qc_summary.json',summary);dump(out/'rebuild_provenance.json',{'nodes':['downloaded author table SHA','seq field, ratios_T4T0 field, row and construct IDs','canonical DNA and finite physical native ratio','same-cell exact sequence aggregate AM','candidate native sequence-label'],'source':asset,'never_used':['historical cohort','historical split','GC residualized ratio','effect-size delta'],'author_earlier_read_QC_rebuilt':False});results.append(summary)
 return {'tasks':results}

def verify(root,cfg,sources):
 tasks=[]
 for a in sources['assets']:verify_asset(asset_path(root,'david',a),a)
 for task in cfg['tasks']:
  out=root/'processed/david'/task['task_id'];p=out/'seq_label.csv';q=js(out/'qc_summary.json');sp=js(out/'split/split_protocol.json');mp=out/'split/iid_10fold_manifest.csv';rows=list(csvrows(p));validate_seq_rows(rows)
  if digest(p)!=q['label_hash'] or digest(mp)!=sp['manifest_sha256']:fail('BLOCKED_OUTPUT_HASH','changed QC/split')
  if any(r['label_unit']!=cfg['label_unit'] or r['condition_id']!=task['cell'] or r['task_uid']!=task['task_uid'] for r in rows):fail('BLOCKED_LABEL_OR_CONDITION','wrong cell or task unit')
  manifest=list(csvrows(mp));counts=validate_folds(rows,manifest)
  if q.get('dataset_version')!=cfg['dataset_version'] or any(r.get('dataset_version')!=cfg['dataset_version'] or not 0<=float(r['label'])<=1 for r in rows):fail('BLOCKED_VERSION_OR_LABEL','version or label domain mismatch')
  if not (out/'LABEL_LINEAGE.csv').exists() or digest(out/'LABEL_LINEAGE.csv')!=digest(p):fail('BLOCKED_LINEAGE','complete matching lineage required')
  rej=out/'QC_REJECTION_LEDGER.csv'
  if not rej.exists():fail('BLOCKED_REJECTION_LEDGER','missing rejection ledger')
  rejected=list(csvrows(rej));passed_rows=set();failed_rows=set()
  for r in rows:
   if r['input_asset_sha256']!=next(a['sha256'] for a in sources['assets'] if a['source_id']==r['source_id']):fail('BLOCKED_LINEAGE','wrong source asset hash')
   for v in r['source_row_ids'].split(';'):
    if v in passed_rows:fail('BLOCKED_LINEAGE','source row represented twice')
    passed_rows.add(v)
  for r in rejected:
   if r['source_row_ids'] in failed_rows:fail('BLOCKED_REJECTION_LEDGER','duplicate rejected row')
   failed_rows.add(r['source_row_ids'])
  if passed_rows&failed_rows or passed_rows|failed_rows!={str(i) for i in range(1,q['counts']['raw_author_rows']+1)}:fail('BLOCKED_LINEAGE','source rows not fully accounted for')
  allocation=independent_folds([r['sequence_sha256'] for r in rows],42)
  if any(int(m['fold'])!=allocation[m['sequence_sha256']] for m in manifest):fail('BLOCKED_SPLIT_PROTOCOL','not the pinned seed/order/PRNG allocation')
  support=js(root/'receipts/david/OFFLINE_DETERMINISM.json') if (root/'receipts/david/OFFLINE_DETERMINISM.json').exists() else {}
  if support.get('status')!='DETERMINISTIC_EXACT':fail('BLOCKED_DETERMINISM','detached offline rebuild and privacy scan required')
  for item in support['checks']:
   if item['task_id']==task['task_id'] and digest(out/item['path'])!=item['first_sha256']:fail('BLOCKED_DETERMINISM','stale proof')
  tasks.append({'task_id':task['task_id'],'N':len(rows),'fold_counts':counts,'source':'NETWORK_OR_CACHE_METHOD_IN_RECEIPT','QC':'QC_INDEPENDENTLY_REBUILT_AUTHOR_PROCESSED_ENDPOINT','split':'VALID_IID_NEW_SPLIT_ONLY_UNTIL_EXTERNAL_COMPARATOR','rights':'DOWNLOAD_ONLY; REDISTRIBUTION_UNRESOLVED','admission':'CANDIDATE_ONLY','publish':False,'dataset_version':cfg['dataset_version'],'reconstruction_status':'PUBLIC_SOURCE_RECONSTRUCTION_PASS','scientific_admission_status':'CANDIDATE_ONLY','training_authorization':False,'active_benchmark':False,'historical_fold_status':'HISTORICAL_FOLD_NOT_APPLICABLE_TO_NEW_VERSION'});dump(out/'verification_report.json',tasks[-1])
 if cfg.get('reconciliation_status')=='BLOCKED_HISTORICAL_COHORT_POLICY':
  dump(root/'receipts/david/reconciliation_BLOCKER.json',{'status':'BLOCKED_HISTORICAL_COHORT_POLICY','detail':'Public finite native endpoints produce a strict superset of historical cohort; prior selection policy unresolved; do not trim to match reference.','candidate_self_checks_passed':True,'no_official_export':True})
  fail('BLOCKED_HISTORICAL_COHORT_POLICY','independent candidate self-checks pass but historical cohort policy unresolved')
 return {'status':'PASS_ENGINEERING_SELF_CONSISTENCY','tasks':tasks}
