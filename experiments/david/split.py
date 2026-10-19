"""Independent exact-sequence Random10. No historical manifest access."""
from runtime.core import *
def generate(root,cfg):
 results=[]
 for task in cfg['tasks']:
  out=root/'processed/david'/task['task_id'];p=out/'seq_label.csv';q=js(out/'qc_summary.json') if (out/'qc_summary.json').exists() else {}
  if not p.exists() or not q:fail('BLOCKED_QC','QC output missing')
  if q['status']!='QC_INDEPENDENTLY_REBUILT' or q['label_hash']!=digest(p):fail('BLOCKED_QC_HASH','independent current QC required')
  rows=list(csvrows(p));validate_seq_rows(rows);alloc=independent_folds([r['sequence_sha256'] for r in rows],42);mm=[{'task_id':task['task_id'],'task_uid':task['task_uid'],'sample_uid':r['sample_uid'],'sequence_sha256':r['sequence_sha256'],'fold':alloc[r['sequence_sha256']],'split_protocol_id':'RANDOM10_EXACT_SHA_MT19937_SEED42'} for r in rows];counts=validate_folds(rows,mm);dest=out/'split';table(dest/'iid_10fold_manifest.csv',mm,list(mm[0]));receipt={'dataset_version':cfg['dataset_version'],**cfg['split_protocol'],'status':'VALID_IID_NEW_SPLIT_ONLY','fold_counts':counts,'N':len(mm),'generator_input_sha256':digest(p),'manifest_sha256':digest(dest/'iid_10fold_manifest.csv'),'reference_read':False,'labels_used_for_assignment':False,'file_byte_identity_with_history':'NOT_CLAIMED'};dump(dest/'split_protocol.json',receipt);results.append(receipt)
 return {'tasks':results}
