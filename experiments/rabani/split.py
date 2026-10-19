from runtime.core import *
def generate(root,cfg):
 p=root/'receipts/rabani/R3_RECONCILIATION.json'
 if not p.exists() or js(p)['status']!='LABEL_AND_COHORT_REPRODUCED':fail('BLOCKED_LABEL_OR_COHORT_REPRODUCTION','R3 must pass before R4')
 result=[]
 for t in cfg['tasks']:
  dest=root/'processed/rabani'/t['task_id'];tablepath=dest/'seq_label.csv'
  if digest(tablepath)!=js(p)['generated_hashes'][t['task_id']]:fail('BLOCKED_RECONCILIATION_STALE','generated labels changed')
  rows=list(csvrows(tablepath));validate_seq_rows(rows);alloc=independent_folds([r['sequence_sha256'] for r in rows],42);mm=[{'task_uid':t['task_uid'],'sample_uid':r['sample_uid'],'sequence_sha256':r['sequence_sha256'],'fold':alloc[r['sequence_sha256']],'split_protocol_id':'RABANI_A_MINUS_FRESH_EXACT_MT19937_42_MOD10'} for r in rows];counts=validate_folds(rows,mm);table(dest/'split/iid_10fold_manifest.csv',mm,list(mm[0]));receipt={'status':'VALID_IID_NEW_SPLIT_ONLY','seed':42,'ordering':'canonical sequence SHA256 ascending before MT19937 shuffle','PRNG':'legacy-compatible MT19937','allocation':'index modulo10','historical_manifest_read':False,'fold_counts':counts,'manifest_sha256':digest(dest/'split/iid_10fold_manifest.csv')};dump(dest/'split/SPLIT_PROVENANCE.json',receipt);result.append(receipt)
 return {'tasks':result}
