"""New standard-library engineering code; no historical input fallback."""
import csv,datetime,gzip,hashlib,json,math,os,re,sys,time,urllib.request,urllib.error,zipfile,tarfile
from pathlib import Path
ALLOW=('castillo','danio','david','geisberg','maputr','penta','rabani','sabeti','sample','su','tria','virus197','yeast_leaders','yeast_random')
class Blocked(Exception):
 def __init__(self,code,detail):self.code=code;self.detail=detail;super().__init__(code+': '+str(detail))
def fail(code,detail):raise Blocked(code,detail)
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def digest(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def H(s):return hashlib.sha256(s.encode()).hexdigest()
def js(p):return json.loads(Path(p).read_text())
def dump(p,obj):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(obj,indent=2,sort_keys=True,ensure_ascii=False)+'\n')
def canon(s):return ''.join(s.split()).upper().replace('U','T')
def table(p,rows,fields):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with open(p,'w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(rows)
def csvrows(p):
 with open(p,encoding='utf-8',newline='') as f:yield from csv.DictReader(f)
def safe_child(root,name):
 root=Path(root).resolve()
 if not name or Path(name).is_absolute() or '..' in Path(name).parts or '\\' in name:fail('BLOCKED_PRIVATE_PATH','invalid relative asset name')
 p=root/name
 if p.is_symlink() or not p.resolve().is_relative_to(root):fail('BLOCKED_PRIVATE_PATH','symlink or escaping asset')
 return p

def validate_asset(a):
 if not re.fullmatch(r'[0-9a-f]{64}',a.get('sha256','')) or not isinstance(a.get('bytes'),int) or a['bytes']<=0:fail('BLOCKED_SOURCE_MANIFEST','missing exact hash/byte size')
 safe_child(Path('.'),a['filename'])
 if a.get('access')!='PUBLIC_DIRECT' or not a.get('url','').startswith('https://'):fail('BLOCKED_SOURCE_MANIFEST','source not approved public HTTPS direct asset')

def asset_path(root,exp,a):
 root=Path(root).resolve();base=root/'raw'/exp
 for p in [root/'raw',base]:
  if p.is_symlink():fail('BLOCKED_PRIVATE_PATH','asset parent symlink')
 if not base.resolve().is_relative_to(root):fail('BLOCKED_PRIVATE_PATH','asset parent escapes workspace')
 return safe_child(base,a['filename'])
def verify_asset(p,a):
 if not p.is_file() or p.is_symlink():fail('BLOCKED_REQUIRED_ASSET',a['source_id'])
 if p.stat().st_size!=a['bytes'] or digest(p)!=a['sha256']:fail('BLOCKED_SOURCE_HASH',a['source_id'])

def download_asset(root,exp,a,offline=False,resume=False,force=False):
 validate_asset(a);p=asset_path(root,exp,a);p.parent.mkdir(parents=True,exist_ok=True)
 method='NETWORK_DOWNLOADED';final_url=None;http_status=None;attempts=0
 if offline or (resume and p.exists() and not force):
  verify_asset(p,a);method='CACHED_VERIFIED'
 else:
  part=p.with_name(p.name+'.part')
  if part.is_symlink():fail('BLOCKED_PRIVATE_PATH','symlink partial file')
  last=None
  for attempt in range(3):
   attempts=attempt+1
   try:
    req=urllib.request.Request(a['url'],headers={'User-Agent':'NonCoM-Engineering-Rebuild/0.1'})
    with urllib.request.urlopen(req,timeout=30) as response,open(part,'wb') as out:
     final_url=response.url;http_status=response.status
     if not final_url.startswith('https://'):fail('BLOCKED_SOURCE_REDIRECT','HTTPS required')
     total=0
     while True:
      b=response.read(1048576)
      if not b:break
      total+=len(b)
      if total>a['bytes']:fail('BLOCKED_SOURCE_HASH','download exceeds expected size')
      out.write(b)
    verify_asset(part,a);os.replace(part,p);last=None;break
   except (urllib.error.URLError,OSError,Blocked) as e:
    last=e
    if part.exists():part.unlink()
    if isinstance(e,Blocked):raise
    if attempt<2:time.sleep(0.25*(2**attempt))
  if last:fail('BLOCKED_SOURCE_DOWNLOAD',str(last))
 return {'source_id':a['source_id'],'filename':a['filename'],'requested_URL':a['url'],'resolved_URL':final_url,'method':method,'UTC':utc(),'bytes':p.stat().st_size,'sha256':digest(p),'HTTP_status':http_status,'attempts':attempts,'runtime':sys.version.split()[0]}

def safe_archive_members(names):
 for name in names:
  safe_child(Path('.'),name)
 return True

def validate_zip(path):
 with zipfile.ZipFile(path) as z:
  safe_archive_members(z.namelist())
  for i in z.infolist():
   if ((i.external_attr>>16)&0o170000)==0o120000:fail('BLOCKED_PRIVATE_PATH','archive symlink')
 return True

class MT19937:
 """MT19937 uint32 and legacy masked interval sampling; fresh implementation."""
 def __init__(self,seed):
  self.state=[seed&0xffffffff]
  for i in range(1,624):self.state.append((1812433253*(self.state[-1]^(self.state[-1]>>30))+i)&0xffffffff)
  self.index=624
 def uint32(self):
  if self.index>=624:
   for i in range(624):
    y=(self.state[i]&0x80000000)|(self.state[(i+1)%624]&0x7fffffff)
    self.state[i]=self.state[(i+397)%624]^(y>>1)^(0x9908b0df if y&1 else 0)
   self.index=0
  y=self.state[self.index];self.index+=1;y^=y>>11;y^=(y<<7)&0x9d2c5680;y^=(y<<15)&0xefc60000;y^=y>>18
  return y&0xffffffff
 def interval(self,n):
  mask=n
  for sh in [1,2,4,8,16]:mask|=mask>>sh
  while True:
   v=self.uint32()&mask
   if v<=n:return v
 def shuffle(self,items):
  for i in range(len(items)-1,0,-1):
   j=self.interval(i);items[i],items[j]=items[j],items[i]

def independent_folds(sequence_ids,seed=42):
 ordered=sorted(set(sequence_ids));MT19937(seed).shuffle(ordered)
 return {s:i%10 for i,s in enumerate(ordered)}

def validate_seq_rows(rows):
 seen=set()
 for r in rows:
  s=r['sequence'];y=float(r['label'])
  if not s or canon(s)!=s or not set(s)<=set('ACGT') or not math.isfinite(y):fail('BLOCKED_LABEL_OR_SEQUENCE','invalid canonical value')
  if r['sample_uid'] in seen or r['sequence_sha256']!=H(s):fail('BLOCKED_DUPLICATE','identity inconsistency')
  seen.add(r['sample_uid'])
 return seen

def validate_folds(rows,manifest):
 byid={r['sample_uid']:r for r in rows};seen=set();groups={};counts=[0]*10
 for m in manifest:
  uid=m['sample_uid'];fold=int(m['fold'])
  if uid not in byid or uid in seen or fold not in range(10):fail('BLOCKED_SPLIT_IDENTITIES','bad sample or fold')
  seen.add(uid);s=byid[uid]['sequence_sha256']
  if s in groups and groups[s]!=fold:fail('BLOCKED_DUPLICATE_LEAK','exact identity crosses folds')
  groups[s]=fold;counts[fold]+=1
 if seen!=set(byid) or not all(counts):fail('BLOCKED_SPLIT_COVERAGE','missing sample or empty fold')
 return counts

FIELDS=['source_id','source_row_ids','experiment_id','task_id','sample_uid','sequence','sequence_sha256','label','label_unit','condition_id','replicate_provenance','qc_decision','qc_reason','input_asset_sha256','transform_version']
def growth_qc(root,exp,cfg,sources):
 a=sources['assets'][0];p=asset_path(root,exp,a);verify_asset(p,a);out=root/'processed'/exp/cfg['task_id'];out.mkdir(parents=True,exist_ok=True)
 groups={};rejections=[];input_n=0
 with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:
  reader=csv.DictReader(f)
  if not {'UTR','growth_rate'}<=set(reader.fieldnames or []):fail('BLOCKED_SOURCE_SCHEMA','UTR and growth_rate required')
  for i,r in enumerate(reader,1):
   input_n+=1;s=canon(r['UTR']);reasons=[]
   try:y=float(r['growth_rate'])
   except (ValueError,TypeError):y=float('nan')
   if not s or not set(s)<=set('ACGT'):reasons.append('INVALID_DNA_SEQUENCE')
   if len(s)>50:reasons.append('OVER_MAX_LEN')
   if not math.isfinite(y):reasons.append('MISSING_OR_NONFINITE_Y')
   if reasons:rejections.append({'source_row_ids':str(i),'qc_reason':';'.join(reasons)});continue
   groups.setdefault(s,[]).append((i,y))
 rows=[];ledger=[]
 for s,g in sorted(groups.items()):
  ids=';'.join(str(i) for i,y in g);vals=[y for i,y in g]
  if any(v!=vals[0] for v in vals[1:]):
   rejections.extend({'source_row_ids':str(i),'qc_reason':'CONFLICTING_EXACT_SEQUENCE_Y'} for i,y in g);continue
  h=H(s);rows.append(dict(zip(FIELDS,[a['source_id'],ids,exp,cfg['task_id'],H(cfg['task_uid']+'|'+h),s,h,format(vals[0],'.17g'),cfg['label_unit'],'BY4741_RANDOM_LIBRARY','AUTHOR_PROCESSED_SINGLE_ENDPOINT','CANDIDATE','SOURCE_TABLE_QC_PASS',a['sha256'],'GROWTH_NATIVE_NO_SCALING_V1'])))
  ledger.append({'sample_uid':rows[-1]['sample_uid'],'source_row_ids':ids,'status':'CANDIDATE_ONLY','scientific_admission_status':cfg['scientific_admission_status']})
 rows.sort(key=lambda r:r['sample_uid']);table(out/'seq_label.csv',rows,FIELDS);table(out/'candidate_ledger.csv',ledger,['sample_uid','source_row_ids','status','scientific_admission_status']);table(out/'qc_rejections.csv',rejections,['source_row_ids','qc_reason'])
 summary={'status':'QC_INDEPENDENTLY_REBUILT','scope':'AUTHOR_PROCESSED_TABLE_QC_ONLY','input_rows':input_n,'parsed_valid_rows':sum(len(v) for v in groups.values()),'candidate_unique':len(rows),'rejected_source_rows':len(rejections),'duplicates_consolidated':sum(len(v)-1 for v in groups.values()),'reasons':dict(__import__('collections').Counter(r['qc_reason'] for r in rejections)),'label_unit':cfg['label_unit'],'global_scaling':False,'label_hash':digest(out/'seq_label.csv'),'scientific_admission_status':cfg['scientific_admission_status'],'public_release_authorization':'NOT_AUTHORIZED'}
 dump(out/'qc_summary.json',summary);dump(out/'rebuild_provenance.json',{'source':a,'edges':['author UTR/growth_rate -> source row identity','canonical sequence + finite growth + max length50','same-label exact duplicates consolidated; conflicting labels rejected','native growth proxy candidate, no inherited cohort'],'rules':'AUTHOR_PROCESSED_MAX50_EXACT_CONFLICT_WITHHOLD_V1'})
 if rows:dump(out/'worked_label_example.json',{'source_row_ids':rows[0]['source_row_ids'],'formula':'label = author growth_rate; no transformation','label':rows[0]['label'],'unit':cfg['label_unit']})
 return summary

def geisberg_inspect(root,exp,cfg,sources):
 a=sources['assets'][0];p=asset_path(root,exp,a);verify_asset(p,a);n=0
 with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:
  reader=csv.DictReader(f,delimiter='\t');headers=reader.fieldnames
  for row in reader:n+=1
 dump(root/'processed'/exp/'source_column_inventory.json',{'rows':n,'columns':headers,'source_sha256':a['sha256'],'sequence_column_authenticated':False,'target_unit_definition':'min from existing candidate; exact public unit/precision mapping not independently rebuilt','required_unresolved':sources['required_unresolved']})
 fail('BLOCKED_REQUIRED_ASSET',sources['required_unresolved'])

def validate_config(cfg):
 if cfg.get('training_authorization') is True or cfg.get('active_benchmark') is True:fail('BLOCKED_ROLE_CONFLICT','training or active benchmark unauthorized')
 if cfg.get('public_release_authorization') not in ['NOT_AUTHORIZED',False] or cfg.get('scientific_admission_status')!='CANDIDATE_ONLY':fail('BLOCKED_ROLE_CONFLICT','role/publication mutated')
 if cfg.get('experiment')=='yeast_random':
  if cfg.get('role')!='GROWTH_PROXY' or cfg.get('label_unit')!='author_growth_enrichment' or cfg.get('task_id')!='F133____growth_rate':fail('BLOCKED_ROLE_OR_UNIT','growth proxy definition changed')
  sp=cfg.get('split_protocol',{})
  if sp.get('seed')!=42 or sp.get('folds')!=10 or sp.get('group')!='canonical exact sequence':fail('BLOCKED_PROTOCOL','unapproved split mutation')
 if cfg.get('experiment')=='rabani':
  if cfg.get('condition')!='00A/A-' or cfg.get('role')!='A_MINUS_FIXED_REPORTER_HALF_LIFE':fail('BLOCKED_CONDITION','only approved A-minus research target')
  if cfg.get('training_authorization') or cfg.get('active_benchmark'):fail('BLOCKED_ROLE_CONFLICT','training/active unauthorized')
 if cfg.get('experiment')=='david':
  if cfg.get('dataset_version')!='DAVID_SIEGEL_AUTHOR_QC_PUBLIC_V1':fail('BLOCKED_VERSION','new David author-public version required')
  if cfg.get('role')!='RETENTION_RATIO_REPORTER' or cfg.get('label_unit')!='dimensionless ratio in [0,1]' or cfg.get('split_protocol',{}).get('seed')!=42 or cfg.get('split_protocol',{}).get('folds')!=10:fail('BLOCKED_PROTOCOL','wrong David role or split')
 if cfg.get('experiment')=='geisberg' and cfg.get('role')!='ENDOGENOUS_TRANSCRIPT_CONTEXT_PROXY':fail('BLOCKED_ROLE_CONFLICT','wrong transcript-context role')

def split_stage(root,exp,cfg):
 out=root/'processed'/exp/cfg['task_id'];p=out/'seq_label.csv';summary=js(out/'qc_summary.json') if (out/'qc_summary.json').exists() else {}
 if summary.get('status')!='QC_INDEPENDENTLY_REBUILT' or not p.exists():fail('BLOCKED_QC','independent QC first')
 if digest(p)!=summary['label_hash']:fail('BLOCKED_QC_HASH','QC output altered')
 if cfg.get('split_protocol',{}).get('method')!='SORT_SEQUENCE_SHA256_MT19937_FISHER_YATES_MIN_LOAD' or exp!='yeast_random':fail('BLOCKED_HISTORICAL_SPLIT_REGEN','unresolved approved protocol')
 rows=list(csvrows(p));validate_seq_rows(rows);alloc=independent_folds([r['sequence_sha256'] for r in rows],cfg['split_protocol']['seed']);dest=out/'split'
 mm=[{'task_id':cfg['task_id'],'sample_uid':r['sample_uid'],'sequence_sha256':r['sequence_sha256'],'fold':alloc[r['sequence_sha256']],'split_protocol_id':'CUPERUS_EXACT_MT19937_SEED42_MINLOAD_ENGINEERING_V1'} for r in rows];counts=validate_folds(rows,mm)
 table(dest/'iid_10fold_manifest.csv',mm,list(mm[0]));receipt={**cfg['split_protocol'],'status':'VALID_IID_NEW_SPLIT_ONLY','fold_counts':counts,'generator_input_sha256':digest(p),'manifest_sha256':digest(dest/'iid_10fold_manifest.csv'),'reference_read':False,'no_existing_fold_replacement':True,'runtime':sys.version.split()[0]};dump(dest/'split_protocol.json',receipt);return receipt

def verify_stage(root,exp,cfg,sources):
 for a in sources['assets']:verify_asset(asset_path(root,exp,a),a)
 out=root/'processed'/exp/cfg['task_id'];p=out/'seq_label.csv'
 if not p.exists():fail('BLOCKED_QC','QC output missing')
 rows=list(csvrows(p));validate_seq_rows(rows);q=js(out/'qc_summary.json');sp=js(out/'split/split_protocol.json');mp=out/'split/iid_10fold_manifest.csv'
 if q['label_hash']!=digest(p) or sp['manifest_sha256']!=digest(mp):fail('BLOCKED_OUTPUT_HASH','changed output')
 if any(r['label_unit']!=cfg['label_unit'] or r['task_id']!=cfg['task_id'] or r['qc_decision']!='CANDIDATE' for r in rows):fail('BLOCKED_ROLE_OR_UNIT','metadata changed')
 counts=validate_folds(rows,list(csvrows(mp)))
 result={'status':'PASS_ENGINEERING_SELF_CONSISTENCY','source':'VERIFIED_DECLARED_ASSETS; ACQUISITION_METHOD_IN_DOWNLOAD_RECEIPT','label_qc':q['status'],'split':sp['status'],'role':'CANDIDATE_ONLY; GROWTH_PROXY; historical role conflict unresolved','rights':'DOWNLOAD_ONLY; REDISTRIBUTION_UNRESOLVED','publish':'NOT_AUTHORIZED','N':len(rows),'fold_counts':counts,'historical_comparison':'NOT_PERFORMED_BY_PUBLIC_ENTRYPOINT'};dump(out/'verification_report.json',result);return result
