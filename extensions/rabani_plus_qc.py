"""All-source A-plus equal-mean version; no historical cohort selection."""
from runtime.core import *
import statistics,collections,re,importlib.util
spec=importlib.util.spec_from_file_location('rabani_math',Path(__file__).resolve().parents[1]/'experiments/rabani/fit.py');fit=importlib.util.module_from_spec(spec);spec.loader.exec_module(fit)

def sequences(path,protocol):
 mapping={};rejects=[]
 with gzip.open(path,'rt',newline='') as f:
  for i,row in enumerate(csv.reader(f,delimiter='\t'),1):
   if len(row)!=2:fail('BLOCKED_SOURCE_SCHEMA','oligo map requires exactly two headerless fields')
   uid,raw=row;reason=''
   if not raw or raw.lower() in ['nan','none']:reason='EMPTY_SEQUENCE'
   elif re.search('SPIKE|CONTROL',uid,re.I):reason='SPIKE_CONTROL'
   elif len(raw)!=protocol['full_length']:reason='FULL_LENGTH_NOT_176'
   elif not set(canon(raw))<=set('ACGT'):fail('BLOCKED_SEQUENCE_ALPHABET','unexpected source alphabet')
   if reason:rejects.append({'source_file':path.name,'source_row':i,'oligo_id':uid,'reason':reason});continue
   seq=canon(raw)[protocol['UTR_start']:protocol['UTR_end']]
   if uid in mapping:fail('BLOCKED_SOURCE_ID','duplicate oligo ID')
   mapping[uid]=(seq,i)
 return mapping,rejects

def curves(path):
 with gzip.open(path,'rt',newline='') as f:
  reader=csv.DictReader(f,delimiter='\t');cols=reader.fieldnames;groups={};records=[]
  if cols[0]!='id':fail('BLOCKED_TIMECOURSE_SCHEMA','id header required')
  for c in cols[1:]:
   m=re.fullmatch(r'(\d+(?:\.\d+)?)h(?:\.(\d+))?',c.strip().lower())
   if not m:fail('BLOCKED_TIMEPOINT','unparsed time column '+c)
   groups.setdefault(float(m.group(1)),[]).append(c)
  times=sorted(groups)
  if not times or len(times)!=len(set(times)):fail('BLOCKED_TIMEPOINT','invalid time axis')
  seen=set()
  for i,r in enumerate(reader,1):
   if r['id'] in seen:fail('BLOCKED_SOURCE_ID','duplicate curve oligo')
   seen.add(r['id']);vals=[]
   for t in times:
    v=[]
    for c in groups[t]:
     try:x=float(r[c])
     except (ValueError,TypeError):x=float('nan')
     if not math.isnan(x):v.append(x)
    vals.append(float(statistics.median(v)) if v else float('nan'))
   records.append((i,r['id'],vals))
 probe=[]
 for _,uid,vs in records:
  if uid=='EMPTY':probe.extend(x for x in vs if not math.isnan(x))
 for _,uid,vs in records[:5]:probe.extend(x for x in vs if not math.isnan(x))
 scale='log2'
 if probe and not any(x<0 for x in probe) and sum(probe)/len(probe)>20:scale='linear'
 return times,groups,records,scale

DIAG=['source_id','source_row','oligo_id','map_source_row','sequence','cell','polyA','n_timepoints','fit_converged','class','dynamic_range_log2','early_intercept','early_slope','r2_early','beta_early','half_life_early','bic_early','r2_late','beta_late','half_life_late','bic_late','t0','slope_before','slope_after','beta_final','r2_final','half_life_final','qc_pass','qc_reason']
def main(root,cfg,sources):
 if cfg['condition']!='40A/A+':fail('BLOCKED_CONDITION','only explicit A-plus extension authorized')
 protocol=cfg['fit_protocol'];mapping_asset=next(a for a in sources['assets'] if 'sequences' in a['source_id']);p=asset_path(root,'rabani_plus',mapping_asset);verify_asset(p,mapping_asset);mapping,maprej=sequences(p,protocol);base=root/'processed/rabani_plus';base.mkdir(parents=True,exist_ok=True);table(base/'SEQUENCE_MAP_REJECTIONS.csv',maprej,['source_file','source_row','oligo_id','reason']);summaries=[]
 for task in cfg['tasks']:
  dest=base/task['task_id'];dest.mkdir(parents=True,exist_ok=True);pool=collections.defaultdict(lambda:collections.defaultdict(list));reject=[];lineage=[];file_summaries=[]
  with open(dest/'FIT_DIAGNOSTICS.csv','w',newline='') as df,open(dest/'TIMECOURSE_LINEAGE.csv','w',newline='') as tf:
   dw=csv.DictWriter(df,fieldnames=DIAG,lineterminator='\n',extrasaction='ignore');dw.writeheader();tw=csv.DictWriter(tf,fieldnames=['source_id','source_row','oligo_id','time_hour','source_columns','input_scale','merged_native_value','log2_abundance','input_asset_sha256','polyA'],lineterminator='\n');tw.writeheader()
   for sid in task['curve_ids']:
    if '.40A.' not in sid or '.00A.' in sid:fail('BLOCKED_CONDITION','A-minus/misidentified curve forbidden')
    a=next(a for a in sources['assets'] if a['source_id']==sid);path=asset_path(root,'rabani_plus',a);verify_asset(path,a);times,groups,records,scale=curves(path);counts=collections.Counter()
    for rowid,uid,vs in records:
     if uid not in mapping:
      reject.append({'source_id':sid,'source_row':rowid,'oligo_id':uid,'qc_reason':'OLIGO_NOT_VALID_IN_SOURCE_MAP'});counts['unmapped_or_control']+=1;continue
     seq,maprow=mapping[uid];ys=[float(fit.np.log2(max(v,1e-10))) if scale=='linear' and not math.isnan(v) else v for v in vs]
     for t,v,y in zip(times,vs,ys):tw.writerow({'source_id':sid,'source_row':rowid,'oligo_id':uid,'time_hour':t,'source_columns':';'.join(groups[t]),'input_scale':scale,'merged_native_value':format(v,'.17g'),'log2_abundance':format(y,'.17g'),'input_asset_sha256':a['sha256'],'polyA':'A+'})
     f=fit.fit_curve(times,ys,task['cell'],protocol);d={'source_id':sid,'source_row':rowid,'oligo_id':uid,'map_source_row':maprow,'sequence':seq,'cell':task['cell'],'polyA':'A+',**f};dw.writerow(d);counts['fitted']+=1
     if f['qc_pass']:
      hl=f['half_life_final'];value=math.log(hl);pool[seq][sid].append(value);lineage.append({'source_id':sid,'source_row':rowid,'oligo_id':uid,'map_source_row':maprow,'sequence':seq,'half_life_hour':format(hl,'.17g'),'ln_half_life_hour':format(value,'.17g'),'polyA':'A+','input_asset_sha256':a['sha256'],'task_uid':task['task_uid']});counts['QC_pass']+=1
     else:reject.append({'source_id':sid,'source_row':rowid,'oligo_id':uid,'qc_reason':f['qc_reason']});counts['QC_rejected']+=1
     if counts['fitted']%20000==0:print(json.dumps({'task':task['task_id'],'file':sid,'fitted':counts['fitted']}),flush=True)
    file_summaries.append({'source_id':sid,'time_hours':times,'scale':scale,'source_rows':len(records),'counts':dict(counts),'sha256':a['sha256']})
  rows=[]
  for seq,byfile in pool.items():
   h=H(seq);value=sum(sum(vals)/len(vals) for vals in byfile.values())/len(byfile);rows.append({'task_uid':task['task_uid'],'task_id':task['task_id'],'sample_uid':H(task['task_uid']+'|'+h),'sequence':seq,'sequence_sha256':h,'label':format(value,'.17g'),'label_unit':'ln(half-life / 1 hour)','condition_id':task['cell']+'|40A/A+','rep_support':len(byfile),'source_ids':';'.join(sorted(byfile)),'qc_decision':'CANDIDATE','dataset_version':cfg['dataset_version']})
  rows.sort(key=lambda r:r['sample_uid']);fields=['task_uid','task_id','sample_uid','sequence','sequence_sha256','label','label_unit','condition_id','rep_support','source_ids','qc_decision','dataset_version'];table(dest/'seq_label.csv',rows,fields);table(dest/'LABEL_LINEAGE.csv',lineage,['source_id','source_row','oligo_id','map_source_row','sequence','half_life_hour','ln_half_life_hour','polyA','input_asset_sha256','task_uid']);table(dest/'QC_REJECTION_LEDGER.csv',reject,['source_id','source_row','oligo_id','qc_reason']);summary={'task_id':task['task_id'],'N':len(rows),'files':file_summaries,'label_hash':digest(dest/'seq_label.csv'),'fit_protocol':protocol,'status':'LABEL_REBUILT_PENDING_ISOLATED_R3_COMPARE','dataset_version':cfg['dataset_version'],'reference_not_used':True};dump(dest/'qc_summary.json',summary);summaries.append(summary)
 return {'tasks':summaries,'status':'NEW_VERSION_LABELS_REBUILT_NO_HISTORICAL_EQUIVALENCE_CLAIM'}
