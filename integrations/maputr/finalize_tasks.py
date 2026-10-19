"""New version six-task exact-sequence view from independently verified public build.
IID uses canonical identity only; pairs/subpools are lineage/OOD metadata, not IID barriers.
"""
import argparse,csv,gzip,json,math,sys,statistics,collections
from pathlib import Path
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R));from integrations.runner import emit,split,verify,read
from runtime.core import digest,dump

def unique_measurements(raw):
 seen={};unique=[]
 cols=['rna_rep'+str(j) for j in range(1,4)]+['dna_rep'+str(j) for j in range(1,4)]
 for row in raw:
  key=(row['sequence'],row['subpool']);counts=tuple(float(row[c]) for c in cols)
  if key in seen:
   assert counts==seen[key],'same physical oligo/pool has inconsistent raw counts'
  else:seen[key]=counts;unique.append(row)
 return unique

def main():
 p=argparse.ArgumentParser();p.add_argument('--build-root',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);a=p.parse_args();root=a.data_root;assert not root.exists() or not any(root.iterdir());root.mkdir(parents=True,exist_ok=True)
 cfg=json.loads((Path(__file__).with_name('tasks.json')).read_text());lineage=[]
 for t in cfg['tasks']:
  src=a.build_root/'3UTR/MapUTR'/t['assay_dir']/(t['allele'].lower()+'_only_unsplit.csv.gz');raw=read(src);measurements=unique_measurements(raw);obs=[]
  for row in measurements:
   rna=[float(row['rna_rep'+str(j)]) for j in range(1,4)];dna=[float(row['dna_rep'+str(j)]) for j in range(1,4)];assert all(v>0 for v in rna+dna) and int(row['n_reps_used'])==3
   ys=[math.log(x/y) for x,y in zip(rna,dna)];assert all(abs(y-float(row['label_rep'+str(j)]))<1e-12 for j,y in enumerate(ys,1));value=sum(ys)/3;assert abs(value-float(row['label']))<1e-12;obs.append((row['sequence'],value));lineage.append(dict(task_id=t['task_id'],pair_id=row['pair_id'],subpool=row['subpool'],allele=row['allele'],sequence_sha256=row['sequence_sha256']))
  lineage=[x for x in lineage if x['task_id']!=t['task_id']]+[dict(task_id=t['task_id'],pair_id=row['pair_id'],subpool=row['subpool'],allele=row['allele'],sequence_sha256=row['sequence_sha256']) for row in raw]
  emit(root,cfg,t,obs,dict(raw_allele_observations=len(raw),unique_physical_measurements=len(measurements),duplicate_aliases_removed=len(raw)-len(measurements),source_asset_sha256=digest(src),formula='deduplicate same physical sequence/subpool aliases after six-count equality; equal mean across distinct pool measurements of 3-replicate mean ln(own RNA/own DNA)',centered_label_used=False,author_lnFC_used_as_target=False))
 split(root,cfg);verify(root,cfg)
 from runtime.core import table
 table(root/'PAIR_SUBPOOL_OOD_LINEAGE.csv',lineage,list(lineage[0]));dump(root/'PUBLIC_BUILD_RECEIPT.json',dict(input_public_build_report_sha256=digest(a.build_root/'BUILD_REPORT.json'),independent_verifier='ALL_CHECKS_PASSED_REQUIRED_BY_RUN_SH',version=cfg['version'],historical_replacement=False));print('MapUTR6tasks QC/split/verify PASS',flush=True)
if __name__=='__main__':main()
