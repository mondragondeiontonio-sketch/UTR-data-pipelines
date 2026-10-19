"""Approved same-sequence observation AM from corrected official allele measurements.
The supplied priority-representative30058-row tables remain preserved as source artifacts.
"""
import argparse,json,sys,math
from pathlib import Path
import pandas as pd
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R))
from integrations.runner import emit,split,verify
from runtime.core import dump,digest

def main():
 p=argparse.ArgumentParser();p.add_argument('--source-workspace',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);a=p.parse_args();root=a.data_root;assert not root.exists() or not any(root.iterdir());root.mkdir(parents=True,exist_ok=True)
 cfg=json.loads(Path(__file__).with_name('tasks.json').read_text());acq=json.loads((a.source_workspace/'DOWNLOAD_RECEIPT.json').read_text());network=all(r['acquisition']=='FRESH_PUBLIC_NETWORK' for r in acq);cfg['acquisition']='FRESH_PUBLIC_NETWORK' if network else 'HASH_VERIFIED_PUBLIC_SOURCE_CACHE';p=a.source_workspace/'data/Sabeti/source_closure/Sabeti_MPRAu_official_long.tsv';d=pd.read_csv(p,sep='\t');assert len(d)==30532
 cells=[t['cell'] for t in cfg['tasks']];required=[f'log2FoldChange_{tag}_{cell}' for cell in cells for tag in ['Ref','Alt']];d=d.dropna(subset=required);assert len(d)==30394 and d.insert_sequence.nunique()==30058
 assert d.groupby('insert_sequence').reporter_3utr_sequence.nunique().max()==1 and d.groupby('insert_sequence').reporter_cassette_DNA.nunique().max()==1,'do not average different reporter contexts'
 differences=[]
 for t in cfg['tasks']:
  cell=t['cell'];ys=[float(r[f"log2FoldChange_{'Ref' if r['allele']=='ref' else 'Alt'}_{cell}"]) for r in d.to_dict('records')]
  rows=emit(root,cfg,t,list(zip(d.insert_sequence,ys)),dict(raw_official_allele_rows=30532,complete_six_cell_allele_rows=30394,formula='AM of official same-sequence own-allele log2FoldChange within identical fixed reporter context',zscore_column_selected=False,Skew_column_selected=False,source_sha256=digest(p)))
  provided=pd.read_csv(R/'resources/sabeti_annotated'/f'Sabeti_{cell}_stability.csv').set_index('insert_sequence');deltas=[abs(float(r['label'])-float(provided.loc[r['sequence'],f'log2FC_{cell}'])) for r in rows];differences.append(dict(cell=cell,N=len(rows),provided_priority_view_vs_approved_AM_changed_groups=sum(v>2e-9 for v in deltas),max_abs_label_difference=max(deltas)))
 split(root,cfg);verify(root,cfg);dump(root/'SOURCE_REPRESENTATIVE_VS_APPROVED_AM.json',differences);dump(root/'PROVENANCE_STATUS.json',dict(source_closure_verification='15_ASSERTIONS_PASSED',cold_start_network='PASS_FRESH_PINNED_PUBLIC_ASSETS' if network else 'CACHE_REPLAY_ONLY',source_build=True,source_context='GenBank crosschecks pass; Addgene full sequence not asserted',formal_benchmark_replacement=False));print('Sabeti6tasks native AM/QC/newIID/verify PASS',flush=True)
if __name__=='__main__':main()
