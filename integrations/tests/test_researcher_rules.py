import unittest,tempfile,json,csv,gzip,hashlib,sys,importlib.util
from pathlib import Path
R=Path(__file__).resolve().parents[2];sys.path.insert(0,str(R))
from integrations.runner import emit,split,read
spec=importlib.util.spec_from_file_location('r2_castillo',R/'extensions/castillo_random_qc.py');cq=importlib.util.module_from_spec(spec);spec.loader.exec_module(cq)
class ResearcherRules(unittest.TestCase):
 def test_n25_any_individual_rep_depth_not_combined_depth(self):
  with tempfile.TemporaryDirectory() as td:
   root=Path(td);assets=[]
   for rep in [1,2]:
    p=root/'raw/castillo_random_public'/f'N25_r{rep}.csv.gz';p.parent.mkdir(parents=True,exist_ok=True)
    with gzip.open(p,'wt',newline='') as f:
     w=csv.writer(f);w.writerow(['UTR','total','rl']);w.writerows([['ACGT',60,3],['AAAA',100 if rep==1 else 10,2 if rep==1 else 6]])
    assets.append(dict(source_id=p.name,filename=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
   cfg=dict(experiment='castillo_random_public',tasks=[dict(task_id='t',task_uid='u',token='N25')],assets=assets,dataset_version='test',QC_rule='confirmed');cq.qc(root,cfg);rr=read(root/'processed/castillo_random_public/t/seq_label.csv');self.assertEqual(len(rr),1);self.assertEqual(rr[0]['sequence'],'AAAA');self.assertEqual(float(rr[0]['label']),4)
 def test_same_sequence_observations_mean_not_first(self):
  with tempfile.TemporaryDirectory() as td:
   cfg=dict(version='test',acquisition='test');t=dict(task_id='t',task_uid='u',unit='native');rr=emit(Path(td),cfg,t,[('ACGT',1),('ACGU',5)],{});self.assertEqual(len(rr),1);self.assertEqual(float(rr[0]['label']),3)
 def test_invalid_labels_are_not_exported(self):
  with tempfile.TemporaryDirectory() as td:
   rr=emit(Path(td),dict(version='v',acquisition='t'),dict(task_id='t',task_uid='u',unit='native'),[('ACGT',1),('AAAA',float('nan')),('NN',2)],{});self.assertEqual(len(rr),1)
 def test_historical_membership_mismatch_blocks_no_whitelist(self):
  with tempfile.TemporaryDirectory() as td:
   root=Path(td);t=dict(task_id='t',task_uid='u',unit='native');cfg=dict(version='v',acquisition='test',tasks=[t],require_old_cohort=True);emit(root,cfg,t,[('ACGT',1)],{})
   with self.assertRaisesRegex(ValueError,'cohort differs'):split(root,cfg)
 def test_family_identity_is_explicit(self):
  cfg=json.loads((R/'integrations/profiles.json').read_text());self.assertIn('NOT Rabani',cfg['danio_author_annotation']['identity']);self.assertTrue(all(t['label_col'].startswith('log2_MRL_') for t in cfg['danio_author_annotation']['tasks']))
 def test_virus_4508_keeps_full_library_CPM_denominators(self):
  cfg=json.loads((R/'integrations/profiles.json').read_text())['virus_secondary4508'];self.assertEqual(cfg['full_library_depths']['0h_1'],1845282);self.assertEqual(cfg['full_library_depths']['36h_1'],576490)

class MapUTRAliasTests(unittest.TestCase):
 def helper(self):
  spec=importlib.util.spec_from_file_location('map_final',R/'integrations/maputr/finalize_tasks.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
 def row(self,pool,value):
  return dict(sequence='ACGT',subpool=pool,**{c:str(value) for c in ['rna_rep1','rna_rep2','rna_rep3','dna_rep1','dna_rep2','dna_rep3']})
 def test_aliases_do_not_weight_distinct_pool_measurements(self):
  a=self.row('p1',1);b=self.row('p2',2);self.assertEqual(len(self.helper().unique_measurements([a,a,a,b])),2)
 def test_conflicting_same_oligo_pool_counts_block(self):
  a=self.row('p1',1);b=self.row('p1',2)
  with self.assertRaisesRegex(AssertionError,'inconsistent raw counts'):self.helper().unique_measurements([a,b])
