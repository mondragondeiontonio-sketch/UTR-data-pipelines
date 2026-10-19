import unittest,tempfile,csv,gzip,hashlib,json,sys,importlib.util,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];sys.path.insert(0,str(R))
def mod(name):
 spec=importlib.util.spec_from_file_location(name,R/'extensions'/(name+'.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
runner=mod('runner');arc=mod('arc')
class ExtensionTests(unittest.TestCase):
 def fixture(self,threshold=100):
  td=tempfile.TemporaryDirectory();self.addCleanup(td.cleanup);root=Path(td.name);p=root/'raw/castillo_defined/r1.csv.gz';p.parent.mkdir(parents=True)
  with gzip.open(p,'wt',newline='') as f:
   w=csv.writer(f);w.writerow(['UTR','total','rl','rl_zscore']);w.writerows([['ACGT',100,2,-99],['ACGT',1000,4,99],['AAAA',99,7,8],['NNNN',100,2,2]])
  a=dict(source_id='r1',filename=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
  cfg=dict(experiment='castillo_defined',assets=[a],tasks=[dict(task_id='t',task_uid='u',source_contains='r1',min_total=threshold,sequence_column='UTR')],dataset_version='test',label_unit='MRL')
  return root,cfg,p
 def test_author_native_rl_not_zscore_and_equal_duplicate_mean(self):
  root,cfg,_=self.fixture();runner.native_qc(root,cfg)
  with (root/'processed/castillo_defined/t/seq_label.csv').open() as f:rr=list(csv.DictReader(f))
  self.assertEqual(len(rr),1);self.assertEqual(float(rr[0]['label']),3)
 def test_threshold_boundary_is_inclusive(self):
  root,cfg,_=self.fixture();q=runner.native_qc(root,cfg)[0];self.assertEqual(q['N_unique_sequences'],1);self.assertEqual(q['rejections']['BELOW_APPROVED_TOTAL'],1)
 def test_tcell_full_rep1_no_old_depth100_gate(self):
  root,cfg,_=self.fixture(None);q=runner.native_qc(root,cfg)[0];self.assertEqual(q['N_unique_sequences'],2)
 def test_corrupt_source_fails(self):
  root,cfg,p=self.fixture();p.write_bytes(b'bad')
  with self.assertRaises(Exception):runner.native_qc(root,cfg)
 def test_geisberg_hour_ruling_and_no_scaling(self):
  cfg=json.loads((R/'extensions/geisberg_annotated.json').read_text());self.assertEqual(cfg['label_unit'],'hour');self.assertEqual(cfg['label_column'],'y_raw')
 def test_plus_sources_do_not_mix_minus(self):
  cfg=json.loads((R/'extensions/rabani_plus.json').read_text());ids=[s for t in cfg['tasks'] for s in t['curve_ids']];self.assertEqual(len(ids),6);self.assertTrue(all('.40A.' in s and '.00A.' not in s for s in ids))
 def test_fixed_split_rejects_wrong_cohort_instead_of_selecting(self):
  td=tempfile.TemporaryDirectory();self.addCleanup(td.cleanup);root=Path(td.name);cfg=dict(experiment='penta_public',tasks=[dict(task_id='t',split_bundle_path=str(root/'fixed.csv.gz'))]);d=root/'processed/penta_public/t';d.mkdir(parents=True)
  with (d/'seq_label.csv').open('w') as f:f.write('sequence,sequence_sha256,sample_uid,label\nACGT,x,u,1\n')
  (d/'qc_summary.json').write_text(json.dumps(dict(label_sha256=hashlib.sha256((d/'seq_label.csv').read_bytes()).hexdigest())))
  with gzip.open(root/'fixed.csv.gz','wt') as f:f.write('sequence_sha256,outer_fold,partition_role\ny,1,CV\n')
  cfg['tasks'][0]['split_sha256']=hashlib.sha256((root/'fixed.csv.gz').read_bytes()).hexdigest()
  with self.assertRaisesRegex(AssertionError,'cohort differs'):arc.split_or_verify('split',root,cfg,False)
 def test_offline_missing_source_fails_closed(self):
  td=tempfile.TemporaryDirectory();self.addCleanup(td.cleanup)
  r=subprocess.run([sys.executable,str(R/'extensions/runner.py'),'--experiment','penta_public','--stage','download','--offline','--data-root',td.name],capture_output=True,text=True)
  self.assertNotEqual(r.returncode,0);self.assertTrue((Path(td.name)/'receipts/penta_public/download_BLOCKED.json').exists())

class ResourceScanTests(unittest.TestCase):
 def scanner(self):
  spec=importlib.util.spec_from_file_location('current_scanner',R/'tools/verify_no_private_content.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
 def test_unknown_gzip_data_is_rejected(self):
  td=tempfile.TemporaryDirectory();self.addCleanup(td.cleanup);root=Path(td.name)
  (root/'unknown.csv.gz').write_bytes(gzip.compress(b'sequence,label\nACGT,1\n'))
  self.assertTrue(self.scanner().scan(root)['findings'])
 def test_authorized_resource_tampering_is_rejected(self):
  from unittest.mock import patch
  m=self.scanner();td=tempfile.TemporaryDirectory();self.addCleanup(td.cleanup);root=Path(td.name);(root/'fixed.csv.gz').write_bytes(gzip.compress(b'sequence,label\nACGT,1\n'))
  auth={'fixed.csv.gz':dict(sha256='0'*64,bytes=(root/'fixed.csv.gz').stat().st_size,header=['sequence','label'],kind='TEST')}
  with patch.object(m,'RESOURCE_AUTH',auth):self.assertTrue(any(r['finding']=='AUTHORIZED_RESOURCE_HASH_MISMATCH' for r in m.scan(root)['findings']))
