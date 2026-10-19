import csv,gzip,hashlib,json,sys,tempfile,unittest,zipfile,importlib.util
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from runtime.core import *
spec=__import__('importlib.util',fromlist=['']).spec_from_file_location('scanner',ROOT/'tools/verify_no_private_content.py');scanner=__import__('importlib.util',fromlist=['']).module_from_spec(spec);spec.loader.exec_module(scanner)
class CoreTests(unittest.TestCase):
 def test_MT_numpy_legacy_golden(self):
  a=list(range(10));MT19937(42).shuffle(a);self.assertEqual(a,[8,1,5,0,7,2,9,4,3,6]);self.assertEqual(MT19937(42).uint32(),1608637542)
 def test_fold_order_invariant(self):self.assertEqual(independent_folds(['a','b','c']),independent_folds(['c','b','a']))
 def test_mask_sequence_duplicates(self):self.assertEqual(len(independent_folds(['a','a','b'])),2)
 def test_escape(self):
  with self.assertRaises(Blocked):safe_child(Path('.'),'../secret')
 def test_archive_escape(self):
  with self.assertRaises(Blocked):safe_archive_members(['../private'])
 def test_zip_escape(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'bad.zip'
   with zipfile.ZipFile(p,'w') as z:z.writestr('../escape','test')
   with self.assertRaises(Blocked):validate_zip(p)
 def test_parent_symlink_blocked(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'outside').mkdir();(p/'root').mkdir();(p/'root/raw').symlink_to(p/'outside')
   with self.assertRaises(Blocked):asset_path(p/'root','synthetic',{'filename':'x'})
 def test_missing_hash(self):
  with self.assertRaises(Blocked):validate_asset({'filename':'x','bytes':1,'sha256':'','access':'PUBLIC_DIRECT','url':'https://example.org/x'})
 def test_offline_missing_no_fallback(self):
  with tempfile.TemporaryDirectory() as d:
   a={'source_id':'synthetic','filename':'x','bytes':1,'sha256':'0'*64,'access':'PUBLIC_DIRECT','url':'https://example.org/x'}
   with self.assertRaises(Blocked):download_asset(Path(d),'synthetic',a,offline=True)
 def test_cached_verified(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);a={'source_id':'synthetic','filename':'x','bytes':1,'sha256':hashlib.sha256(b'x').hexdigest(),'access':'PUBLIC_DIRECT','url':'https://example.org/x'}
   p=asset_path(root,'synthetic',a);p.parent.mkdir(parents=True);p.write_bytes(b'x');self.assertEqual(download_asset(root,'synthetic',a,offline=True)['method'],'CACHED_VERIFIED')
 def test_altered_hash(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'x';p.write_bytes(b'bad')
   with self.assertRaises(Blocked):verify_asset(p,{'source_id':'synthetic','bytes':3,'sha256':'0'*64})
 def test_symlink_resource(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'target').write_text('x');(p/'link').symlink_to(p/'target')
   with self.assertRaises(Blocked):safe_child(p,'link')
 def test_nonfinite_label(self):
  with self.assertRaises(Blocked):validate_seq_rows([{'sequence':'A','label':'nan','sample_uid':'a','sequence_sha256':H('A')}])
 def test_split_crossfold_duplicate(self):
  rows=[{'sample_uid':str(i),'sequence_sha256':H('A')} for i in range(10)];mm=[{'sample_uid':str(i),'fold':i} for i in range(10)]
  with self.assertRaises(Blocked):validate_folds(rows,mm)
 def test_split_missing_sample(self):
  with self.assertRaises(Blocked):validate_folds([{'sample_uid':'a','sequence_sha256':'s'}],[])
 def test_deterministic_writer(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);rs=[{'id':'synthetic','label':'.125'}];table(p/'a',rs,['id','label']);table(p/'b',rs,['id','label']);self.assertEqual(digest(p/'a'),digest(p/'b'))
 def test_privacy_path_signature(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'bad.py';p.write_text('/'+'mnt/'+'d/'+'secret');self.assertEqual(scanner.scan(d)['status'],'BLOCKED_PRIVATE_CONTENT')
 def test_privacy_noncode_and_symlink(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d);(p/'synthetic.csv').write_text('synthetic');(p/'link').symlink_to(p/'synthetic.csv');self.assertEqual(scanner.scan(d)['status'],'BLOCKED_PRIVATE_CONTENT')
 def test_growth_study_QC_synthetic(self):
  with tempfile.TemporaryDirectory() as d:
   root=Path(d);p=root/'raw/yeast_random/synthetic.csv.gz';p.parent.mkdir(parents=True)
   with gzip.open(p,'wt') as f:f.write('UTR,growth_rate\nA,1\nA,1\nC,2\nC,3\nN,1\nG,nan\n')
   a={'source_id':'synthetic','filename':p.name,'bytes':p.stat().st_size,'sha256':digest(p)};cfg={'task_id':'synthetic','task_uid':'synthetic','label_unit':'growth','scientific_admission_status':'CANDIDATE_ONLY'}
   r=growth_qc(root,'yeast_random',cfg,{'assets':[a]});self.assertEqual(r['candidate_unique'],1);self.assertEqual(r['rejected_source_rows'],4)
class ConfigNegativeTests(unittest.TestCase):
 def config(self):return js(ROOT/'experiments/yeast_random/experiment.yaml')
 def test_wrong_role(self):
  cfg=self.config();cfg['role']='MRL'
  with self.assertRaises(Blocked):validate_config(cfg)
 def test_wrong_publication(self):
  cfg=self.config();cfg['public_release_authorization']='AUTHORIZED'
  with self.assertRaises(Blocked):validate_config(cfg)
 def test_wrong_seed(self):
  cfg=self.config();cfg['split_protocol']['seed']=43
  with self.assertRaises(Blocked):validate_config(cfg)
 def test_wrong_label_unit(self):
  cfg=self.config();cfg['label_unit']='zscore'
  with self.assertRaises(Blocked):validate_config(cfg)
if __name__=='__main__':unittest.main()
