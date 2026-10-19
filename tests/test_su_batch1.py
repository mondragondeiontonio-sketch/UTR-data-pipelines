import unittest,importlib.util,json,csv,gzip,math,tempfile,copy,hashlib,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('su_batch1',ROOT/'experiments/su/pipeline.py');su=importlib.util.module_from_spec(spec);spec.loader.exec_module(su)
from runtime.core import Blocked
class SuBatch1Tests(unittest.TestCase):
 def config(self):return json.loads((ROOT/'experiments/su/protocol.json').read_text())
 def fixture(self,root,mean=100,hl=10,reported=None,sequence='ACGUACGUACGU'):
  p=root/'raw/su';p.mkdir(parents=True)
  with gzip.open(p/'counts.csv.gz','wt',newline='') as f:
   w=csv.writer(f);w.writerow(['','HS-3U-020-1','HS-3U-020-2','HS-3U-020-3']);w.writerow(['synthetic_construct',mean,mean,mean])
  with (p/'author.csv').open('w',newline='') as f:
   w=csv.writer(f);w.writerow(['seqName','sequence','halfLife','logHalfLife']);w.writerow(['synthetic_construct',sequence,hl,reported if reported is not None else math.log(hl) if hl>0 else 'nan'])
  return [{'source_id':n,'filename':n,'bytes':(p/n).stat().st_size,'sha256':hashlib.sha256((p/n).read_bytes()).hexdigest(),'url':'https://example.invalid/'+n,'access':'PUBLIC_DIRECT'} for n in ['counts.csv.gz','author.csv']]
 def test_inclusive100_gate_and_native_ln_minute(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r);rows,reject,ledger,n=su.derive(r,self.config(),a);self.assertEqual(len(rows),1);self.assertAlmostEqual(float(rows[0]['label']),math.log(10));self.assertEqual(rows[0]['sequence'],'ACGTACGTACGT');self.assertEqual(reject,[])
 def test_below100_rejected_not_whitelist_retained(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r,mean=99.99);rows,reject,_,_=su.derive(r,self.config(),a);self.assertFalse(rows);self.assertIn('LIBRARY_020_MEAN_BELOW_100',reject[0]['reason'])
 def test_nonpositive_native_half_life_rejected(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r,hl=-1);rows,reject,_,_=su.derive(r,self.config(),a);self.assertFalse(rows);self.assertIn('NONPOSITIVE',reject[0]['reason'])
 def test_wrong_author_log_base_fails(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r,reported=math.log2(10))
   with self.assertRaises(Blocked):su.derive(r,self.config(),a)
 def test_invalid_sequence_rejection_ledger(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r,sequence='ACGN');rows,reject,_,_=su.derive(r,self.config(),a);self.assertFalse(rows);self.assertIn('INVALID_CANONICAL_SEQUENCE',reject[0]['reason'])
 def test_negative_or_nonfinite_counts_block(self):
  for value in [-1,float('nan')]:
   with tempfile.TemporaryDirectory() as d:
    r=Path(d);a=self.fixture(r,mean=value)
    with self.assertRaises(Blocked):su.derive(r,self.config(),a)
 def test_corrupt_source_hash_blocks(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r);(r/'raw/su/author.csv').write_text('corrupt')
   with self.assertRaises(Blocked):su.derive(r,self.config(),a)
 def test_missing_source_blocks(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r);(r/'raw/su/author.csv').unlink()
   with self.assertRaises(Blocked):su.derive(r,self.config(),a)
 def test_wrong_condition_version_and_seed_block(self):
  for key,value in [('condition','HEK293T_U3'),('dataset_version','WRONG')]:
   c=self.config();c[key]=value
   with self.assertRaises(Blocked):su.validate_protocol(c)
  c=self.config();c['split']['seed']=43
  with self.assertRaises(Blocked):su.validate_protocol(c)
 def test_duplicate_canonical_sequence_blocks(self):
  with tempfile.TemporaryDirectory() as d:
   r=Path(d);a=self.fixture(r);p=r/'raw/su/author.csv';lines=p.read_text().splitlines();p.write_text('\n'.join(lines+[lines[1]])+'\n');a[1]['bytes']=p.stat().st_size;a[1]['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
   with self.assertRaises(Blocked):su.derive(r,self.config(),a)
 def test_restricted_root_and_symlink_rejected_by_cli(self):
  p=ROOT/'experiments/su/pipeline.py'
  r=subprocess.run([sys.executable,str(p),'--task','F029','--stage','qc','--data-root',str(ROOT)],capture_output=True,text=True);self.assertEqual(r.returncode,3);self.assertIn('BLOCKED_RESTRICTED_PATH',r.stdout)
  with tempfile.TemporaryDirectory() as d:
   base=Path(d);(base/'real').mkdir();(base/'link').symlink_to(base/'real',target_is_directory=True);r=subprocess.run([sys.executable,str(p),'--task','F029','--stage','qc','--data-root',str(base/'link')],capture_output=True,text=True);self.assertEqual(r.returncode,3)
 def test_hek_and_castillo_are_not_fake_passes(self):
  for exp,args in [('su',['--task','F028']),('castillo',[])]:
   r=subprocess.run(['bash',str(ROOT/'experiments'/exp/'run.sh'),'--stage','all',*args],capture_output=True,text=True);self.assertEqual(r.returncode,3);self.assertIn('BLOCKED_',r.stdout)
