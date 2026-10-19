import importlib.util,sys,unittest,math,tempfile,json,zipfile,io
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from runtime.core import *
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
fm=load('fit_c2',ROOT/'experiments/rabani/fit.py');q=load('qc_c2',ROOT/'experiments/rabani/qc.py')
class C2Tests(unittest.TestCase):
 def protocol(self):return js(ROOT/'experiments/rabani/experiment.yaml')['fit_protocol']
 def test_exact_early_half_life_unit(self):
  t=[1,2,3,4,6,8];r=fm.fit_curve(t,[10-x/2 for x in t],'embryo',self.protocol());self.assertTrue(r['qc_pass']);self.assertAlmostEqual(r['half_life_final'],2,places=12)
 def test_positive_slope_rejected(self):self.assertFalse(fm.fit_curve([1,4,7],[1,2,3],'oocyte',self.protocol())['qc_pass'])
 def test_missing_timepoints_fail(self):self.assertFalse(fm.fit_curve([1,4,7],[1,float('nan'),float('nan')],'oocyte',self.protocol())['qc_pass'])
 def test_nonfinite_numerical_fail(self):self.assertFalse(fm.fit_curve([1,4,7],[1,float('inf'),2],'oocyte',self.protocol())['fit_converged'])
 def test_impossible_half_life_rejected(self):self.assertFalse(fm.fit_curve([1,4,7],[10,10-3/1000,10-6/1000],'oocyte',self.protocol())['qc_pass'])
 def test_Aplus_confusion_rejected(self):
  c=js(ROOT/'experiments/rabani/experiment.yaml');c['condition']='40A/A+'
  with self.assertRaises(Blocked):validate_config(c)
 def test_invalid_timepoint(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'curve.gz'
   with gzip.open(p,'wt') as f:f.write('id\tbadtime\nS\t1\n')
   with self.assertRaises(Blocked):q.curves(p)
 def test_median_duplicate_timepoints(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'curve.gz'
   with gzip.open(p,'wt') as f:f.write('id\t1h\t1h.1\t4h\nS\t1\t3\t-2\n')
   t,g,r,scale=q.curves(p);self.assertEqual(r[0][2],[2,-2]);self.assertEqual(scale,'log2')
 def test_wrong_David_version(self):
  c=js(ROOT/'experiments/david/experiment.yaml');c['dataset_version']='UNAPPROVED'
  with self.assertRaises(Blocked):validate_config(c)
 def test_sequence_headerless_mapping(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'map.gz'
   with gzip.open(p,'wt') as f:f.write('EMPTY\t\nS\t'+'A'*176+'\n')
   seq,rej=q.sequences(p,self.protocol());self.assertEqual(seq['S'][0],'A'*110);self.assertEqual(len(rej),1)
if __name__=='__main__':unittest.main()

class ArchiveC2Tests(unittest.TestCase):
 def test_nested_archive_secret_scanned(self):
  scanner=load('scan_c2',ROOT/'tools/verify_no_private_content.py')
  with tempfile.TemporaryDirectory() as d:
   nested=io.BytesIO()
   with zipfile.ZipFile(nested,'w') as z:z.writestr('note.txt','gh'+'p_'+'A'*25)
   p=Path(d)/'package.zip'
   with zipfile.ZipFile(p,'w') as z:z.writestr('nested.zip',nested.getvalue())
   result=scanner.scan(p);self.assertTrue(any(r['finding']=='secret' and '!' in r['path'] for r in result['findings']))
 def test_nested_archive_escape_rejected(self):
  scanner=load('scan_c2_escape',ROOT/'tools/verify_no_private_content.py')
  with tempfile.TemporaryDirectory() as d:
   nested=io.BytesIO()
   with zipfile.ZipFile(nested,'w') as z:z.writestr('../escape.txt','test')
   p=Path(d)/'package.zip'
   with zipfile.ZipFile(p,'w') as z:z.writestr('nested.zip',nested.getvalue())
   self.assertTrue(any(r['finding']=='UNSAFE_ARCHIVE_MEMBER' for r in scanner.scan(p)['findings']))


class ReleaseArchiveTests(unittest.TestCase):
 def test_nested_tar_escape(self):
  import tarfile
  scanner=load('release_tar_scan',ROOT/'tools/verify_no_private_content.py')
  with tempfile.TemporaryDirectory() as d:
   nested=io.BytesIO()
   with tarfile.open(fileobj=nested,mode='w') as t:
    item=tarfile.TarInfo('../escape.txt');item.size=4;t.addfile(item,io.BytesIO(b'test'))
   p=Path(d)/'outer.zip'
   with zipfile.ZipFile(p,'w') as z:z.writestr('inner.tar',nested.getvalue())
   self.assertTrue(any(r['finding']=='UNSAFE_ARCHIVE_MEMBER' for r in scanner.scan(p)['findings']))
 def test_git_archive_rejected(self):
  scanner=load('release_git_scan',ROOT/'tools/verify_no_private_content.py')
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)/'outer.zip'
   with zipfile.ZipFile(p,'w') as z:z.writestr('.git/config','test')
   self.assertTrue(any(r['finding']=='GIT_HISTORY_REQUIRES_EXPLICIT_REVIEW' for r in scanner.scan(p)['findings']))
