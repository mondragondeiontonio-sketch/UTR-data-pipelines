import importlib.util,sys,unittest
from pathlib import Path
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from runtime.core import Blocked,H
spec=importlib.util.spec_from_file_location('david_qc',ROOT/'experiments/david/qc.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
class DavidTests(unittest.TestCase):
 def derive(self,rs):return mod.derive(rs,{'task_id':'synthetic','task_uid':'synthetic','cell':'synthetic'},{'source_id':'synthetic','sha256':'0'*64},{'label_unit':'dimensionless'})
 def test_native_not_gc_adjusted(self):
  rows,rej,count=self.derive([{'seq':'ACGU','ratios_T4T0':'0.25','ratios_T4T0_GC_resid':'0.9','ids':'synthetic'}]);self.assertEqual(rows[0]['label'],'0.25');self.assertEqual(rows[0]['sequence'],'ACGT')
 def test_missing_label_rejected(self):
  rows,rej,count=self.derive([{'seq':'ACGT','ratios_T4T0':'nan','ids':'synthetic'}]);self.assertEqual(len(rows),0);self.assertEqual(len(rej),1)
 def test_no_tuned_outlier_removal(self):
  rows,rej,count=self.derive([{'seq':'A','ratios_T4T0':'0'},{'seq':'C','ratios_T4T0':'1'}]);self.assertEqual(len(rows),2)
 def test_within_context_duplicate_AM(self):
  rows,rej,count=self.derive([{'seq':'A','ratios_T4T0':'0.1'},{'seq':'A','ratios_T4T0':'0.3'}]);self.assertAlmostEqual(float(rows[0]['label']),0.2);self.assertEqual(rows[0]['source_row_ids'],'1;2')
 def test_out_of_domain_not_silently_dropped(self):
  with self.assertRaises(Blocked):self.derive([{'seq':'A','ratios_T4T0':'1.1'}])
if __name__=='__main__':unittest.main()
