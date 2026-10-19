import unittest,csv,json,hashlib,subprocess,sys,tempfile,importlib.util,ast
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('coverage_scanner',ROOT/'tools/verify_no_private_content.py');scanner=importlib.util.module_from_spec(spec);spec.loader.exec_module(scanner)
class SourceCoverageTests(unittest.TestCase):
 def test_85_uid_unique_and_14_experiments(self):
  with (ROOT/'metadata/code_coverage.csv').open() as f:r=list(csv.DictReader(f))
  self.assertEqual(len(r),85);self.assertEqual(len({x['TASK_UID'] for x in r}),85);self.assertEqual(len({x['experiment'] for x in r}),14)
 def test_all_source_references_have_delivery_or_reason(self):
  with (ROOT/'metadata/legacy_code_index.csv').open() as f:rs=list(csv.DictReader(f))
  for r in rs:
   if r['published_path']:self.assertTrue((ROOT/r['published_path']).is_file())
   else:self.assertIn(r['reason'],['PROTECTED_MIXED_SCOPE_NOT_PUBLISHED','RIGHTS_REVIEW_REQUIRED_REFERENCE_ONLY','PROTECTED_SHARED_REPLAY_REFERENCE_ONLY'])
 def test_source_only_cannot_execute_or_import(self):
  for p in (ROOT/'legacy/permitted_original_code').rglob('*.py'):
   tree=ast.parse(p.read_text());self.assertIsInstance(tree.body[1],ast.Raise);compile(p.read_text(),str(p),'exec')
 def test_unchanged_verified_scientific_implementations(self):
  rows=json.loads((ROOT/'metadata/verified_implementation_hashes.json').read_text())
  for r in rows:self.assertEqual(hashlib.sha256((ROOT/r['path']).read_bytes()).hexdigest(),r['sha256_before'])
 def test_metadata_schema_does_not_allow_scientific_csv(self):
  self.assertFalse(scanner.metadata_csv_allowed('metadata/code_coverage.csv',b'sequence,label\nACGT,1\n'))
  self.assertFalse(scanner.metadata_csv_allowed('seq_label.csv',b'sequence,label\nACGT,1\n'))
 def test_source_only_entry_exits_blocked_without_data_access(self):
  r=subprocess.run([sys.executable,str(ROOT/'tools/source_only_entry.py'),'--experiment','sample','--stage','all'],capture_output=True,text=True)
  self.assertEqual(r.returncode,3);self.assertEqual(json.loads(r.stdout)['public_reconstruction_status'],'PUBLIC_RECONSTRUCTION_BLOCKED')
 def test_protected_package_remains_empty(self):
  self.assertFalse(json.loads((ROOT/'experiments/penta/sources.yaml').read_text())['assets'])
  with (ROOT/'metadata/legacy_code_index.csv').open() as f:self.assertFalse(any(r['experiment']=='penta' for r in csv.DictReader(f)))
