"""Behavioral checks for merged-library identity, protection and label-independent folds."""
import importlib.util
import unittest
from pathlib import Path

path = Path(__file__).resolve().parents[1] / 'integrations/sample_varying_merged/run.py'
spec = importlib.util.spec_from_file_location('sample_merged', path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class MergedSampleTests(unittest.TestCase):
    def fixture(self):
        rows = []
        inherited = {'human': {}, 'random': {}}
        for subset in inherited:
            for i in range(10):
                h = module.H(subset + str(i))
                row = dict(task_uid='merged', sample_uid=module.H('m' + h),
                           sequence_sha256=h, subset=subset, label=str(i))
                rows.append(row)
                inherited[subset][h] = dict(outer_fold=str(i), partition_role='IID_CV_ELIGIBLE')
        h = module.H('protected')
        rows.append(dict(task_uid='merged', sample_uid=module.H('m' + h),
                         sequence_sha256=h, subset='human', label='123'))
        inherited['human'][h] = dict(outer_fold='', partition_role='PROTECTED_HISTORICAL_LOCKBOX')
        return rows, inherited

    def test_target_changes_cannot_change_folds(self):
        rows, inherited = self.fixture()
        before, _ = module.allocate(rows, inherited)
        for row in rows:
            row['label'] = 'nan'
        after, _ = module.allocate(list(reversed(rows)), inherited)
        key = lambda r: r['sequence_sha256']
        self.assertEqual(sorted(before, key=key), sorted(after, key=key))

    def test_protected_identity_keeps_blank_fold(self):
        rows, inherited = self.fixture()
        result, counts = module.allocate(rows, inherited)
        protected = [r for r in result if r['partition_role'] == 'PROTECTED_HISTORICAL_LOCKBOX']
        self.assertEqual(len(protected), 1)
        self.assertEqual(protected[0]['outer_fold'], '')
        self.assertEqual(counts['human'][''], 1)

    def test_missing_identity_blocks_instead_of_filtering(self):
        rows, inherited = self.fixture()
        with self.assertRaises(ValueError):
            module.allocate(rows[:-1], inherited)

    def test_same_identity_cannot_be_duplicated(self):
        rows, inherited = self.fixture()
        with self.assertRaises(ValueError):
            module.allocate(rows + [rows[0]], inherited)


if __name__ == '__main__':
    unittest.main()
