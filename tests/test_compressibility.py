"""Synthetic coding tests and frozen-result audits; no real input data is needed."""
import ast
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import numpy as np
from analysis.compressibility import core
from analysis.compressibility.compute import FOLDS, capacities, load_input, make_data, plan, prepare, score_data
from analysis.compressibility.catalog import build_matrix, load_characteristics, read_rows

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/'analysis/compressibility'


def sequences(n=10,repeat=3):
    return [''.join(x)*repeat for x in itertools.islice(itertools.product('ACGU',repeat=6),n)]


class CompressibilityTests(unittest.TestCase):
    def test_five_frozen_kernel_fingerprints(self):
        expected=json.loads((HERE/'contract.json').read_text())['source_function_ast_sha256']
        nodes={n.name:n for n in ast.parse((HERE/'core.py').read_text()).body if isinstance(n,ast.FunctionDef)}
        self.assertEqual(len(expected),5)
        for name,digest in expected.items():
            self.assertEqual(hashlib.sha256(ast.dump(nodes[name],include_attributes=False).encode()).hexdigest(),digest,name)

    def test_complete_uniform_alphabet_and_deterministic_ties(self):
        counts=np.zeros(4096,dtype=np.int64);a=core.huffman_lengths(counts);b=core.huffman_lengths(counts)
        np.testing.assert_array_equal(a,b);self.assertTrue(np.all(a==12))
        self.assertEqual(float(np.sum(2.0**(-a))),1.0)
        self.assertEqual(core.sequence_metrics(np.asarray([0,1,4095]),a),(2.0,1.0))

    def test_skew_and_heldout_expansion_are_not_clipped(self):
        counts=np.zeros(4096,dtype=np.int64);counts[0]=100000;lengths=core.huffman_lengths(counts)
        self.assertEqual(lengths[0],1)
        rare=int(np.argmax(lengths));self.assertGreater(lengths[rare],12)
        self.assertGreater(core.sequence_metrics(np.asarray([rare]),lengths)[1],1)
        for args in [(np.zeros(2),1),(np.full(4096,-1),1),(np.zeros(4096),0)]:
            with self.assertRaises(ValueError):core.huffman_lengths(*args)

    def test_5prime_nonoverlap_base4_and_discarded_tail(self):
        data=make_data([s+'U' for s in sequences(repeat=1)],list(range(10)))
        tokens,nt=core.tokenize(data['codes'],data['lengths'])
        np.testing.assert_array_equal(nt,np.ones(10,dtype=int))
        np.testing.assert_array_equal(tokens[:,0],np.arange(10))
        self.assertEqual(core.sequence_metrics(np.asarray([],dtype=int),np.ones(4096)),(None,None))

    def test_exact_group_identity_and_ten_original_folds(self):
        with self.assertRaises(ValueError):make_data(sequences(3),[0,3,7])
        seq=sequences();seq[1]=seq[0]
        with self.assertRaises(ValueError):make_data(seq,list(range(10)))
        data=make_data(sequences()+['AAAAAAT'],list(range(10))+[0])
        self.assertEqual(len(data['outer']),11)

    def test_unique_training_sequences_and_budget_no_replacement(self):
        data=make_data(sequences()+[sequences()[1]],list(range(10))+[1])
        train=core.unique_train(data,0);self.assertEqual(len(train),9)
        tok,nt=core.tokenize(data['codes'],data['lengths']);count,n=core.fit_counts(tok,nt,train,10,20261021)
        self.assertEqual(int(count.sum()),10);self.assertGreater(n,0)
        again=core.fit_counts(tok,nt,train,10,20261021)[0];np.testing.assert_array_equal(count,again)
        with self.assertRaises(ValueError):core.fit_counts(tok,nt,train,1000,20261021)

    def test_fixed_heldout_fold_aggregation_and_missing_not_zero(self):
        data=make_data(sequences(),list(range(10)));summary,folds=score_data(data,'toy','synthetic',20)
        self.assertEqual([r['fold'] for r in folds],[0,3,7]);self.assertEqual(summary['status'],'COMPLETE')
        self.assertEqual([r['compression_seed'] for r in folds],[20261021,20261024,20261028])
        values=[r['compression_bits_per_nt'] for r in folds]
        self.assertAlmostEqual(summary['compression_bits_per_nt'],float(np.mean(values)))
        self.assertAlmostEqual(summary['fold_variability'],float(np.std(values,ddof=1)))
        seq=sequences();seq[0]='ACG'
        summary,folds=score_data(make_data(seq,list(range(10))),'toy','synthetic',1)
        self.assertIsNone(folds[0]['compression_bits_per_nt']);self.assertEqual(folds[0]['test_sequences_short'],1)
        self.assertIsNone(summary['compression_bits_per_nt']);self.assertEqual(summary['status'],'UNDEFINED_METRIC')

    def test_no_label_dependency_or_new_split_in_prepare(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);seq=sequences()
            for k in range(10):
                with gzip.open(root/f'fold_{k}.csv.gz','wt',newline='') as f:
                    w=csv.writer(f);w.writerow(['sequence','raw_label','zscore_label','set','fold'])
                    for i,s in enumerate(seq):w.writerow([s,100000*i-123,-999,'test' if i==k else 'train',k])
            out=root/'prepared.csv.gz';self.assertEqual(prepare(root,out),10)
            got=load_input(out);np.testing.assert_array_equal(got['outer'],np.arange(10))
            with gzip.open(out,'rt') as f:self.assertEqual(next(csv.reader(f)),['sequence','outer_fold'])
            a=root/'one.csv';b=root/'two.csv'
            for path,multiplier in [(a,1),(b,-100000)]:
                with path.open('w',newline='') as f:
                    w=csv.writer(f);w.writerow(['sequence','outer_fold','raw_label']);w.writerows((s,i,i*multiplier) for i,s in enumerate(seq))
            self.assertEqual(score_data(load_input(a),'toy','x',5),score_data(load_input(b),'toy','x',5))

    def test_category_budget_minimum_and_cli_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);items=[]
            for name,repeat in [('a',2),('b',3)]:
                p=root/(name+'.csv')
                with p.open('w',newline='') as f:
                    w=csv.writer(f);w.writerow(['sequence','outer_fold']);w.writerows(zip(sequences(repeat=repeat),range(10)))
                items.append({'dataset_uid':name,'category':'synthetic','input':p.name})
            m=root/'inputs.json';m.write_text(json.dumps(items));budget=plan(m);self.assertEqual(budget['budgets']['synthetic'],18)
            b=root/'budget.json';b.write_text(json.dumps(budget))
            p=subprocess.run([sys.executable,'-m','analysis.compressibility.compute','score','--input',str(root/'a.csv'),'--dataset-uid','a','--category','synthetic','--budgets',str(b),'--output',str(root/'score')],cwd=ROOT,capture_output=True,text=True,timeout=30)
            self.assertEqual(p.returncode,0,p.stdout+p.stderr);self.assertEqual(json.loads(p.stdout)['status'],'COMPLETE')
            self.assertEqual({x.name for x in (root/'score').iterdir()},{'summary.json','folds.csv'})

    def test_all_published_aggregates_and_cohort_flags(self):
        summary=read_rows(HERE/'results/pilot_summary.csv');folds=read_rows(HERE/'results/pilot_folds.csv');maps=read_rows(HERE/'results/pilot_tasks.csv')
        self.assertEqual((len(summary),len(folds),len(maps)),(81,243,81));self.assertFalse(any(r['family']=='com' for r in maps))
        for row in summary:
            ff=[r for r in folds if r['dataset_uid']==row['dataset_uid']];values=[float(r['compression_bits_per_nt']) for r in ff]
            self.assertEqual({int(r['fold']) for r in ff},set(FOLDS))
            self.assertAlmostEqual(float(row['compression_bits_per_nt']),float(np.mean(values)),places=12)
            self.assertAlmostEqual(float(row['compression_ratio']),float(row['compression_bits_per_nt'])/2,places=12)
            self.assertAlmostEqual(float(row['fold_variability']),float(np.std(values,ddof=1)),places=12)
        matrix,_=build_matrix(ROOT);loaded=load_characteristics(ROOT);self.assertEqual(len(loaded),87)
        self.assertEqual(sum(r['cohort_status']=='PILOT_CV_COUNT_DIFFERS' for r in matrix),18)
        self.assertEqual(sum(r['cohort_status']=='PILOT_CV_COUNT_MATCH_ONLY' for r in matrix),63)
        pending=[r for r in matrix if r['task_scope']=='supplementary_view'];self.assertEqual(len(pending),6)
        self.assertTrue(all(not r['pilot_compression_ratio'] and r['learnability_value']=='' for r in pending))
        self.assertTrue(all(r['learnability_status']=='NOT_PUBLISHED' for r in matrix))

    def test_readmes_current_and_original_columns_preserved(self):
        for language in ['en','zh']:
            cmd=[sys.executable,'tools/render_dataset_catalog.py','--check']
            if language=='zh':cmd+=['--lang','zh']
            p=subprocess.run(cmd,cwd=ROOT,capture_output=True,text=True)
            self.assertEqual(p.returncode,0,p.stdout+p.stderr)
            text=(ROOT/('README_ZH.md' if language=='zh' else 'README.md')).read_text()
            self.assertIn('N_pilot',text);self.assertIn('243',text);self.assertIn('18',text)


class ExportBoundaryTests(unittest.TestCase):
    def test_only_explicit_aggregate_schemas_are_allowed(self):
        from tools.verify_no_private_content import metadata_csv_allowed, scan
        for path in (HERE/'results').glob('*.csv'):
            self.assertTrue(metadata_csv_allowed(path.relative_to(ROOT).as_posix(),path.read_bytes()))
            self.assertFalse(metadata_csv_allowed(path.relative_to(ROOT).as_posix(),b'sequence,raw_label\nACGU,1\n'))
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp)/'unknown.csv').write_text('sequence,raw_label\nACGU,1\n')
            self.assertTrue(any(x['finding']=='NON_CODE_ASSET' for x in scan(tmp)['findings']))

    def test_github_credential_families_blocked(self):
        from tools.verify_no_private_content import scan
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'note.txt'
            for prefix in ['gh'+'p_', 'gh'+'o_', 'gh'+'u_', 'gh'+'s_', 'gh'+'r_', 'github_'+'pat_']:
                path.write_text(prefix+'A'*40)
                self.assertTrue(any(x['finding']=='secret' for x in scan(tmp)['findings']),prefix)
