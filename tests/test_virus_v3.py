"""Synthetic mutation workflow checks; no private read or sequence data needed."""
import ast, contextlib, gzip, hashlib, importlib.util, io, json
from pathlib import Path
import subprocess, sys, tempfile, unittest
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1];HERE=ROOT/'integrations/virus197_raw_v3'
spec=importlib.util.spec_from_file_location('virus_replay',HERE/'replay.py');replay=importlib.util.module_from_spec(spec);spec.loader.exec_module(replay)


def toy(path):
    counts=np.array([[10,20,30,40,40,30,20,10],[30,20,10,20,10,20,30,40]])
    df=pd.DataFrame(counts,columns=replay.SAMPLES)
    df.insert(0,'3UTR_seq',['ACGTACGT','TTTTCCCC']);df.insert(0,'variant_id',['a','b'])
    df.to_csv(path,sep='\t',index=False)
    return df,counts


class VirusV3Tests(unittest.TestCase):
    def test_sources_compile_and_match_hashes(self):
        rows=json.loads((HERE/'source_manifest.json').read_text())['files']
        for row in rows:
            p=HERE/row['file'];self.assertEqual(hashlib.sha256(p.read_bytes()).hexdigest(),row['organized_sha256'])
            if p.suffix=='.py':
                compile(p.read_text(),p.name,'exec')
                if sys.version_info[:2]==(3,10):self.assertEqual(hashlib.sha256(ast.dump(ast.parse(p.read_text()),include_attributes=False).encode()).hexdigest(),row['ast_sha256_python310'])
        self.assertEqual(sum(r['source_encoding']=='gb18030' for r in rows),2)

    def test_shell_syntax(self):
        for p in (HERE/'scripts').glob('*.sh'):subprocess.run(['bash','-n',str(p)],check=True,capture_output=True)

    def test_pair_renaming_sync(self):
        m=replay.load_script('01_rename_fastq.py')
        with tempfile.TemporaryDirectory() as t:
            r=Path(t);(r/'out').mkdir()
            for read in ['r1','r2']:(r/f'toy.{read}.fq').write_text('@old\nACGT\n+\nIIII\n')
            with contextlib.redirect_stdout(io.StringIO()):m.rename_one_sample('toy',str(r),str(r/'out'))
            headers=[]
            for read in ['r1','r2']:
                with gzip.open(r/'out'/f'toy.{read}.fastq.gz','rt') as f:headers.append(f.readline())
            self.assertEqual(headers,['@1\n','@1\n'])

    def test_truncated_fastq_rejected(self):
        m=replay.load_script('01_rename_fastq.py')
        with self.assertRaises(ValueError):m.read_fastq_record(io.StringIO('@x\nACGT\n+\n'))

    def test_reference_flanks_and_composite_id(self):
        m=replay.load_script('03_build_reference_from_oneline_fa.py')
        self.assertEqual(m.extract_insert_seq('AAAACGTTTT','AAA','TTT'),('ACGT',True,True))
        with self.assertRaises(ValueError):m.extract_insert_seq('ACGT','AAA','TTT')
        self.assertEqual(m.make_unique_variant_id({'variant_id':'x','accession':'NC_1','coord_range':'1,197'}),'x__NC_1__1-197')

    def test_rest_umi_effective_length_filter(self):
        m=replay.load_script('04_add_umi_to_read_name.py')
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'rest.txt';p.write_text('A'*8+' 1\n'+'C'*9+' 2\n'+'G'*13+' 3\n'+'T'*14+' 4\n')
            found,total,kept=m.parse_rest_file(p,'toy',10,12,1)
            self.assertEqual(set(found),{2,3});self.assertEqual((total,kept),(4,2))

    def test_exact_and_graph_counts_not_interchangeable(self):
        slow=replay.load_script('06_umi_dedup_count.py');fast=replay.load_script('06_umi_dedup_count_fast.py')
        with tempfile.TemporaryDirectory() as t:
            r=Path(t);beds=r/'beds';beds.mkdir()
            with gzip.open(beds/'toy.filtered.bedpe.gz','wt') as f:
                for i,umi in enumerate(['AAAAAAAAA','AAAAAAAAA','AAAAAAAAC']):f.write(f'v\t0\t10\tv\t0\t10\t{i}_{umi}\t60\t+\t-\n')
            for name,m in [('slow',slow),('fast',fast)]:
                m.BED_DIR=beds;m.OUT_DIR=r/name;m.QC_DIR=r/(name+'_qc')
                with contextlib.redirect_stdout(io.StringIO()):m.process_one_sample('toy')
            a=pd.read_csv(r/'slow/toy.txt',sep='\t');b=pd.read_csv(r/'fast/toy.txt',sep='\t')
            self.assertEqual(a['umi_count_exact'].iloc[0],2);self.assertEqual(b['umi_count_exact'].iloc[0],2)
            self.assertEqual(a['umi_count_corrected'].iloc[0],1);self.assertNotIn('umi_count_corrected',b)

    def test_merge_outer_union_zero_filling(self):
        with tempfile.TemporaryDirectory() as t:
            r=Path(t);counts=r/'counts';counts.mkdir();ref=r/'ref.fa';ref.write_text('>a\nACGT\n>b\nTTTT\n')
            for i,s in enumerate(replay.SAMPLES):pd.DataFrame({'variant_id':['a'] if i==0 else ['b'],'umi_count_exact':[i+1]}).to_csv(counts/f'{s}.txt',sep='\t',index=False)
            with contextlib.redirect_stdout(io.StringIO()):out=replay.merge(counts,ref,r/'out')
            df=pd.read_csv(out,sep='\t').set_index('variant_id')
            self.assertEqual(set(df.index),{'a','b'});self.assertEqual(df.loc['b','0h_1'],0);self.assertEqual(df.loc['a','36h_4'],0)

    def test_score_cli_and_original_formula(self):
        with tempfile.TemporaryDirectory() as t:
            r=Path(t);p=r/'in.tsv';_,a=toy(p)
            run=subprocess.run([sys.executable,str(HERE/'replay.py'),'score','--input',str(p),'--output',str(r/'out')],capture_output=True,text=True)
            self.assertEqual(run.returncode,0,run.stderr)
            df=pd.read_csv(r/'out/final_3utr_stability_matrix.tsv',sep='\t');cpm=a/a.sum(axis=0)*1e6
            expected=np.log2((cpm[:,4:].mean(axis=1)+1)/(cpm[:,:4].mean(axis=1)+1))
            np.testing.assert_allclose(df['stability_score_36h_vs_0h'],expected,rtol=0,atol=1e-12)

    def test_invalid_input_fails_before_output(self):
        with tempfile.TemporaryDirectory() as t:
            r=Path(t);p=r/'input.tsv';base,_=toy(p)
            for which in ['negative','missing','duplicate','zero_depth','nonfinite']:
                df=base.copy()
                if which=='negative':df.loc[0,'0h_1']=-1
                if which=='missing':df=df.drop(columns=['36h_1'])
                if which=='duplicate':df.loc[1,'variant_id']='a'
                if which=='zero_depth':df['0h_1']=0
                if which=='nonfinite':df['0h_1']=df['0h_1'].astype(float);df.loc[0,'0h_1']=np.inf
                df.to_csv(p,sep='\t',index=False)
                with self.assertRaises((ValueError,TypeError)):replay.score(p,r/'out')
                self.assertFalse((r/'out').exists())

    def test_existing_output_is_never_overwritten(self):
        with tempfile.TemporaryDirectory() as t:
            r=Path(t);p=r/'in.tsv';toy(p);out=r/'out';out.mkdir();marker=out/'keep.txt';marker.write_text('untouched')
            with self.assertRaises(FileExistsError):replay.score(p,out)
            self.assertEqual(marker.read_text(),'untouched')

    def test_synthetic_demo_without_reads_or_aligners(self):
        with tempfile.TemporaryDirectory() as t:
            out=Path(t)/'new';p=subprocess.run([sys.executable,str(HERE/'demo.py'),'--output',str(out)],capture_output=True,text=True)
            self.assertEqual(p.returncode,0,p.stderr)
            r=json.loads((out/'demo_report.json').read_text());self.assertEqual(r['status'],'PASS');self.assertFalse(r['full_FASTQ_replay']);self.assertFalse(r['biological_prediction_claim'])
