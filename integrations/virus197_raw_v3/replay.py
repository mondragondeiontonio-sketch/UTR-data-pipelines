"""Isolated mutation count replay; only I/O globals of archived scripts are changed."""
import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SAMPLES = [f'{h}_{i}' for h in ['0h', '36h'] for i in range(1, 5)]


def load_script(name):
    spec = importlib.util.spec_from_file_location('virus_v3_' + name[:2], HERE / 'scripts' / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def require_counts(df, columns):
    missing = [c for c in columns if c not in df]
    if missing:
        raise ValueError(f'Missing count columns: {missing}')
    values = df[columns].apply(pd.to_numeric, errors='raise').to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError('Counts must be finite and nonnegative; no legacy coercion is performed')
    if (values.sum(axis=0) <= 0).any():
        raise ValueError('Every requested sample must have positive total depth')


def require_ids(df):
    if 'variant_id' not in df or df['variant_id'].isna().any() or df['variant_id'].duplicated().any():
        raise ValueError('Nonmissing unique mutation variant_id values are required')


def output_directory(path):
    path = Path(path).resolve()
    path.mkdir(parents=True, exist_ok=False)
    return path


def merge(counts_dir, reference, output):
    """Replay the original exact-UMI outer merge in a new output directory."""
    counts_dir, reference = Path(counts_dir).resolve(), Path(reference).resolve()
    module = load_script('07_merge_sample_counts.py')
    ref_ids = []
    with reference.open() as handle:
        for line in handle:
            if line.startswith('>'):
                ref_ids.append(line[1:].strip())
    if not ref_ids or len(ref_ids) != len(set(ref_ids)):
        raise ValueError('Reference FASTA needs nonempty, unique full headers')
    ref = module.load_fasta(reference)
    for sample in SAMPLES:
        df = pd.read_csv(counts_dir / f'{sample}.txt', sep='\t')
        require_ids(df)
        require_counts(df, ['umi_count_exact'])
        if not set(df['variant_id']).issubset(ref) or any(not ref[x] for x in df['variant_id']):
            raise ValueError('Every counted variant needs a nonempty reference sequence')
    out = output_directory(output)
    module.COUNT_DIR, module.REF_FA, module.OUT_TSV = counts_dir, reference, out / 'merged_umi_matrix.tsv'
    module.main()
    return module.OUT_TSV


def score(input_path, output):
    """Replay the original 36 h/0 h CPM formula; no IVT or benchmark QC is added."""
    input_path = Path(input_path).resolve()
    df = pd.read_csv(input_path, sep='\t')
    require_ids(df)
    require_counts(df, SAMPLES)
    if '3UTR_seq' not in df or df['3UTR_seq'].isna().any() or (df['3UTR_seq'].str.len() == 0).any():
        raise ValueError('Every variant needs its supplied reference sequence')
    out = output_directory(output)
    module = load_script('08_compute_stability_score.py')
    module.INPUT_TSV, module.RESULT_DIR = input_path, out
    module.OUTPUT_TSV = out / 'final_3utr_stability_matrix.tsv'
    module.DEPTH_TSV = out / '08_sample_depth_summary.tsv'
    module.main()
    return module.OUTPUT_TSV


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='stage', required=True)
    p = sub.add_parser('merge'); p.add_argument('--counts-dir', required=True); p.add_argument('--reference', required=True); p.add_argument('--output', required=True)
    p = sub.add_parser('score'); p.add_argument('--input', required=True); p.add_argument('--output', required=True)
    args = parser.parse_args()
    result = merge(args.counts_dir, args.reference, args.output) if args.stage == 'merge' else score(args.input, args.output)
    print(json.dumps({'status': 'COMPLETE_MUTATION_COUNT_REPLAY', 'output': str(result)}))


if __name__ == '__main__':
    main()
