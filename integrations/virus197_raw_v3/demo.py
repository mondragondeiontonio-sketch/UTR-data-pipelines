"""Small synthetic count demo; not a sequencing replay or biological validation."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from replay import SAMPLES, merge, score


def run(output):
    out = Path(output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    counts = out / 'synthetic_counts'; counts.mkdir()
    reference = out / 'synthetic_reference.fa'
    reference.write_text('>toy_A\nACGTACGTACGT\n>toy_B\nTTTTCCCCAAAA\n>toy_C\nGGGGAAAATTTT\n')
    values = np.array([[10,20,30,40,40,30,20,10], [30,20,10,20,10,20,30,40], [20,20,20,20,20,20,20,20]])
    for i, sample in enumerate(SAMPLES):
        pd.DataFrame({'variant_id':['toy_A','toy_B','toy_C'], 'umi_count_exact':values[:,i]}).to_csv(counts / f'{sample}.txt', sep='\t', index=False)
    merged = merge(counts, reference, out / 'merge')
    final = score(merged, out / 'score')
    df = pd.read_csv(final, sep='\t')
    cpm = values / values.sum(axis=0) * 1e6
    expected = np.log2((cpm[:,4:].mean(axis=1)+1)/(cpm[:,:4].mean(axis=1)+1))
    error = float(np.max(np.abs(df['stability_score_36h_vs_0h']-expected)))
    assert error < 1e-12
    report = {'status':'PASS','synthetic_variants':3,'samples':8,'label_max_abs_error':error,'biological_prediction_claim':False,'full_FASTQ_replay':False}
    (out / 'demo_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report))
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__); p.add_argument('--output', required=True)
    run(p.parse_args().output)
