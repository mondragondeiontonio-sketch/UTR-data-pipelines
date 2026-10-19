"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
import csv, gzip, math, collections, json, hashlib
from pathlib import Path
R = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
B = R / 'audit/G3C_admission_20261016'
O = R / 'audit/IID_random10_v1_20261016'
raw = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
out = []
wt = []
for u, kind, rawfn in [('utr_15f4f2685e73ee3b', 'mutation', 'mutation_final_3utr_stability_matrix.tsv'), ('utr_8b56610157c9069b', 'secondary', 'secondary_screen_final_3utr_stability_matrix.tsv')]:
    with gzip.open(B / 'tasks' / u / 'prepared_sequence_label_NOT_ADMITTED.csv.gz', 'rt') as f:
        target = {r['sequence']: r for r in csv.DictReader(f)}
    evidence = collections.defaultdict(list)
    sourceIDs = collections.defaultdict(set)
    cpmerr = 0
    N = 0
    with (raw / rawfn).open() as f:
        for ix, r in enumerate(csv.DictReader(f, delimiter='\t'), 1):
            if r['3UTR_seq'] not in target:
                continue
            mean0 = sum((float(r[f'0h_{j}_cpm']) for j in range(1, 5))) / 4
            mean36 = sum((float(r[f'36h_{j}_cpm']) for j in range(1, 5))) / 4
            y = math.log2((float(r['36h_mean_cpm']) + 1) / (float(r['0h_mean_cpm']) + 1))
            cpmerr = max(cpmerr, abs(mean0 - float(r['0h_mean_cpm'])), abs(mean36 - float(r['36h_mean_cpm'])))
            evidence[r['3UTR_seq']].append((ix, y, r.get('variant_id', '')))
            N += 1
            if kind == 'mutation' and '_WT_' in r['variant_id']:
                wt.append(dict(variant_id=r['variant_id'], sequence_sha256=hashlib.sha256(r['3UTR_seq'].encode()).hexdigest(), sequence=r['3UTR_seq'], raw_row=ix, y_raw=y))
    localroot = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
    lp = localroot / ('virus_197_mutation.tsv' if kind == 'mutation' else 'virus_197_secondaty_screen.tsv')
    local = collections.defaultdict(list)
    with lp.open() as f:
        for rr in csv.DictReader(f, delimiter='\t'):
            local[rr['3UTR_seq']].append(float(rr['stability_score_36h_vs_0h']))
    err = 0
    sourceerr = 0
    for s, r in target.items():
        yy = sum(local[s]) / len(local[s])
        err = max(err, abs(yy - float(r['y_raw'])))
        for value in local[s]:
            sourceerr = max(sourceerr, min((abs(value - e[1]) for e in evidence[s])))
    assert err < 1e-14 and sourceerr < 2e-09
    out.append(dict(dataset=kind, task_uid=u, N_unique=len(target), N_source_sequence_matches=N, all_source_sequences_found=len(evidence) == len(target), local_duplicate_AM_replay_error=err, max_CPM_ratio_label_replay_error=sourceerr, mean_CPM_rounding_residual=cpmerr, WT_subtraction_used_in_selected_label=False, rank_or_zscore_used=False, normalization='Fixed upstream sample/library CPM denominators; mean4CPM and log2(+1 ratio). Denominators can include held-out sequence counts: assay-level measurement coupling, not train-fitted label standardization.', crossfold_scaler_fitted=False))
with gzip.open(B / 'tasks/utr_8b56610157c9069b/prepared_sequence_label_NOT_ADMITTED.csv.gz', 'rt') as f:
    ss = {r['sequence'] for r in csv.DictReader(f)}
for r in wt:
    r['exact_input_present_in_secondary'] = r['sequence'] in ss
    r.pop('sequence')
(O / 'VIRUS_LABEL_NORMALIZATION_AUDIT.json').write_text(json.dumps(out, indent=2))
with (O / 'VIRUS_WT_AUDIT.csv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(wt[0]))
    w.writeheader()
    w.writerows(wt)
print(json.dumps(out, indent=2))
print('WT', wt)
