"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
import csv, collections, json, hashlib, math
from pathlib import Path
out = Path('outputs/exact_utr_admission_20261016')
out.mkdir(exist_ok=True)
root = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
local = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
reports = []
maps = []
for key, fn, rawfn in [('mutation', 'virus_197_mutation.tsv', 'mutation_final_3utr_stability_matrix.tsv'), ('secondary', 'virus_197_secondaty_screen.tsv', 'secondary_screen_final_3utr_stability_matrix.tsv')]:
    small = list(csv.DictReader(open(local / fn), delimiter='\t'))
    target = collections.defaultdict(list)
    for ix, r in enumerate(small, 1):
        target[r['3UTR_seq']].append((ix, r))
    matched = collections.defaultdict(list)
    with open(root / rawfn) as f:
        for ix, r in enumerate(csv.DictReader(f, delimiter='\t'), 1):
            s = r['3UTR_seq']
            if s not in target:
                continue
            y = math.log2((float(r['36h_mean_cpm']) + 1) / (float(r['0h_mean_cpm']) + 1))
            matched[s].append((ix, r, y))
    errors = []
    genes = set()
    mins = []
    validcounts = True
    for s, items in target.items():
        for ix, r in items:
            candidates = matched[s]
            err = min((abs(float(r['stability_score_36h_vs_0h']) - x[2]) for x in candidates))
            errors.append(err)
            rr = min(candidates, key=lambda x: abs(float(r['stability_score_36h_vs_0h']) - x[2]))
            src = rr[1]
            vid = src['variant_id']
            gene = vid.split('__')[1] if '__' in vid else vid.split('_')[0]
            genes.add(gene)
            counts = [float(src[f'{t}h_{j}']) for t in [0, 36] for j in [1, 2, 3, 4]]
            mins.append(min(counts))
            maps.append(dict(dataset=key, local_row=ix, raw_row=rr[0], variant_id=vid, ancestry_group=gene, sequence_sha256=hashlib.sha256(s.encode()).hexdigest(), label_abs_error=err, min_replicate_count=min(counts), raw_matches=len(candidates)))
    reports.append(dict(dataset=key, N=len(small), N_unique=len(target), N_matched=sum((len(v) for s, v in target.items() if s in matched)), max_label_replay_error=max(errors), N_ancestry_groups=len(genes), minimum_of8counts=min(mins), N_all8counts_ge50=sum((x >= 50 for x in mins)), ancestry_groups=sorted(genes)))
print(json.dumps(reports, indent=2))
(out / 'VIRUS_RAW_RECONCILIATION.json').write_text(json.dumps(reports, indent=2))
with open(out / 'VIRUS_SOURCE_ROW_MAP.csv', 'w') as f:
    w = csv.DictWriter(f, fieldnames=list(maps[0]))
    w.writeheader()
    w.writerows(maps)
