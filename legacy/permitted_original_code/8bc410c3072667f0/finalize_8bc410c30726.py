"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
import csv, gzip, json, hashlib, collections, math, shutil, itertools, statistics
from pathlib import Path
W = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
R = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
O = R / 'audit/G3C_admission_20261016'
D = W / 'outputs/exact_utr_admission_20261016'

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()

def read(p):
    p = Path(p)
    with gzip.open(p, 'rt', newline='') if p.suffix == '.gz' else p.open(newline='') as f:
        return list(csv.DictReader(f))

def write(p, rows, fields=None):
    p = Path(p)
    p.parent.mkdir(exist_ok=True, parents=True)
    with gzip.open(p, 'wt', newline='') if p.suffix == '.gz' else p.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]))
        w.writeheader()
        w.writerows(rows)
checks = []

def ck(name, ok, detail=''):
    checks.append(dict(check=name, passed=bool(ok), detail=detail))
    assert ok, (name, detail)
cards = json.loads((O / 'DATASET_CARDS.json').read_text())
stats = []
folds = []
for c in cards:
    data = read(c['data_path'])
    split = read(O / 'tasks' / c['task_uid'] / 'fold_assignment.csv.gz')
    raw = read(c['source_path'])
    source = {x['sequence']: x for x in raw}
    seen = set()
    gene = collections.defaultdict(set)
    good = True
    ys = []
    lengths = []
    gcs = []
    cnt = collections.Counter()
    for x, a in itertools.zip_longest(data, split):
        if not x or not a:
            good = False
            continue
        s = x['sequence']
        h = hashlib.sha256(s.encode()).hexdigest()
        rid = hashlib.sha256((c['task_uid'] + '|' + h).encode()).hexdigest()
        orig = source[s]
        good = good and x['record_id'] == a['record_id'] == rid and (a['canonical_sequence'] == s) and (h == a['sequence_sha256']) and (rid not in seen) and (x['y_raw'] == orig['y_raw'])
        seen.add(rid)
        if 'systematic_name' in x:
            gene[x['systematic_name']].add(a['outer_fold'])
        ys.append(float(x['y_raw']))
        lengths.append(len(s))
        gcs.append((s.count('G') + s.count('C')) / len(s))
        cnt.update(s)
    ck(c['task'] + '_independent_source_label_identity_replay', good and len(data) == len(raw))
    ck(c['task'] + '_gene_ancestry_never_crosses_fold', all((len(v) == 1 for v in gene.values())))
    fc = collections.Counter((a['outer_fold'] for a in split))
    ck(c['task'] + '_10_nonempty_folds', set(fc) == set(map(str, range(10))))
    for j in range(10):
        test = fc[str(j)]
        val = fc[str((j + 1) % 10)]
        train = len(data) - test - val
        folds.append(dict(task=c['task'], test_fold=j, N_train=train, N_val=val, N_test=test))
        ck(c['task'] + f'_fold{j}_roles_partition', train + test + val == len(data) and min(train, test, val) > 0)

    def quant(v):
        v = sorted(v)
        return {str(p): v[round((len(v) - 1) * p)] for p in [0, 0.01, 0.25, 0.5, 0.75, 0.99, 1]}
    stats.append(dict(task=c['task'], N=len(data), N_unique=len(seen), label_mean=statistics.mean(ys), label_SD=statistics.stdev(ys), label_quantiles=quant(ys), length_quantiles=quant(lengths), GC_mean=statistics.mean(gcs), base_composition={k: cnt[k] / sum(cnt.values()) for k in 'ACGT'}, label_transform='none', unit=c['unit']))
    print('independent validated', c['task'], len(data), flush=True)
base = read(R / 'registry/SPLIT_TASK_SCOPE.csv')
for a in base:
    ck('old_assignment_sha_' + a['legacy_task_id'], sha(a['assignment_path']) == a['assignment_sha256'])
virus = json.loads((D / 'VIRUS_RAW_RECONCILIATION.json').read_text())
vhold = json.loads((O / 'VIRUS_HOLD_EVIDENCE.json').read_text())
dec = read(O / 'ADMISSION_DECISIONS.csv')
for r, v in zip(vhold, virus):
    ck('virus_' + v['dataset'] + '_all_rows_source_matched', v['N_matched'] == v['N'])
    ck('virus_' + v['dataset'] + '_CPM_label_replay', v['max_label_replay_error'] < 2e-09)
    if v['dataset'] == 'secondary':
        r['reason'] = 'All3062 rows recovered from original count matrix;3059 unique sequences, duplicates QC-averaged. Original variant IDs recover331 genome accessions. Thus sequence ancestry is resolved, but local3062 subset QC selection recipe is not yet fully replayed, and modified/unmodified RNA identity is not independently matched to these measurements; cannot enter unmodified benchmark yet.'
    else:
        r['reason'] = 'All4655 local labels replay to source CPM ratio within1.5e-9. Only4 verified WT backbones; standard backbone-disjoint10fold infeasible. Modified/unmodified RNA identity not independently matched to these measurements.'
    r['raw_reconciliation'] = v
    for a in dec:
        if a['task'] == r['task']:
            a['reason'] = r['reason']
(O / 'VIRUS_HOLD_EVIDENCE.json').write_text(json.dumps(vhold, ensure_ascii=False, indent=2))
write(O / 'ADMISSION_DECISIONS.csv', dec)
for n in ['VIRUS_RAW_RECONCILIATION.json', 'VIRUS_SOURCE_ROW_MAP.csv']:
    shutil.copy2(D / n, O / n)
reg = read(R / 'registry/EXACT_UTR_TASK_REGISTRY.csv')
idx = {x['legacy_task_id']: x for x in reg}
overlay = []
for legacy in ['F128____rl', 'F133____growth_rate', 'F020____half_life']:
    r = dict(idx[legacy])
    r['G1_status'] = 'RESEARCHER_SELECTED_INTERNAL_CANDIDATE'
    r['G2_release_status'] = 'G3C_SCOPE_RECONSIDERED'
    r['pack_status'] = 'INTERNAL_REVIEW_CANDIDATE'
    r['release_status'] = 'INTERNAL_CANDIDATE_NOT_PUBLIC'
    r['fold_status'] = 'G3C_SPLIT_COMPLETE_NOT_FROZEN'
    r['training_authorization'] = 'False'
    r['public_release_authorized'] = 'False'
    if legacy != 'F128____rl':
        c = next((c for c in cards if c['task'] == legacy))
        p = c['data_path']
        r.update(selected_candidate=p, selected_candidate_sha256=sha(p), packaged_relative_path=str(Path(p).relative_to(R)), packaged_sha256=sha(p), N=str(c['N_admitted']), N_unique=str(c['N_admitted']), unit=c['unit'], label_formula=c['label'], release_class='SEPARATE_TRACK_INTERNAL_CANDIDATE', model_input_columns='sequence', target_column='y_raw')
        r['label_type'] = 'half_life' if legacy.startswith('F020') else 'growth_enrichment_proxy'
    else:
        r['release_class'] = 'science_pass_candidate_internal_only'
    overlay.append(r)
write(O / 'TASK_REGISTRY_OVERLAY.csv', overlay, list(dict.fromkeys((k for r in overlay for k in r))))
release = read(R / 'registry/EXACT_UTR_RELEASE_MANIFEST.csv')
fields = list(release[0])
for r in overlay:
    release.append({k: r.get(k, '') for k in fields})
ck('98_internal_release_candidates_unique', len(release) == 98 and len({r['task_uid'] for r in release}) == 98)
write(O / 'RELEASE_MANIFEST.csv', release, fields)
write(O / 'FOLD_BALANCE_ADDED_TASKS.csv', folds)
(O / 'LABEL_SEQUENCE_STATISTICS.json').write_text(json.dumps(stats, ensure_ascii=False, indent=2))
(O / 'INDEPENDENT_VALIDATION.json').write_text(json.dumps(dict(passed=True, N_checks=len(checks), checks=checks, baseline_assignment_files_verified=len(base), training_started=False), indent=2))
for c in cards:
    dest = D / 'tasks' / c['task_uid']
    dest.mkdir(parents=True, exist_ok=True)
    for p in (O / 'tasks' / c['task_uid']).iterdir():
        shutil.copy2(p, dest / p.name)
for p in O.iterdir():
    if p.is_file():
        shutil.copy2(p, D / p.name)
print('FINAL checks', len(checks), '0failed', flush=True)
