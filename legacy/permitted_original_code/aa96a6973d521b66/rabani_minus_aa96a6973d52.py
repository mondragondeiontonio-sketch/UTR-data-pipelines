"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
import sys, importlib.util, csv, gzip, math, collections, hashlib, json
from pathlib import Path
sys.dont_write_bytecode = True
sys.path.insert(0, '<LOCAL_PATH_NOT_DISTRIBUTED>')
B = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
O = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
O.mkdir(parents=True, exist_ok=True)
p = B / 'scripts/EXCLUDED_DEPENDENCY_NOT_PUBLISHED.py'
sp = importlib.util.spec_from_file_location('existing_rabani', p)
m = importlib.util.module_from_spec(sp)
sp.loader.exec_module(m)
seqmap = m.parse_sequences(B / 'raw_data/GSE106677_sequences.txt')
receipts = []

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
for fid, cond, u in [('F018', 'embryo', 'utr_0338603290677589'), ('F019', 'oocyte', 'utr_b4746eeacd4c33d5')]:
    cp = B / f'processed/GSE106677_{cond}_Aminus_decay_labels.csv'
    with cp.open() as f:
        old = list(csv.DictReader(f))
    wanted = {r['utr_110'].upper().replace('U', 'T') for r in old}
    sm = {k: v for k, v in seqmap.items() if v['utr_110'] in wanted}
    obs = []
    valid = collections.defaultdict(list)
    files = []
    for fp in sorted((B / 'raw_data' / cond).glob('*00A*.txt')):
        before = sha(fp)
        fits = m.process_expression_file(str(fp), sm, cond, 'A-')
        assert before == sha(fp)
        files.append(dict(path=str(fp), sha256=before))
        for r in fits:
            if r.get('qc_pass') and math.isfinite(float(r.get('half_life_final', float('nan')))) and (float(r['half_life_final']) > 0):
                s = r['utr_110']
                value = math.log(float(r['half_life_final']))
                valid[s].append((r['file'], r['id'], value))
                obs.append(dict(sequence=s, file=r['file'], source_id=r['id'], half_life_final=r['half_life_final'], ln_half_life=value, qc_pass=True, polyA='A-'))
    assert set(valid) == wanted, (cond, len(valid), len(wanted))
    dest = O / 'tasks' / u
    dest.mkdir(parents=True, exist_ok=True)
    rows = []
    for s, v in sorted(valid.items()):
        byrep = collections.defaultdict(list)
        for rep, ident, y in v:
            byrep[rep].append(y)
        y = sum((sum(yy) / len(yy) for yy in byrep.values())) / len(byrep)
        h = hashlib.sha256(s.encode()).hexdigest()
        rows.append(dict(task_uid=u, sequence=s, sequence_sha256=h, record_id=hashlib.sha256((u + '|' + h).encode()).hexdigest(), y_raw=y, rep_support=len(byrep), polyA='A-', cell=cond, label_formula='equal_mean_replicates(mean_source_ids_ln_half_life_hours_after_inherited_QC)', source_rows=';'.join((rep + ':' + ident for rep, ident, _ in v))))
    for fn, rr in [('sequence_label_Aminus.csv.gz', rows), ('replicate_observation_map.csv.gz', obs)]:
        with gzip.open(dest / fn, 'wt', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rr[0]))
            w.writeheader()
            w.writerows(rr)
    receipts.append(dict(task_uid=u, legacy_task_id=fid + '____stability_label', N=len(rows), candidate_source=str(cp), candidate_sha256=sha(cp), fit_script=str(p), fit_script_sha256=sha(p), raw_files=files, data_path=str(dest / 'sequence_label_Aminus.csv.gz'), source_condition='A-', label_transform='ln half-life(hours), then QC-passing replicate arithmetic mean', N_replicate_observations=len(obs)))
    print('AMINUS_COMPLETE', cond, len(rows), flush=True)
(O / 'RABANI_AMINUS_REPLAY.json').write_text(json.dumps(receipts, indent=2))
