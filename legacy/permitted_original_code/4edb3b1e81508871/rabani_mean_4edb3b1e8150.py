"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
from common import *
import importlib.util
sys.dont_write_bytecode = True
base = DATA / 'Zb_Vivo_Rules_for_mRNA_Degradation'
p = base / 'scripts/EXCLUDED_DEPENDENCY_NOT_PUBLISHED.py'
spec = importlib.util.spec_from_file_location('rabani_existing', p)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
r = pd.read_csv(ROOT / 'audit/G1_v2_inherited_QC_20261016/G1_TASK_REGISTRY.csv').fillna('')
seqmap = mod.parse_sequences(base / 'raw_data/GSE106677_sequences.txt')
allobs = []
receipt = []
for fid, cond in [('F018', 'embryo'), ('F019', 'oocyte')]:
    tid = fid + '____stability_label'
    row = r[r.legacy_task_id == tid].iloc[0]
    old = pd.read_parquet(row.selected_candidate)
    wanted = set(old.sequence)
    sub = {k: v for k, v in seqmap.items() if v['utr_110'] in wanted}
    parts = []
    for fp in sorted((base / 'raw_data' / cond).glob('*40A*.txt')):
        h = sha(fp)
        out = mod.process_expression_file(str(fp), sub, cond, 'A+')
        receipt.append(dict(path=str(fp), sha256=h, unchanged=sha(fp) == h))
        parts.extend(out)
    d = pd.DataFrame(parts)
    d['sequence'] = canon(d.utr_110)
    d['y_raw'] = np.log(d.half_life_final)
    d['retained'] = d.qc_pass & np.isfinite(d.y_raw)
    allobs.append(d)
    valid = d[d.retained].copy()
    assert not valid.duplicated(['sequence', 'file']).any()
    z = valid.groupby('sequence', sort=False).agg(y_raw=('y_raw', 'mean'), rep_support=('file', 'nunique'), min_ln_hl=('y_raw', 'min'), max_ln_hl=('y_raw', 'max')).reset_index()
    assert set(z.sequence) == wanted
    z['sequence_sha256'] = hseq(z.sequence)
    z['task_id'] = tid
    z.to_parquet(O / 'data' / (tid + '.parquet'), index=False)
    d.to_parquet(O / 'row_maps' / (tid + '.parquet'), index=False)
    print(tid, len(z), 'fit observations', len(d), flush=True)
pd.DataFrame(receipt + [dict(path=str(p), sha256=sha(p), unchanged=True)]).to_csv(O / 'evidence/RABANI_MEAN_INPUTS.csv', index=False)
