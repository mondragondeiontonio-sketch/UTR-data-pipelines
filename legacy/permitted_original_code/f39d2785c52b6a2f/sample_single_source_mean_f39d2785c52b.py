"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
from common import *
r = pd.read_csv(O / 'G1_TASK_REGISTRY.csv').fillna('')
c = pd.read_csv(O / 'CHANGES.csv').fillna('')
p = FIVE / 'sample/GSE114002_RAW(1)/raw_Data/varying_length_25to100.csv'
h = sha(p)
src = pd.read_csv(p)
src['sequence'] = canon(src.utr)
src['source_row'] = src.index
src['y_raw'] = pd.to_numeric(src.rl)
src['weight'] = pd.to_numeric(src.total_reads)
add = []
for i, a in r[r.legacy_task_id.str.startswith('F141__') & r.G1_status.eq(PASS)].iterrows():
    old = pd.read_parquet(a.selected_candidate)
    obs = src[src['set'].eq(a.legacy_task_id.split('__')[1]) & src.sequence.isin(old.sequence) & np.isfinite(src.y_raw) & np.isfinite(src.weight) & src.weight.gt(0) & src.sequence.str.fullmatch('[ACGT]+')].copy()
    z = obs.groupby('sequence', sort=False).agg(y_raw=('y_raw', 'mean'), n_source_measurements=('source_row', 'size')).reset_index()
    assert set(z.sequence) == set(old.sequence)
    z['sequence_sha256'] = hseq(z.sequence)
    z['task_id'] = a.legacy_task_id
    q = O / 'data' / (a.legacy_task_id + '.parquet')
    z.to_parquet(q, index=False)
    obs[['sequence', 'source_row', 'y_raw', 'weight']].to_parquet(O / 'row_maps' / (a.legacy_task_id + '.parquet'), index=False)
    f = 'mean_QC_author_MRL_same_sequence_within_library_category; one source file; no invented independent replicate count'
    r.loc[i, 'selected_candidate'] = str(q)
    r.loc[i, 'label_formula'] = f
    r.loc[i, 'source_QC_label_transform'] = f
    r.loc[i, 'selected_data_version'] = 'G1_v3_repair_20261016'
    r.loc[i, 'reason'] = 'QC-passing same-sequence measurement rows receive equal weights within the original library category; no cross-category merge or cohort expansion.'
    r.loc[i, 'QC_inheritance_status'] = 'PRIOR_QC_PRESERVED_OBSERVATION_AM'
    r.loc[i, 'validation_evidence'] = str(O / 'evidence/DERIVED_LABEL_REPLAY.csv')
    add.append(dict(task_id=a.legacy_task_id, old_path=a.selected_candidate, new_path=str(q), old_status=a.G1_status, new_status=a.G1_status, N_old=len(old), N_new=len(z), old_formula=a.label_formula, new_formula=f, reason=r.loc[i, 'reason']))
r.to_csv(O / 'G1_TASK_REGISTRY.csv', index=False)
pd.concat([c, pd.DataFrame(add)], ignore_index=True).to_csv(O / 'CHANGES.csv', index=False)
writejson(O / 'evidence/SAMPLE_single_source_QC_receipt.json', dict(path=str(p), sha256=h, unchanged=sha(p) == h))
