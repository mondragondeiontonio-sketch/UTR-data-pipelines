"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
from common import *
r = pd.read_csv(O / 'G1_TASK_REGISTRY.csv').fillna('')
c = pd.read_csv(O / 'CHANGES.csv').fillna('')
add = []
checks = []
original_paths = dict(zip(c[c.task_id.str.match('F01[012]A_')].task_id, c[c.task_id.str.match('F01[012]A_')].old_path))
c = c[~c.task_id.str.match('F01[012]A_')]
for i, a in r[r.family.eq('maputr') & r.main_dataset_selected.eq(True)].iterrows():
    p = Path(original_paths.get(a.legacy_task_id, a.selected_candidate))
    h = sha(p)
    d = pd.read_csv(p)
    x = d[['rna_rep1', 'rna_rep2', 'rna_rep3']].to_numpy(float)
    b = d[['dna_rep1', 'dna_rep2', 'dna_rep3']].to_numpy(float)
    assert (x > 0).all() and (b > 0).all() and d.n_reps_used.eq(3).all()
    ys = np.log(x / b)
    err = np.max(abs(ys - d[['label_rep1', 'label_rep2', 'label_rep3']].to_numpy()))
    assert err < 1e-10
    obs = pd.concat([pd.DataFrame(dict(sequence=d.sequence, rep=j + 1, y_raw=ys[:, j], RNA_UMI=x[:, j], DNA_UMI=b[:, j], pair_id=d.pair_id, source_row=d.source_row)) for j in range(3)], ignore_index=True)
    obs.to_parquet(O / 'row_maps' / (a.legacy_task_id + '.parquet'), index=False)
    per = obs.groupby(['sequence', 'rep'], sort=False).y_raw.mean().reset_index()
    z = per.groupby('sequence', sort=False).agg(y_raw=('y_raw', 'mean'), rep_support=('rep', 'nunique'), rep_SD=('y_raw', 'std')).reset_index()
    z['source_sample_ids'] = d.groupby('sequence').sample_id.agg(';'.join).reindex(z.sequence).to_numpy()
    z['pair_ids'] = d.groupby('sequence').pair_id.agg(';'.join).reindex(z.sequence).to_numpy()
    z['pooled_ln_RNA_DNA_diagnostic'] = d.groupby('sequence').label.mean().reindex(z.sequence).to_numpy()
    z['sequence_sha256'] = hseq(z.sequence)
    z['task_id'] = a.legacy_task_id
    q = O / 'data' / (a.legacy_task_id + '.parquet')
    z.to_parquet(q, index=False)
    f = 'mean_3_QC_replicates(mean_same_sequence_observations(ln(own_allele_RNA_UMI_rep / own_allele_DNA_UMI_rep))); equal weights'
    r.loc[i, 'selected_candidate'] = str(q)
    r.loc[i, 'label_formula'] = f
    r.loc[i, 'unit'] = 'ln RNA/DNA allele activity'
    r.loc[i, 'source_QC_label_transform'] = f
    r.loc[i, 'selected_data_version'] = 'G1_v3_repair_20261016'
    r.loc[i, 'reason'] = 'Current human replicate-mean policy: equal mean of three verified per-replicate own-allele ln RNA/DNA endpoints; inherited PASS3 cohort, allele split and physical RNA/DNA identities preserved; pooled estimate retained diagnostic only.'
    r.loc[i, 'QC_inheritance_status'] = 'PASS3_QC_PRESERVED_REPLICATE_ENDPOINT_AM'
    r.loc[i, 'validation_evidence'] = str(O / 'evidence/MAPUTR_REP_MEAN.csv')
    add.append(dict(task_id=a.legacy_task_id, old_path=str(p), new_path=str(q), old_status=a.G1_status, new_status=a.G1_status, N_old=len(d), N_new=len(z), old_formula=a.label_formula, new_formula=f, reason=r.loc[i, 'reason']))
    checks.append(dict(task_id=a.legacy_task_id, N=len(d), max_per_rep_replay_error=err, N_same_row_cohort=len(d), source_sha256=h, source_unchanged=sha(p) == h, max_AM_minus_pooled=float(abs(z.y_raw - z.pooled_ln_RNA_DNA_diagnostic).max())))
r.to_csv(O / 'G1_TASK_REGISTRY.csv', index=False)
pd.concat([c, pd.DataFrame(add)], ignore_index=True).to_csv(O / 'CHANGES.csv', index=False)
pd.DataFrame(checks).to_csv(O / 'evidence/MAPUTR_REP_MEAN.csv', index=False)
