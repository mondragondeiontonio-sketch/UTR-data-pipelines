"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
from common import *
from collections import Counter
V = ROOT / 'audit/G1_v2_inherited_QC_20261016'
rows = []
for directory, filename in [(ROOT, 'audit/G0_DELIVERABLE_SHA256.csv'), (ROOT / 'audit/G1', 'G1_DELIVERABLE_SHA256.csv'), (V, 'G1_DELIVERABLE_SHA256.csv')]:
    p = directory / filename
    d = pd.read_csv(p).fillna('')
    print(filename, d.columns.tolist(), len(d), flush=True)
    for a in d.to_dict('records'):
        path = a.get('relative_path') or a.get('path') or a.get('file_path')
        q = Path(path)
        q = q if q.is_absolute() else directory / q
        expect = a.get('sha256') or a.get('SHA256')
        actual = sha(q)
        assert actual == expect, str(q)
        rows.append(dict(path=str(q), expected=expect, actual=actual, unchanged=True))
pd.DataFrame(rows).to_csv(O / 'evidence/PREVIOUS_SNAPSHOTS_UNCHANGED.csv', index=False)
p = R / 'ARC_therna/TRIA_QC/tria_qc_v2_20261015/G1_hard_qc/G1_HARD_QC_MANIFEST.csv.gz'
h = sha(p)
cnt = Counter()
for d in pd.read_csv(p, usecols=['cell_line', 'structural_qc', 'rate_evidence', 'reason'], chunksize=100000):
    d = d.fillna('')
    cnt.update(d.groupby(['cell_line', 'structural_qc', 'rate_evidence', 'reason']).size().to_dict())
pd.DataFrame([dict(cell_line=k[0], structural_qc=k[1], rate_evidence=k[2], reason=k[3], N=v) for k, v in cnt.items()]).to_csv(O / 'evidence/TRIA_ALL_CELL_QC_REASON_COUNTS.csv', index=False)
writejson(O / 'evidence/TRIA_REASON_INPUT.json', dict(path=str(p), sha256=h, unchanged=sha(p) == h))
d = pd.read_csv(V / 'evidence/TRIA47_inherited_cellwise_validation.csv')
d = d[~d.inherited_admission]
d['failed_N_gate'] = d.N_inherited_strict < 15000
d['failed_retention_gate'] = d.retention_vs_release < 0.7
d['repair'] = 'No data-processing repair under frozen QC; adequate source evidence exists, retained coverage insufficient'
d.to_csv(O / 'evidence/TRIA17_HOLD_REASONS.csv', index=False)
print('IMMUTABILITY AND TRIA DONE', len(rows), flush=True)
