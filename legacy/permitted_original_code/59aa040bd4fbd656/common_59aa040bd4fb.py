"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
from pathlib import Path
import sys, json, hashlib, csv, datetime, re
O = Path(__file__).resolve().parents[1]
ROOT = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
W = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
B = W / 'outputs/benchmark_v1_5'
R = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
DATA = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
FIVE = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
sys.path.insert(0, str(W / 'work/repair36/python_deps'))
import pandas as pd, numpy as np
T = pd.read_csv(ROOT / 'registry/tasks.csv').fillna('')
C = pd.read_csv(ROOT / 'audit/RELEASE_CANDIDATES.csv').fillna('')
PUB = pd.read_csv(ROOT / 'registry/publications.csv').fillna('')
SOURCES = []

def uid(s):
    return 'utr_' + hashlib.sha256(('EXACT_UTR|' + s).encode()).hexdigest()[:16]

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        while (b := f.read(1048576)):
            h.update(b)
    return h.hexdigest()

def read(p, **kw):
    p = Path(p)
    SOURCES.append(str(p))
    return pd.read_csv(p, sep='\t' if p.suffix in ['.tsv', '.txt'] else ',', **kw)

def canon(v):
    return v.fillna('').astype(str).str.upper().str.replace('U', 'T', regex=False)

def hseq(v):
    return canon(v).map(lambda x: hashlib.sha256(x.encode()).hexdigest())

def load(tid):
    p = B / 'repair_20261015/tasks' / tid
    return (pd.read_parquet(p / 'sequences_raw.parquet'), json.loads((p / 'metadata.json').read_text()))

def writejson(p, j):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(j, ensure_ascii=False, indent=2, default=lambda v: int(v) if isinstance(v, np.integer) else bool(v) if isinstance(v, np.bool_) else float(v) if isinstance(v, np.floating) else str(v)))

def record(tid, status, reason, replay='SOURCE_DERIVED_AUDITABLE', checks=None, **more):
    m = T[T.legacy_task_id == tid].iloc[0].to_dict()
    j = dict(task_uid=uid(tid), legacy_task_id=tid, family=m['family'], utr_type=m['utr_type'], G1_status=status, reason=reason, replay_level=replay, checks=checks or {}, evidence_grade='A_EXECUTED' if checks else 'B_DOCUMENT_REVIEW', training_status='NOT_AUTHORIZED', split_status='NOT_EXECUTED_G1', naming_status='PREVIEW_ONLY', license_status='NOT_CHECKED', run_date='2026-10-16', **more)
    writejson(O / 'evidence/task_verdicts' / (tid + '.json'), j)
    return j
PASS = 'G1_SCIENCE_PASS'
HOLD = 'G1_HOLD_MISSING_EVIDENCE'
DECISION = 'G1_REQUIRES_RESEARCHER_DECISION'
OUT = 'G1_OUT_OF_SCOPE'
NOT = 'G1_NOT_REVIEWED'

def compare_expected(tid, d, y, source_ids, source_paths, atol=1e-10):
    y = np.asarray(y, dtype=float)
    v = np.asarray(d.y_raw, dtype=float)
    err = np.abs(v - y)
    ok = np.isfinite(y).all() and len(y) == len(v) and np.allclose(v, y, rtol=0, atol=atol)
    z = pd.DataFrame({'task_uid': uid(tid), 'candidate_row': np.arange(len(d)), 'sequence_id': d.sequence_sha256 if 'sequence_sha256' in d else hseq(d.sequence), 'source_measurement_id': list(source_ids), 'candidate_label': v, 'replayed_label': y, 'absolute_error': err})
    z.to_csv(O / 'row_maps' / (tid + '.csv.gz'), index=False, compression='gzip')
    return dict(N=len(d), all_source_labels_mapped=bool(np.isfinite(y).all()), label_replay_pass=bool(ok), max_abs_error=float(np.nanmax(err)), rtol=0, atol=atol, row_mapping=str(O / 'row_maps' / (tid + '.csv.gz')), source_files=[str(p) for p in source_paths], source_SHA256=[sha(p) for p in source_paths])

def source_receipts(name):
    unique = sorted(set(SOURCES))
    pd.DataFrame([dict(path=p, sha256=sha(p), bytes=Path(p).stat().st_size, read_only=True) for p in unique], columns=['path', 'sha256', 'bytes', 'read_only']).to_csv(O / 'evidence' / (name + '_inputs.csv'), index=False)
