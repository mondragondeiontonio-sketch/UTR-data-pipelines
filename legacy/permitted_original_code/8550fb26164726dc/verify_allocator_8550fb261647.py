"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
import csv, hashlib, json, sys
from pathlib import Path
sys.path.insert(0, '<LOCAL_PATH_NOT_DISTRIBUTED>')
import numpy as np
O = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
ss = list(csv.DictReader((O / 'TASK_IID_SUMMARY.csv').open()))
N = 0
fail = 0
for a in ss:
    if a['split_action'] == 'REUSED_EXACT_ONLY_HISTORICAL_FOLDS':
        continue
    with open(a['iid_manifest']) as f:
        rr = list(csv.DictReader(f))
    keys = sorted({r['sequence_sha256'] for r in rr if r['outer_fold'] != ''})
    np.random.RandomState(42).shuffle(keys)
    expected = {k: str(i % 10) for i, k in enumerate(keys)}
    for r in rr:
        if r['outer_fold'] == '':
            continue
        N += 1
        fail += expected[r['sequence_sha256']] != r['outer_fold']
assert fail == 0
receipt = dict(status='PASS', N_rebuilt_or_new_tasks=27, N_eligible_records_replayed=N, N_mismatch=fail, allocator_inputs='canonical sequence SHA and fixed seed only; no labels', training_started=False)
(O / 'INDEPENDENT_ALLOCATOR_REPLAY.json').write_text(json.dumps(receipt, indent=2))
print(receipt)
