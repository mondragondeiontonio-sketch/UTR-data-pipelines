"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
"""Read one versioned IID manifest; no target access and no training execution."""
import csv, argparse, json, collections, hashlib
from pathlib import Path

def read_iid(registry, task, test_fold):
    if test_fold not in range(10):
        raise ValueError('test-fold must be0..9')
    with open(registry) as f:
        matches = [r for r in csv.DictReader(f) if task in [r['task_uid'], r['legacy_task_id']]]
    if len(matches) != 1:
        raise ValueError('Task absent or ambiguous')
    r = matches[0]
    p = Path(r['iid_manifest'])
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    if h != r['iid_manifest_sha256']:
        raise ValueError('Manifest SHA mismatch')
    with p.open() as f:
        for row in csv.DictReader(f):
            fold = row['outer_fold']
            role = 'PROTECTED_DO_NOT_READ' if fold == '' else 'TEST' if int(fold) == test_fold else 'VAL' if int(fold) == (test_fold + 1) % 10 else 'TRAIN'
            yield dict(row, role=role, admission_status=r['admission_status'], split_type='IID_RANDOM10', training_authorized=False)
if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--registry', default='<LOCAL_PATH_NOT_DISTRIBUTED>')
    p.add_argument('--task', required=True)
    p.add_argument('--test-fold', required=True, type=int)
    p.add_argument('--output')
    a = p.parse_args()
    counts = collections.Counter()
    f = open(a.output, 'w', newline='') if a.output else None
    w = None
    try:
        for r in read_iid(a.registry, a.task, a.test_fold):
            counts[r['role']] += 1
            if f:
                if w is None:
                    w = csv.DictWriter(f, fieldnames=list(r))
                    w.writeheader()
                w.writerow(r)
    finally:
        if f:
            f.close()
    print(json.dumps(dict(task=a.task, counts=dict(counts), training_authorized=False)))
