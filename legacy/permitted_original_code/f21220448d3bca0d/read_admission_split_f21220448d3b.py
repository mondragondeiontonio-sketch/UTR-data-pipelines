"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
"""Identity-only reader for the G3C overlay; no phenotype access or training."""
import csv, gzip, hashlib, argparse, collections, json
from pathlib import Path

def read_split(scope, task, test_fold):
    if test_fold not in range(10):
        raise ValueError('test-fold must be0..9')
    with open(scope, newline='') as f:
        rr = [r for r in csv.DictReader(f) if task in (r['task_uid'], r['legacy_task_id'])]
    if len(rr) != 1:
        raise ValueError('Task absent from explicit G3C scope (Virus HOLD excluded)')
    a = rr[0]
    p = Path(a['assignment_path'])
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    if h != a['assignment_sha256']:
        raise ValueError('Assignment SHA mismatch')
    with gzip.open(p, 'rt', newline='') as f:
        for r in csv.DictReader(f):
            fold = r['outer_fold']
            role = 'PROTECTED_DO_NOT_READ' if fold == '' else 'TEST' if int(fold) == test_fold else 'VAL' if int(fold) == (test_fold + 1) % 10 else 'TRAIN'
            yield dict(r, role=role)
if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--scope', default='<LOCAL_PATH_NOT_DISTRIBUTED>')
    p.add_argument('--task', required=True)
    p.add_argument('--test-fold', required=True, type=int)
    p.add_argument('--output')
    a = p.parse_args()
    count = collections.Counter()
    writer = None
    f = open(a.output, 'w', newline='') if a.output else None
    try:
        for r in read_split(a.scope, a.task, a.test_fold):
            count[r['role']] += 1
            if f:
                if writer is None:
                    writer = csv.DictWriter(f, fieldnames=list(r))
                    writer.writeheader()
                writer.writerow(r)
    finally:
        if f:
            f.close()
    print(json.dumps(dict(task=a.task, counts=dict(count), status='INTERNAL_AUDIT_ONLY', training_authorized=False)))
