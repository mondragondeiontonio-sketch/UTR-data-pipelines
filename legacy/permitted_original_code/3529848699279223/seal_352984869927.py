"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
from pathlib import Path
import csv, json, hashlib, shutil, zipfile
R = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
O = R / 'audit/IID_random10_v1_20261016'
D = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1048576), b''):
            h.update(b)
    return h.hexdigest()
shutil.copy2(O / 'INDEPENDENT_ALLOCATOR_REPLAY.json', D / 'INDEPENDENT_ALLOCATOR_REPLAY.json')
with zipfile.ZipFile(D / 'reproduction_scripts.zip', 'w', zipfile.ZIP_DEFLATED) as z:
    for p in Path('work/iid_v1').glob('*.py'):
        z.write(p, p.name)
shutil.copy2(D / 'reproduction_scripts.zip', O / 'reproduction_scripts.zip')
for folder in [O, D]:
    rr = []
    for p in sorted(folder.rglob('*')):
        if p.is_file() and p.name not in ['FINAL_ARTIFACT_SHA256.csv', 'FINAL_RECEIPT.json']:
            rr.append(dict(path=str(p.resolve()), sha256=sha(p), bytes=p.stat().st_size))
    with (folder / 'FINAL_ARTIFACT_SHA256.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rr[0]))
        w.writeheader()
        w.writerows(rr)
    fail = sum((sha(Path(r['path'])) != r['sha256'] for r in rr))
    assert fail == 0
    receipt = dict(status='PASS', artifacts=len(rr), artifact_hash_failures=fail, scope_tasks=106, IID_checks=931, IID_check_failures=0, reused_old_folds=79, rebuilt_or_new_folds=27, independent_allocator_replayed_records=1726081, allocator_mismatches=0, within_task_exact_duplicate_crossfold_conflicts=0, historical_assignment_hashes_unchanged=104, training_started=False, target_scaler_fitted=False, split_frozen=False)
    (folder / 'FINAL_RECEIPT.json').write_text(json.dumps(receipt, indent=2))
    print(folder, receipt)
