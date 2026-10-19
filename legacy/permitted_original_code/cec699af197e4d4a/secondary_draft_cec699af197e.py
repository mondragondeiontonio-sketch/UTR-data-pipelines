"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
import csv, gzip, hashlib, collections, json, sys, shutil
from pathlib import Path
R = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
O = R / 'audit/G3C_admission_20261016'
D = Path('outputs/exact_utr_admission_20261016')
u = 'utr_8b56610157c9069b'
p = O / 'tasks' / u / 'prepared_sequence_label_NOT_ADMITTED.csv.gz'
with gzip.open(p, 'rt') as f:
    rows = list(csv.DictReader(f))
byseq = {r['sequence']: r for r in rows}
origins = collections.defaultdict(set)
raw = Path('<LOCAL_PATH_NOT_DISTRIBUTED>')
with raw.open() as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['3UTR_seq'] in byseq:
            bits = r['variant_id'].split('__')
            assert len(bits) >= 3
            origins[r['3UTR_seq']].add(bits[1])
parent = {g: g for gg in origins.values() for g in gg}

def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x

def union(a, b):
    a, b = (find(a), find(b))
    if a != b:
        parent[max(a, b)] = min(a, b)
for gg in origins.values():
    for a in gg:
        union(min(gg), a)
groups = collections.defaultdict(list)
for r in rows:
    assert origins[r['sequence']]
    groups[find(min(origins[r['sequence']]))].append(r)
need = {r['sequence_sha256'] for r in rows}
old = {}
with gzip.open(R / 'registry/SPLIT_GROUP_REGISTRY.csv.gz', 'rt') as f:
    for r in csv.DictReader(f):
        if r['sequence_sha256'] in need:
            old[r['sequence_sha256']] = (r['outer_fold'], r['fold_group_id'])
assert not old, 'Requires anchored allocation: do not silently split exact baseline duplicates'
sys.path.insert(0, str(R / 'tools/splits'))
import numpy as np
keys = sorted(groups)
np.random.RandomState(42).shuffle(keys)
loads = [0] * 10
out = []
ancestry = []
for k in keys:
    j = min(range(10), key=lambda j: (loads[j], j))
    loads[j] += len(groups[k])
    gid = 'fg_' + hashlib.sha256(('G3C_VIRUS_SECONDARY_GENOME|' + k).encode()).hexdigest()
    for r in groups[k]:
        out.append(dict(task_uid=u, record_id=r['record_id'], sequence_sha256=r['sequence_sha256'], fold_group_id=gid, outer_fold=j, partition_role='HOLD_NOT_TRAINABLE', release_status='RNA_CHEMISTRY_HOLD', source_genomes=';'.join(sorted(origins[r['sequence']]))))
        ancestry.append(dict(sequence_sha256=r['sequence_sha256'], genome_component=k, all_matching_source_genomes=';'.join(sorted(origins[r['sequence']]))))
for n, rr in [('secondary_genome_draft_fold_assignment.csv.gz', out), ('secondary_all_genome_relations.csv.gz', ancestry)]:
    with gzip.open(O / n, 'wt', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rr[0]))
        w.writeheader()
        w.writerows(rr)
    shutil.copy2(O / n, D / n)
assert len(out) == 3059 and len(set((x['sequence_sha256'] for x in out))) == 3059 and (min(loads) > 0)
bygene = collections.defaultdict(set)
for r in out:
    for g in r['source_genomes'].split(';'):
        bygene[g].add(r['outer_fold'])
assert all((len(v) == 1 for v in bygene.values()))
receipt = dict(N=3059, N_genome_accessions=len(parent), N_genome_components=len(groups), fold_counts=loads, all_source_matches_used=True, cross_genome_duplicate_union=True, N_exact_baseline_matches=len(old), genome_crossfold_conflicts=0, chemistry='UNRESOLVED_FOR_EXACT_COUNT_SAMPLES', release_status='HOLD_NOT_TRAINABLE', training_authorized=False, baseline_membership_modified=False)
(O / 'SECONDARY_DRAFT_VALIDATION.json').write_text(json.dumps(receipt, indent=2))
shutil.copy2(O / 'SECONDARY_DRAFT_VALIDATION.json', D / 'SECONDARY_DRAFT_VALIDATION.json')
print(receipt)
