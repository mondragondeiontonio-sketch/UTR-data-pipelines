"""Merge Sample's varying-length library; preserve verified random folds by subset."""
import argparse
import collections
import csv
import gzip
import json
import math
import statistics
import sys
from pathlib import Path

sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from runtime.core import H, canon, digest, dump, table


def read(path):
    with (gzip.open(path, 'rt', newline='') if path.suffix == '.gz'
          else path.open(newline='')) as stream:
        return list(csv.DictReader(stream))


def acquire(config):
    assets = [config['source']] + list(config['subsets'].values())
    for asset in assets:
        path = REPO / asset['path']
        if digest(path) != asset['sha256']:
            raise ValueError('Source or immutable split hash mismatch: ' + asset['path'])
        if 'bytes' in asset and path.stat().st_size != asset['bytes']:
            raise ValueError('Source byte size mismatch')
    return assets


def build_qc(config):
    observations = collections.defaultdict(list)
    subsets = {}
    rejected = collections.Counter()
    for record in read(REPO / config['source']['path']):
        seq = canon(record[config['sequence_column']])
        try:
            value = float(record[config['label_column']])
            depth = float(record[config['depth_column']])
        except (ValueError, TypeError):
            rejected['NONNUMERIC_MEASUREMENT'] += 1
            continue
        if not seq or set(seq) - set('ACGT'):
            rejected['INVALID_SEQUENCE'] += 1
            continue
        if not math.isfinite(value) or not math.isfinite(depth) or depth <= 0:
            rejected['INVALID_LABEL_OR_DEPTH'] += 1
            continue
        subset = record[config['subset_column']]
        if subset not in config['subsets']:
            raise ValueError('Unknown library subset: ' + subset)
        if seq in subsets and subsets[seq] != subset:
            raise ValueError('One canonical sequence has conflicting subset membership')
        subsets[seq] = subset
        observations[seq].append(value)
    rows = []
    for seq, values in observations.items():
        seqhash = H(seq)
        rows.append(dict(task_id=config['task_id'], task_uid=config['task_uid'],
                         sample_uid=H(config['task_uid'] + '|' + seqhash),
                         sequence=seq, sequence_sha256=seqhash,
                         label=format(statistics.fmean(values), '.17g'),
                         label_unit=config['label_unit'], subset=subsets[seq],
                         n_observations=len(values), dataset_version=config['version']))
    rows.sort(key=lambda row: row['sample_uid'])
    if len(rows) != config['expected_N']:
        raise ValueError('Independent QC cohort differs from the approved complete library')
    return rows, dict(rejected)


def allocate(rows, inherited):
    """Read sequence identity and subset only; target values never affect allocation."""
    counts = collections.defaultdict(collections.Counter)
    result = []
    actual = collections.defaultdict(set)
    for row in rows:
        subset, seqhash = row['subset'], row['sequence_sha256']
        actual[subset].add(seqhash)
        if subset not in inherited or seqhash not in inherited[subset]:
            raise ValueError('Sequence missing from its verified subset manifest')
        old = inherited[subset][seqhash]
        fold, role = old['outer_fold'], old['partition_role']
        if fold == '':
            if role != 'PROTECTED_HISTORICAL_LOCKBOX':
                raise ValueError('Unclassified blank fold')
        elif int(fold) not in range(10) or role != 'IID_CV_ELIGIBLE':
            raise ValueError('Invalid inherited IID role or fold')
        counts[subset][fold] += 1
        result.append(dict(task_uid=row['task_uid'], sample_uid=row['sample_uid'],
                           sequence_sha256=seqhash, subset=subset,
                           outer_fold=fold, partition_role=role))
    for subset, mapping in inherited.items():
        if actual[subset] != set(mapping):
            raise ValueError('Subset cohort closure failed; no historical whitelist filtering')
        sizes = [counts[subset][str(fold)] for fold in range(10)]
        if min(sizes) == 0 or max(sizes) - min(sizes) > 1:
            raise ValueError('Inherited subset is not a balanced ten-fold partition')
    if len(result) != len({row['sequence_sha256'] for row in result}):
        raise ValueError('Duplicate canonical sequence in the merged manifest')
    return result, counts


def inherited_maps(config):
    result = {}
    for subset, asset in config['subsets'].items():
        records = read(REPO / asset['path'])
        result[subset] = {r['sequence_sha256']: r for r in records}
        if len(result[subset]) != len(records):
            raise ValueError('Duplicated identity in a historical subset manifest')
    return result


def verify(directory, config):
    acquire(config)
    expected, _ = build_qc(config)
    expected_manifest, counts = allocate(expected, inherited_maps(config))
    rows = read(directory / 'seq_label.csv')
    manifest = read(directory / 'iid_10fold_manifest.csv')
    if rows != [{k: str(v) for k, v in r.items()} for r in expected]:
        raise ValueError('QC table differs from independent source recomputation')
    if manifest != [{k: str(v) for k, v in r.items()} for r in expected_manifest]:
        raise ValueError('Manifest differs from inherited per-subset allocation')
    totals = collections.Counter(r['outer_fold'] for r in manifest)
    report = dict(status='PASS', task_id=config['task_id'], version=config['version'],
                  N=len(rows), N_unique=len({r['sequence'] for r in rows}),
                  N_CV=sum(totals[str(i)] for i in range(10)),
                  N_protected=totals[''], fold_counts=[totals[str(i)] for i in range(10)],
                  subset_fold_counts={s: {str(i): c[str(i)] for i in range(10)}
                                      for s, c in sorted(counts.items())},
                  subset_protected={s: c[''] for s, c in sorted(counts.items())},
                  exact_crossfold_duplicates=0, labels_used_for_assignment=False,
                  split_method=config['split_method'], historical_folds_changed=0,
                  label_sha256=digest(directory / 'seq_label.csv'),
                  manifest_sha256=digest(directory / 'iid_10fold_manifest.csv'),
                  training=False)
    dump(directory / 'VALIDATION.json', report)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data-root', required=True, type=Path)
    parser.add_argument('--verify-only', action='store_true')
    args = parser.parse_args()
    config = json.loads(Path(__file__).with_name('config.json').read_text())
    root = args.data_root.resolve()
    if root.is_relative_to(REPO):
        raise ValueError('Use an independent output directory')
    directory = root / 'processed' / config['task_id']
    if not args.verify_only:
        if directory.exists():
            raise ValueError('Preserve historical output; choose a fresh dataset directory')
        assets = acquire(config)
        rows, rejects = build_qc(config)
        manifest, counts = allocate(rows, inherited_maps(config))
        table(directory / 'seq_label.csv', rows, list(rows[0]))
        table(directory / 'iid_10fold_manifest.csv', manifest, list(manifest[0]))
        table(directory / 'SUBSET_MEMBERSHIP.csv',
              [{k: r[k] for k in ('sample_uid', 'sequence_sha256', 'subset')}
               for r in rows], ['sample_uid', 'sequence_sha256', 'subset'])
        dump(directory / 'SOURCE_PROVENANCE.json', dict(
            source_assets=assets, source_layer='BUNDLED_AUTHOR_MEASUREMENT_TABLE',
            label_column='rl', zscore=False, rank=False, rejects=rejects,
            subset_counts=dict(collections.Counter(r['subset'] for r in rows)),
            config=config))
        dump(directory / 'SPLIT_PROVENANCE.json', dict(
            seed=config['seed'], method=config['split_method'],
            labels_or_performance_used=False, old_files_unchanged=True,
            protection='Inherited protected rows never enter CV or training'))
    print(json.dumps(verify(directory, config)), flush=True)


if __name__ == '__main__':
    main()
