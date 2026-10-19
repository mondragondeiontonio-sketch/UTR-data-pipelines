"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
import argparse, json, hashlib
from pathlib import Path
import sys
for _p in json.loads((Path(__file__).parent / 'environment.json').read_text()).get('existing_dependency_search_paths', []):
    if Path(_p).is_dir():
        sys.path.insert(0, _p)
import pandas as pd, numpy as np
p = argparse.ArgumentParser()
p.add_argument('--task-uid', required=True)
p.add_argument('--output', required=True)
p.add_argument('--root', required=True)
a = p.parse_args()
root = Path(a.root)
meta = json.loads((Path(__file__).parent / 'rebuild_config.json').read_text())
c = meta[a.task_uid]
source = root / c['source_relative_path']
h = hashlib.sha256(source.read_bytes()).hexdigest()
assert h == c['selected_candidate_sha256']
d = pd.read_parquet(source) if source.suffix == '.parquet' else pd.read_csv(source, float_precision='round_trip')
d = d.rename(columns={c['label_column']: 'y_raw'}) if c['label_column'] != 'y_raw' else d
d['sequence'] = d.sequence.str.upper().str.replace('U', 'T', regex=False)
d['sequence_id'] = d.sequence.map(lambda s: hashlib.sha256(s.encode()).hexdigest())
d['record_uid'] = d.sequence_id.map(lambda s: hashlib.sha256((a.task_uid + '|' + s).encode()).hexdigest())
d['source_uid'] = 'sha256:' + h
d['cell'] = c['cell']
d['set'] = c['set']
d['group_id'] = d.sequence_id
assert d.sequence.is_unique and np.isfinite(d.y_raw).all()
out = Path(a.output)
assert not out.exists(), 'refuse overwrite'
d.to_csv(out, index=False)
