"""Historical source-only implementation; not an active public reconstruction handler."""
raise RuntimeError("SOURCE_ONLY_LEGACY: dependencies and historical context require an explicit reviewed adapter; see metadata/code_coverage.csv")
from pathlib import Path
import sys
sys.dont_write_bytecode = True
if sys.version_info[:2] != (3, 10):
    raise SystemExit('Python3.10 required for pinned runtime; set PYTHON_BIN to a compatible interpreter')
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'runtime'))
from engine import run
if __name__ == '__main__':
    run('04_validate', Path(__file__).resolve().parents[1] / 'experiment.json')
