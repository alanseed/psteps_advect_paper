"""Repository identity and protection of pre-migration scientific archives."""
from hashlib import sha256
from pathlib import Path
import json
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DATA_RUNS = Path.home()/"data/alan/psteps_advect_data/runs"
HISTORICAL = tuple(DATA_RUNS/p for p in json.loads(
    (ROOT/"experiments/migrations/20261124_historical_runs.json").read_text()))


def ensure_writable(path):
    """Historical inputs are read-only; use a new archive for derived results."""
    resolved = Path(path).resolve()
    if any(resolved == p.resolve() or p.resolve() in resolved.parents for p in HISTORICAL):
        raise ValueError("Pre-migration archive is read-only: use frozen legacy sources for replay or a new derived-output archive")


def repository_identity(root):
    root = Path(root).resolve()
    head = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"],
                          capture_output=True, text=True, check=False)
    files = sorted(list((root/"src").rglob("*.py"))+list((root/"scripts").glob("*.py")))
    return dict(root=str(root), git_head=head.stdout.strip() if head.returncode == 0 else None,
                source_sha256={str(p.relative_to(root)):sha256(p.read_bytes()).hexdigest() for p in files})


def software_identity():
    import pysteps_param_bom_cases.event_lk as cases
    return dict(paper=repository_identity(ROOT),
                cases=repository_identity(Path(cases.__file__).resolve().parents[2]))
