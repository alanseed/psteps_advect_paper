"""Explicit adapter to the archive product/storage API owned by Bureau cases.

No database is opened or published by importing this module. Keep the cases
implementation authoritative so the migration does not change product identity.
"""
from pysteps_param_bom_cases.event_lk import atomic_json as _atomic_json
from pysteps_param_bom_cases.research_store import ResearchStore, canonical, digest

__all__ = ["atomic_json", "ResearchStore", "canonical", "digest"]

from pathlib import Path
from .provenance import ensure_writable, software_identity


def atomic_json(path, value):
    """Use cases serialization while preserving old archives and recording code."""
    path = Path(path)
    ensure_writable(path)
    if path.name in {"experiment.json", "execution.json", "metadata.json", "summary.json"}:
        _atomic_json(path.parent/"paper_software_identity.json", software_identity())
    return _atomic_json(path, value)
