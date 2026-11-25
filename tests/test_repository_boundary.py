"""Migration contracts: archives, explicit inputs and package ownership."""
import ast
from pathlib import Path
import sys
import pytest
from psteps_advect import cases_io, provenance, synthetic_lk
from psteps_advect.transport_inverse import ARCHIVE


def test_historical_archive_write_fails_before_touching_cases_serializer(monkeypatch):
    def unexpected(*args):
        pytest.fail('Historical output reached the storage writer')
    monkeypatch.setattr(cases_io, '_atomic_json', unexpected)
    with pytest.raises(ValueError,match='read-only'):
        cases_io.atomic_json(provenance.HISTORICAL[0]/'must_not_exist.json',{})
    provenance.ensure_writable(ARCHIVE)
    assert '/runs/paper/' in str(ARCHIVE)


def test_new_synthetic_configuration_requires_explicit_sources(tmp_path, monkeypatch):
    monkeypatch.setattr(sys,'argv',['runner','--configure','--archive',str(tmp_path)])
    with pytest.raises(SystemExit) as error:
        synthetic_lk.main()
    assert error.value.code==2
    assert list(tmp_path.iterdir())==[]


def test_cases_sources_have_no_dependency_on_paper():
    import pysteps_param_bom_cases
    root=Path(pysteps_param_bom_cases.__file__).parent
    for path in root.glob('*.py'):
        for node in ast.walk(ast.parse(path.read_text())):
            if isinstance(node,ast.ImportFrom):
                assert not (node.module or '').startswith('psteps_advect')
            elif isinstance(node,ast.Import):
                assert all(not name.name.startswith('psteps_advect') for name in node.names)


def test_both_repository_identities_include_actual_source_hashes():
    identity=provenance.software_identity()
    assert identity['paper']['git_head'] and identity['cases']['git_head']
    assert 'src/psteps_advect/transport_inverse.py' in identity['paper']['source_sha256']
    assert 'src/pysteps_param_bom_cases/event_lk.py' in identity['cases']['source_sha256']


def test_new_analysis_metadata_records_both_sources_without_altering_payload(tmp_path):
    import json
    payload={'result':3.5,'outcome':'supported'}
    cases_io.atomic_json(tmp_path/'summary.json',payload)
    assert json.loads((tmp_path/'summary.json').read_text())==payload
    identity=json.loads((tmp_path/'paper_software_identity.json').read_text())
    assert identity['paper']['source_sha256'] and identity['cases']['source_sha256']
