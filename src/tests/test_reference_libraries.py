## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the two leaf libraries that kaleidoscope's manifest
clients share: ``reference_structures`` and ``reference_runs``
(ARCHITECTURE 9.7; PSEUDOCODE 48.3).

The functions in them were moved out of the producer of the
initial-potential database when the basis test runner came to need
them, and their behaviour is tested in depth where it always was, in
test_build_initial_potentials.py.  What is tested HERE is the move
itself: that each function has exactly one home, that neither library
depends on a client, and that each can be used on its own by a
program that is not the producer.
"""

import ast
import os

import pytest

import build_initial_potentials
import reference_runs
import reference_structures
from curation_manifest import ReferenceSolid

pytestmark = pytest.mark.unit


## The functions that moved, by the library each now lives in.
_MOVED = {
    reference_structures: (
        "structure_cache_dir", "materialize_structure",
        "_cod_extension", "_fetch_cod_structure"),
    reference_runs: (
        "make_run_options", "prepare_units", "git_sha",
        "_scfkpint_for", "_thermsmear_for",
        "_FUNCTIONAL_TO_XCCODE", "_KPOINT_INTEGRATION_TO_SCFKPINT"),
}

## The names these functions had inside the producer, which must no
##   longer exist there under any definition.
_OLD_PRODUCER_NAMES = ("make_producer_options", "_git_sha")


def _names_defined_in(module) -> set[str]:
    """The names a module's own source DEFINES at its top level, by
    a ``def``, a ``class`` or an assignment.  A name the module
    merely imports is not counted, which is the point: the producer
    is allowed to import a moved function, but not to define it."""

    with open(module.__file__) as source_file:
        tree = ast.parse(source_file.read())
    defined = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            defined.add(node.name)
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    defined.add(target.id)
    return defined


def _modules_imported_by(module) -> set[str]:
    """Every module name a module's source imports, at any depth
    (an import inside a function counts too)."""

    with open(module.__file__) as source_file:
        tree = ast.parse(source_file.read())
    imported = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            imported.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            imported.add(node.module)
    return imported


def test_each_moved_name_is_defined_in_its_library():
    for library, names in _MOVED.items():
        defined = _names_defined_in(library)
        for name in names:
            assert name in defined, (
                f"{name} is not defined in {library.__name__}")


def test_the_producer_no_longer_defines_any_moved_name():
    # One home for each function: a second definition left behind in
    #   the producer would drift from the library's in silence.
    defined = _names_defined_in(build_initial_potentials)
    for names in _MOVED.values():
        for name in names:
            assert name not in defined, (
                f"build_initial_potentials still defines {name}")
    for name in _OLD_PRODUCER_NAMES:
        assert name not in defined


def test_the_libraries_import_no_client():
    # No client imports another, and a library imports no client
    #   (ARCHITECTURE 9.7).
    clients = {"build_initial_potentials", "basis_tests"}
    for library in _MOVED:
        assert not (_modules_imported_by(library) & clients)


def _resolved_solid(**overrides) -> ReferenceSolid:
    """A reference solid with every run setting filled in, as
    ``curation_manifest.resolve_settings`` returns one."""

    base = dict(
        reference_id="si_diamond", system_type="crystalline",
        basis="fb", functional="wigner",
        kpoint_integration="linear-tetrahedral",
        kpoint_spec={"density": 60.0, "shift": [0.0, 0.0, 0.0]},
        scf_threshold=1.0e-6, cell="prim",
        structure_path="si.skl")
    base.update(overrides)
    return ReferenceSolid(**base)


def test_make_run_options_translates_a_resolved_solid():
    options = reference_runs.make_run_options(_resolved_solid())
    assert options == {
        "scf_basis": "fb", "xccode": 100, "scfkpint": 1,
        "converg": 1.0e-6, "kpshift": [0.0, 0.0, 0.0]}
    # The k-point density is deliberately NOT translated here: the
    #   two clients treat it differently (one sweeps it, one states
    #   it), so each adds it itself.
    assert "kpd" not in options


def test_materialize_structure_reads_a_structure_path(tmp_path):
    # A solid declared by a file is a plain disk read under the
    #   manifest's directory: no network and no cache directory.
    path = reference_structures.materialize_structure(
        _resolved_solid(), str(tmp_path), str(tmp_path / "pdb"))
    assert path == os.path.join(str(tmp_path), "si.skl")
    assert not (tmp_path / "curation").exists()


def test_git_sha_returns_text():
    # Either a commit or the word "unknown"; never an exception.
    sha = reference_runs.git_sha()
    assert isinstance(sha, str) and sha
