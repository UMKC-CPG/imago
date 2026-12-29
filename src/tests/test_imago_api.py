## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""test_imago_api.py -- Unit tests for imago.py's callable API
(C63; DESIGN 6.1; PSEUDOCODE 12).

C63 refactors imago.py from a command-line-only driver into a
callable Python API, with the CLI reduced to a thin wrapper.
The orchestration that actually stages inputs, locks the run
directory, runs the Fortran binary, and collects outputs needs
a real structure, the input databases, and the Imago binaries,
so it has no pure-unit harness.  These tests instead pin the
*pure* pieces of the API that carry the new logic and need
neither a binary nor $IMAGO_RC:

* ``project_home_outputs`` -- the single-source-of-truth table
  of project-home output filenames (PSEUDOCODE 12.2).
* ``_harvest_result`` -- builds the ImagoResult by reading the
  iteration file's last data row for the convergence verdict
  (column 4 vs the CONVERGENCE_TEST criterion), the total
  energy (column 5), and the per-run iteration count (column 1)
  (PSEUDOCODE 12.5).
* ``_read_scf_threshold`` / ``_last_data_row`` -- the
  small parse helpers behind the harvest.
* ``run_structure`` -- now wired (C68(a)): it drives
  makeinput.build_run_dir then run_prepared (DESIGN 6.3.6),
  verified here with both monkeypatched.
* ``ImagoResult.success`` / ``_build_result`` -- the result
  object's derived state.

conftest.py's ``SCRIPTS_DIR`` insertion lets us import
``imago`` directly without installing the package.
"""

import os
from types import SimpleNamespace

import pytest

import imago
from imago import RunStatus, ImagoError, ImagoResult


# Pure-computation / temp-file unit tests -- no Fortran
# binaries, no full imago run, no $IMAGO_RC.
pytestmark = pytest.mark.unit


def _settings(edge="gs", job_name="scf", job_id=0,
              basis_scf="fb", basis_pscf="no"):
    """A stand-in for ScriptSettings carrying only the fields
    the pure helpers read.  Avoids needing $IMAGO_RC, which a
    real ScriptSettings construction requires."""
    return SimpleNamespace(
        edge=edge, job_name=job_name, job_id=job_id,
        basis_scf=basis_scf, basis_pscf=basis_pscf,
    )


# --------------------------------------------------------------
#  project_home_outputs (PSEUDOCODE 12.2)
# --------------------------------------------------------------

def test_outputs_scf_only():
    """A plain SCF emits the three SCF-always keys plus out,
    using the SCF basis tag, and no property key.  It also
    advertises the makeinput-written inputs/ artifacts -- the
    site-identity map and the expanded full-cell structure the
    reduce-fingerprint harvest reads (DESIGN 5.7 / C60)."""
    out = imago.project_home_outputs(_settings())
    assert out["scfV"] == "gs_scfV-fb.dat"
    assert out["energy"] == "gs_enrg-fb.dat"
    assert out["iteration"] == "gs_iter-fb.dat"
    assert out["out"] == "gs_scf-fb.out"
    assert out["datSkl_map"] == "inputs/datSkl.map"
    assert out["structure"] == "inputs/imago.fract-mi"
    assert "property" not in out
    assert "loen" not in out


def test_outputs_postscf_bond_uses_pscf_basis():
    """A 200-series job tags its files with the post-SCF basis
    and adds the property key for its property tag."""
    s = _settings(job_name="pscf+bond", job_id=202,
                  basis_scf="fb", basis_pscf="mb")
    out = imago.project_home_outputs(s)
    assert out["scfV"] == "gs_scfV-mb.dat"
    assert out["property"] == "gs_bond-mb.t"


def test_outputs_scf_no_omits_iteration():
    """A post-SCF property pass with no SCF (basis_scf == 'no')
    must not advertise the SCF-always keys, so the harvester
    will not read a stale iteration file."""
    s = _settings(job_name="pscf+dos", job_id=201,
                  basis_scf="no", basis_pscf="fb")
    out = imago.project_home_outputs(s)
    assert "iteration" not in out
    assert "scfV" not in out
    assert out["out"] == "gs_pscf+dos-fb.out"


def test_outputs_loen_key():
    """The local-environment job (311) adds a loen key and uses
    the fixed -fb basis tag of the 300-series."""
    s = _settings(job_name="loen", job_id=311,
                  basis_scf="no", basis_pscf="fb")
    out = imago.project_home_outputs(s)
    assert out["loen"] == "gs_loen-fb.plot"


# --------------------------------------------------------------
#  reconcile: the loen job is standalone (DESIGN 5.10.2, BUG-025)
# --------------------------------------------------------------
def _reconcile(job=None, scf_basis=None, pscf_basis=None):
    """Run ScriptSettings.reconcile on a hand-built argparse-shaped
    namespace, bypassing the rc-file constructor ($IMAGO_RC is not
    needed by reconcile itself).  Returns the settings object."""
    # time_limit and verboseness are the two per-run controls of the
    #   engine process; None is "not asked for" (PSEUDOCODE 48.4).
    args = SimpleNamespace(scf_basis=scf_basis,
                           pscf_basis=pscf_basis,
                           serialxyz=False, valgrind=False,
                           time_limit=None, verboseness=None)
    for name in imago.JOB_DEFS:
        setattr(args, name, None)
    if job is not None:
        setattr(args, job, "gs")
    settings = imago.ScriptSettings.__new__(imago.ScriptSettings)
    imago.ScriptSettings.reconcile(settings, args)
    return settings


def test_bare_loen_runs_no_scf_and_no_pscf_pass():
    """loen reads geometry only, so bare -loen must hand imago
    basis codes of 0 and 0: no SCF pass, no post-SCF pass.  (An
    SCF basis alone made loen's input reader index by a zero
    post-SCF code -- BUG-025.)"""
    s = _reconcile(job="loen")
    assert s.job_id == 311
    assert (s.basis_scf, s.basis_pscf) == ("no", "no")
    assert (s.basis_code_scf, s.basis_code_pscf) == (0, 0)


@pytest.mark.parametrize("scf_basis,pscf_basis",
                         [("fb", None), (None, "fb"), ("mb", "fb")])
def test_loen_refuses_any_basis(scf_basis, pscf_basis):
    """Combining -loen with an SCF or post-SCF basis is refused
    before anything runs, naming the remedy."""
    with pytest.raises(SystemExit) as exit_info:
        _reconcile(job="loen", scf_basis=scf_basis,
                   pscf_basis=pscf_basis)
    assert "standalone" in str(exit_info.value)


def test_loen_explicit_no_no_is_accepted():
    """The producer's historical form, -loen -scf no, stays valid:
    both bases are 'no' either way."""
    s = _reconcile(job="loen", scf_basis="no")
    assert (s.basis_scf, s.basis_pscf) == ("no", "no")


# --------------------------------------------------------------
#  _read_scf_threshold / _last_data_row (12.5)
# --------------------------------------------------------------

def test_read_scf_threshold(tmp_path):
    """The criterion is the value on the line right after the
    CONVERGENCE_TEST label."""
    p = tmp_path / "imago.dat"
    p.write_text("OTHER\nCONVERGENCE_TEST\n  1.0e-4\nMORE\n")
    assert imago._read_scf_threshold(str(p)) == 1.0e-4


def test_read_scf_threshold_missing(tmp_path):
    """A missing label raises ImagoError naming the file."""
    p = tmp_path / "imago.dat"
    p.write_text("NO LABEL HERE\n")
    with pytest.raises(ImagoError):
        imago._read_scf_threshold(str(p))


def test_last_data_row_skips_trailing_blanks(tmp_path):
    """The last *non-empty* line wins, split into fields."""
    p = tmp_path / "iter.dat"
    p.write_text("a b\n1 2 3\n\n  \n")
    assert imago._last_data_row(str(p)) == ["1", "2", "3"]


def test_last_data_row_empty(tmp_path):
    """An all-blank file yields None."""
    p = tmp_path / "iter.dat"
    p.write_text("\n  \n")
    assert imago._last_data_row(str(p)) is None


# --------------------------------------------------------------
#  _harvest_result (PSEUDOCODE 12.5)
# --------------------------------------------------------------

def _make_run_dir(tmp_path, last_delta, threshold=1.0e-4):
    """Build a fake converged-or-not run directory with an
    imago.dat carrying the criterion and a gs_iter-fb.dat whose
    final row has the given convergence delta in column 4."""
    (tmp_path / "imago.dat").write_text(
        f"CONVERGENCE_TEST\n  {threshold}\n")
    (tmp_path / "gs_iter-fb.dat").write_text(
        "# iter c2 c3 delta energy\n"
        "1 0.0 0.0 0.01 -10.0\n"
        f"2 0.0 0.0 {last_delta} -10.5\n")
    return tmp_path


def test_read_labeled_ints_tag_then_value(tmp_path):
    """The labeled-record helpers read imago's tag/value form --
    the tag alone on one line, the value on the next -- matching
    RESOLVED_KP_MESH as imago writes it (PSEUDOCODE 4d.5 / 12.5).
    List-directed output leaves leading whitespace, so the value
    line is tokenized, not column-sliced."""
    out = tmp_path / "gs_scf-fb.out"
    out.write_text(
        " KPOINT_STYLE_CODE\n               2\n"
        " RESOLVED_KP_MESH\n           4           2           3\n"
        " RESOLVED_KP_COUNT\n          24\n")
    assert imago._read_labeled_ints(
        str(out), "RESOLVED_KP_MESH", 3) == [4, 2, 3]
    assert imago._read_labeled_int(
        str(out), "RESOLVED_KP_COUNT") == 24
    # An absent tag, and a substring that is not a whole-line
    # match, both read as None.
    assert imago._read_labeled_int(str(out), "RESOLVED_KP_NONE") \
        is None


def test_harvest_reads_resolved_mesh(tmp_path):
    """_harvest_result recovers the resolved mesh from the SCF
    output's RESOLVED_KP_* records into ImagoResult (DESIGN
    6.1.2), where the k-density guard later reads it."""
    d = _make_run_dir(tmp_path, last_delta="0.00005")
    (tmp_path / "gs_scf-fb.out").write_text(
        " RESOLVED_KP_MESH\n           4           2           3\n"
        " RESOLVED_KP_COUNT\n          24\n")
    r = imago._harvest_result(str(d), "/tmp/x", _settings(),
                              1.0, reused=False)
    assert r.kpoint_mesh == [4, 2, 3]
    assert r.kpoint_count == 24


def test_harvest_absent_mesh_is_none(tmp_path):
    """No RESOLVED_KP_* records (an explicit-list run or older
    binary) leaves both mesh fields None, keeping the guard
    inert (PSEUDOCODE 15.7)."""
    d = _make_run_dir(tmp_path, last_delta="0.00005")
    (tmp_path / "gs_scf-fb.out").write_text(" some other output\n")
    r = imago._harvest_result(str(d), "/tmp/x", _settings(),
                              1.0, reused=False)
    assert r.kpoint_mesh is None
    assert r.kpoint_count is None


def test_harvest_converged(tmp_path):
    """Final delta below the criterion => CONVERGED, with the
    iteration count (col 1) and total energy (col 5) read off
    the same last row."""
    d = _make_run_dir(tmp_path, last_delta="0.00005")
    r = imago._harvest_result(str(d), "/tmp/x", _settings(),
                              1.23, reused=False)
    assert r.status is RunStatus.CONVERGED
    assert r.success is True
    assert r.converged is True
    assert r.scf_iterations == 2
    assert abs(r.total_energy - (-10.5)) < 1e-12
    assert r.outputs["iteration"].endswith("gs_iter-fb.dat")
    assert r.runtime_seconds == 1.23
    # The 5-column fixture predates the gap/magnetization
    # columns; the length-gated reads leave the new fields None.
    assert r.total_magnetization is None
    assert r.gap_ev is None
    assert r.gap_kind is None


def test_harvest_not_converged(tmp_path):
    """Final delta above the criterion => NOT_CONVERGED, but
    the run still completed so the count/energy are read."""
    d = _make_run_dir(tmp_path, last_delta="0.005")
    r = imago._harvest_result(str(d), "/tmp/x", _settings(),
                              1.0, reused=False)
    assert r.status is RunStatus.NOT_CONVERGED
    assert r.success is False
    assert r.converged is False
    assert r.scf_iterations == 2


def test_harvest_no_scf_is_converged(tmp_path):
    """With no iteration output (a -scf no property pass) there
    is nothing to converge, so a clean run reports CONVERGED
    with no iteration count."""
    s = _settings(job_name="pscf+dos", job_id=201,
                  basis_scf="no", basis_pscf="fb")
    r = imago._harvest_result(str(tmp_path), "/tmp/x", s,
                              0.5, reused=False)
    assert r.status is RunStatus.CONVERGED
    assert r.scf_iterations is None
    assert r.total_energy is None


def test_harvest_reads_gap_and_magnetization(tmp_path):
    """The fixed 8-column iteration row surfaces magnetization
    (col 6), the band gap (col 7, Hartree -> eV), and gap_kind
    (col 8 integer code)."""
    (tmp_path / "imago.dat").write_text(
        "CONVERGENCE_TEST\n  1.0e-4\n")
    # iter c2 c3 delta energy mag gap_hartree gap_code
    (tmp_path / "gs_iter-fb.dat").write_text(
        "# iter c2 c3 conv energy mag gap_ha gap_code\n"
        "1 0.0 0.0 0.01    -10.0 0.0 0.10 1\n"
        "2 0.0 0.0 0.00005 -10.5 1.5 0.10 1\n")
    r = imago._harvest_result(str(tmp_path), "/tmp/x",
                              _settings(), 1.0, reused=False)
    assert r.converged is True
    assert r.total_energy == pytest.approx(-10.5)
    assert r.total_magnetization == pytest.approx(1.5)
    assert r.gap_ev == pytest.approx(0.10 * 27.21138386)
    assert r.gap_kind == "direct"


def _write_fourteen_column_run(tmp_path, potential_change, verdict):
    """Build a run directory whose iteration file has the fourteen
    columns the engine writes: the eight older ones, the five changes
    since the previous iteration (energy, density, site charge, cell
    moment, type moment), and the engine's own verdict last.  The
    limit of the potential in imago.dat is 1.0e-4, followed by the
    three newer limits as makeinput writes them."""
    (tmp_path / "imago.dat").write_text(
        "CONVERGENCE_TEST\n  1.0e-4\n"
        "CONVERGENCE_TEST__ENERGY\n1e-08\n"
        "CONVERGENCE_TEST__DENSITY\n0.0\n"
        "CONVERGENCE_TEST__SPIN\n0.0\n")
    (tmp_path / "gs_iter-fb.dat").write_text(
        "# iter c2 c3 conv energy mag gap_ha gap_code dE dRho dQ dM "
        "dMt conv\n"
        "1 0.0 0.0 0.01 -10.0 0.0 0.10 1 "
        "-1.0E+00 -1.0E+00 -1.0E+00 0.0E+00 0.0E+00 0\n"
        f"2 0.0 0.0 {potential_change} -10.5 0.0 0.10 1 "
        f"2.0E-06 3.0E-05 4.0E-04 0.0E+00 0.0E+00 {verdict}\n")


def test_harvest_takes_the_engines_verdict_not_converged(tmp_path):
    """The change of the potential (column 4) is below its limit,
    but the engine was also held to a limit on the energy and says
    the run did NOT converge (column 14 is 0).  The engine's word
    is taken: judging by column 4 alone would call this converged."""
    _write_fourteen_column_run(tmp_path, potential_change=0.00005,
                               verdict=0)
    r = imago._harvest_result(str(tmp_path), "/tmp/x",
                              _settings(), 1.0, reused=False)
    assert r.converged is False
    assert r.status is RunStatus.NOT_CONVERGED
    assert r.scf_threshold == pytest.approx(1.0e-4)
    assert r.total_energy == pytest.approx(-10.5)


def test_harvest_takes_the_engines_verdict_converged(tmp_path):
    """The other way round: column 14 says converged while column 4
    is above the potential's limit (as when the potential's limit
    is not the one required).  The engine's word is taken."""
    _write_fourteen_column_run(tmp_path, potential_change=0.01,
                               verdict=1)
    r = imago._harvest_result(str(tmp_path), "/tmp/x",
                              _settings(), 1.0, reused=False)
    assert r.converged is True
    assert r.status is RunStatus.CONVERGED


def test_read_scf_threshold_with_the_newer_limits(tmp_path):
    """The three newer entries carry the text CONVERGENCE_TEST in
    their labels.  They come after the potential's entry, and the
    reader takes the first match, so it still returns the
    potential's limit and not one of theirs."""
    _write_fourteen_column_run(tmp_path, potential_change=0.01,
                               verdict=0)
    assert imago._read_scf_threshold(
        str(tmp_path / "imago.dat")) == pytest.approx(1.0e-4)


def test_harvest_gap_kind_metal_code_zero(tmp_path):
    """gap_kind code 0 maps to 'none' (a metal); a 0.0-Hartree
    gap converts to 0.0 eV."""
    (tmp_path / "imago.dat").write_text(
        "CONVERGENCE_TEST\n  1.0e-4\n")
    (tmp_path / "gs_iter-fb.dat").write_text(
        "1 0.0 0.0 0.00001 -5.0 0.0 0.0 0\n")
    r = imago._harvest_result(str(tmp_path), "/tmp/x",
                              _settings(), 1.0, reused=False)
    assert r.gap_kind == "none"
    assert r.gap_ev == pytest.approx(0.0)
    assert r.total_magnetization == pytest.approx(0.0)


# --------------------------------------------------------------
#  Result object and entry-point contracts
# --------------------------------------------------------------

def test_build_result_failed():
    """_build_result yields a FAILED result that is not a
    success and carries the message."""
    r = imago._build_result(
        RunStatus.FAILED, "/run", "/tmp", _settings(), 2.0,
        message="boom")
    assert isinstance(r, ImagoResult)
    assert r.status is RunStatus.FAILED
    assert r.success is False
    assert r.message == "boom"
    assert r.scf_iterations is None


def test_success_only_for_converged():
    """success is True only for CONVERGED, not SKIPPED."""
    base = dict(run_dir="/r", temp_dir="/t",
                job=imago.JobIdentity("gs", "scf", "fb", "no"),
                runtime_seconds=0.0)
    assert ImagoResult(status=RunStatus.CONVERGED,
                       **base).success is True
    assert ImagoResult(status=RunStatus.SKIPPED,
                       **base).success is False
    assert ImagoResult(status=RunStatus.NOT_CONVERGED,
                       **base).success is False


def test_run_structure_builds_then_runs(tmp_path, monkeypatch):
    """structure-and-options mode now drives makeinput to build
    the run directory, then runs it as a prepared directory
    (DESIGN 6.3.6, C68(a)).  run_structure must call
    makeinput.build_run_dir and then run_prepared, in that order,
    forwarding the result of the run."""
    import makeinput
    order = []

    def fake_build(structure, options, run_dir):
        order.append(("build", structure, run_dir))
        return run_dir

    def fake_run_prepared(run_dir, settings=None):
        order.append(("run", run_dir))
        return "the-result"

    monkeypatch.setattr(makeinput, "build_run_dir", fake_build)
    monkeypatch.setattr(imago, "run_prepared", fake_run_prepared)

    # An explicit settings object is passed so the from_options
    #   default path (which builds a real ScriptSettings, needing
    #   $IMAGO_RC) is not exercised here.
    result = imago.run_structure("s.skl", {}, str(tmp_path),
                                 settings=_settings())
    assert result == "the-result"
    assert [step[0] for step in order] == ["build", "run"]
    assert order[0][1] == "s.skl"           # structure forwarded
    assert order[1][1] == str(tmp_path)     # run_dir forwarded


def test_run_prepared_missing_dir_raises():
    """A missing run directory is a contract fault.  An
    explicit settings object is passed so the check is
    exercised without needing $IMAGO_RC (the default
    settings=None path builds a real ScriptSettings)."""
    with pytest.raises(ImagoError):
        imago.run_prepared("/no/such/run/dir/at/all",
                           settings=_settings())


# --------------------------------------------------------------
#  Refusal of the force jobs (PSEUDOCODE 12.4)
# --------------------------------------------------------------

@pytest.mark.parametrize("job_name, job_id", [
    ("scf+force", 109), ("pscf+force", 209)])
def test_force_jobs_are_refused(tmp_path, monkeypatch,
                                job_name, job_id):
    """The engine cannot compute forces, so a run that asks for
    them is refused with a plain message before anything is
    staged: the run directory stays empty and no scratch
    directory is made."""
    scratch = tmp_path / "scratch"
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    monkeypatch.setenv("IMAGO_TEMP", str(scratch))
    monkeypatch.setenv("IMAGO_BIN", str(tmp_path / "bin"))
    with pytest.raises(ImagoError, match="cannot compute forces"):
        imago.run_prepared(str(run_dir), settings=_settings(
            job_name=job_name, job_id=job_id))
    assert list(run_dir.iterdir()) == []
    assert not scratch.exists()


def test_other_jobs_are_not_refused_as_force_jobs(
        tmp_path, monkeypatch):
    """The refusal reads the kind of job from the last two digits
    of the job ID. A job of another kind passes that check and
    fails later for its own reason: here, an empty run directory
    with no input file."""
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    monkeypatch.setenv("IMAGO_TEMP", str(tmp_path / "scratch"))
    monkeypatch.setenv("IMAGO_BIN", str(tmp_path / "bin"))
    with pytest.raises(ImagoError, match="holds no"):
        imago.run_prepared(str(run_dir), settings=_settings(
            job_name="pscf+sybd", job_id=208))
