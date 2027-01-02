## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the part of a near-edge (XANES/ELNES) calculation that
``imago.py`` owns (PSEUDOCODE 80.3; DESIGN 49.4, 49.6).

A near-edge spectrum needs two electronic states of one cell: the
ground state, which supplies the initial (core) state of each
transition, and the state with a core hole, which supplies the final
(empty) states.  ``imago.py -pacs <edge>`` therefore runs four engine
calls, and between them writes the energy of the edge (the difference
of the two total energies) into ``imago.dat``.

No engine is run here.  What is tested is the bookkeeping: the
settings each of the four steps is started with, the rule that
decides whether a self-consistent cycle is already done, the order
in which the steps are issued, and the function that writes the edge
energy.
"""

import io
import os

import pytest

import imago

pytestmark = pytest.mark.unit


# The heading of an iteration file and one line of it, in the layout
#   the engine writes: column 5 is the total energy in hartree and
#   column 14 is the engine's verdict (1 when the cycle converged).
ITERATION_HEADING = (
    " Iter.  Occ._Energy     El._Error   Convergence    "
    "Total_Energy(au)      Mag._Mom.          Gap(au)  Gap_Kind"
    "        dE(au)    dRho(mesh) dCharge(site) dMoment(cell) "
    "dMoment(type) Conv\n"
)


def iteration_line(number, total_energy, verdict):
    """One line of an iteration file with the given iteration
    number, total energy (hartree) and convergence verdict."""
    return (
        f"{number:5d}   -0.40524041   -0.37741732    0.27132868"
        f"  {total_energy:18.8f}        0.00000000        0.00000000"
        "   0   4.15966E-01   1.32974E-02   5.76772E-01"
        f"   0.00000E+00   0.00000E+00 {verdict}\n"
    )


def write_iteration_file(path, total_energy, verdict=1):
    """Write an iteration file of two iterations whose last line has
    the given total energy and verdict."""
    with open(path, 'w') as handle:
        handle.write(ITERATION_HEADING)
        handle.write(iteration_line(1, total_energy + 0.5, 0))
        handle.write(iteration_line(2, total_energy, verdict))


# An imago.dat cut down to the block that update_pacs reads, with a
#   line before it and a block after it so that a test can see that
#   nothing else in the file is disturbed.  The orbital lines are
#   those makeinput writes for a silicon target atom.
IMAGO_DAT_HEAD = (
    "TITLE\n"
    "a test cell\n"
    "PACS_INPUT_DATA\n"
    "2                       ! Excited atom number\n"
    "0.01 0.5               ! PACS delta Energy, PACS sigma factor\n"
    "5.0 50.0               ! Energy slack before onset, energy window\n"
    "3                    ! Number of possible core orbitals to excite\n"
)
IMAGO_DAT_TAIL = (
    "OPTC_INPUT_DATA\n"
    "45                    ! OPTC energy cutoff\n"
)


def write_imago_dat(run_dir, edge_energy_1s="-1"):
    """Write the cut-down imago.dat into run_dir, with the given
    text in the edge-energy field of the 1s line."""
    path = os.path.join(str(run_dir), "imago.dat")
    with open(path, 'w') as handle:
        handle.write(IMAGO_DAT_HEAD)
        handle.write(f"1 0 1 1 {edge_energy_1s} "
                     "! QN_n QN_l Init1 Init2 TEDiff\n")
        handle.write("2 0 2 2 -1 ! QN_n QN_l Init1 Init2 TEDiff\n")
        handle.write("2 1 3 5 -1 ! QN_n QN_l Init1 Init2 TEDiff\n")
        handle.write(IMAGO_DAT_TAIL)
    return path


def near_edge_settings(**options):
    """Settings of a near-edge request at the 1s edge, built the way
    a calling program builds them."""
    request = {"job": "pacs", "edge": "1s"}
    request.update(options)
    return imago.ScriptSettings.from_options(request)


# ==============================================================
#  The settings of the four steps
# ==============================================================

def test_step_settings_replace_state_job_and_bases():
    settings = near_edge_settings(time_limit="90")
    step = imago.step_settings(
        settings, "gs", imago.WAVE_FUNCTION_JOB, "no", "eb")

    assert (step.edge, step.qn_n, step.qn_l) == ("gs", 0, 0)
    assert (step.job_id, step.job_name) == (200, "pscf")
    assert (step.basis_scf, step.basis_code_scf) == ("no", 0)
    assert (step.basis_pscf, step.basis_code_pscf) == ("eb", 3)

    # Everything else is the user's.
    assert step.time_limit == settings.time_limit == 90.0


def test_step_settings_leave_the_request_untouched():
    settings = near_edge_settings()
    imago.step_settings(settings, "gs", (0, "scf"), "fb", "no")

    assert (settings.edge, settings.qn_n, settings.qn_l) \
        == ("1s", 1, 0)
    assert settings.job_id == imago.NEAR_EDGE_JOB_ID
    assert (settings.basis_scf, settings.basis_pscf) == ("fb", "eb")


def record_steps(monkeypatch, run_dir, settings, fail_at=None):
    """Run run_near_edge with the engine call replaced by a recorder.

    Returns the list of what was issued, in order: a tuple (edge,
    job number, SCF basis, post-SCF basis) for each engine call, and
    the string "edge energy" where update_pacs was called.  The call
    numbered fail_at (counting engine calls from 1) reports FAILED.
    """
    issued = []

    def fake_run_core(directory, step):
        issued.append((step.edge, step.job_id,
                       step.basis_scf, step.basis_pscf))
        calls = sum(1 for item in issued if item != "edge energy")
        status = (imago.RunStatus.FAILED if calls == fail_at
                  else imago.RunStatus.CONVERGED)
        return imago._build_result(
            status, directory, None, step, 0.0)

    def fake_update_pacs(edge, scf_basis, fn, proj_home, runtime_fh):
        issued.append("edge energy")

    monkeypatch.setattr(imago, "_run_core", fake_run_core)
    monkeypatch.setattr(imago, "update_pacs", fake_update_pacs)
    result = imago.run_near_edge(str(run_dir), settings)
    return issued, result


def test_four_steps_in_order_with_default_bases(tmp_path, monkeypatch):
    issued, result = record_steps(
        monkeypatch, tmp_path, near_edge_settings())

    assert issued == [
        ("gs", 0, "fb", "no"),       # 1: ground state, cycle
        ("1s", 0, "fb", "no"),       # 2: core hole, cycle
        "edge energy",
        ("gs", 200, "no", "eb"),     # 3: ground state, wave functions
        ("1s", 205, "no", "eb"),     # 4: core hole, transitions
    ]
    assert result.status is imago.RunStatus.CONVERGED
    assert result.job.edge == "1s"


def test_four_steps_with_given_bases(tmp_path, monkeypatch):
    settings = near_edge_settings(scf_basis="mb", pscf_basis="fb")
    issued, _ = record_steps(monkeypatch, tmp_path, settings)

    assert issued == [
        ("gs", 0, "mb", "no"),
        ("1s", 0, "mb", "no"),
        "edge energy",
        ("gs", 200, "no", "fb"),
        ("1s", 205, "no", "fb"),
    ]


def test_a_failed_step_ends_the_request(tmp_path, monkeypatch):
    issued, result = record_steps(
        monkeypatch, tmp_path, near_edge_settings(), fail_at=2)

    # The core-hole cycle failed: no edge energy, no post-SCF step.
    assert issued == [("gs", 0, "fb", "no"), ("1s", 0, "fb", "no")]
    assert result.status is imago.RunStatus.FAILED
    assert result.job.edge == "1s"


def test_converged_cycles_are_not_repeated(tmp_path, monkeypatch):
    for edge in ("gs", "1s"):
        (tmp_path / f"{edge}_scfV-fb.dat").write_text("potential\n")
        write_iteration_file(tmp_path / f"{edge}_iter-fb.dat", -10.0)

    issued, _ = record_steps(
        monkeypatch, tmp_path, near_edge_settings())

    # The edge energy is still written: both cycles are done.
    assert issued == [
        "edge energy",
        ("gs", 200, "no", "eb"),
        ("1s", 205, "no", "eb"),
    ]


def test_a_second_edge_reuses_the_ground_state(tmp_path, monkeypatch):
    (tmp_path / "gs_scfV-fb.dat").write_text("potential\n")
    write_iteration_file(tmp_path / "gs_iter-fb.dat", -10.0)

    issued, _ = record_steps(
        monkeypatch, tmp_path, near_edge_settings(edge="2p"))

    assert issued == [
        ("2p", 0, "fb", "no"),
        "edge energy",
        ("gs", 200, "no", "eb"),
        ("2p", 205, "no", "eb"),
    ]


def test_ground_state_is_not_an_edge(tmp_path):
    with pytest.raises(imago.ImagoError, match="core edge"):
        imago.run_near_edge(
            str(tmp_path), near_edge_settings(edge="gs"))


@pytest.mark.parametrize("bases", [
    {"scf_basis": "no"}, {"pscf_basis": "no"},
])
def test_both_bases_are_needed(tmp_path, bases):
    with pytest.raises(imago.ImagoError, match="both"):
        imago.run_near_edge(
            str(tmp_path), near_edge_settings(**bases))


def test_run_prepared_sends_the_near_edge_job_to_four_steps(
        tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(
        imago, "run_near_edge",
        lambda run_dir, settings: seen.append(settings.job_id))
    imago.run_prepared(str(tmp_path), near_edge_settings())
    assert seen == [205]


def test_the_job_inside_the_scf_call_is_refused(tmp_path, monkeypatch):
    monkeypatch.setenv("IMAGO_TEMP", str(tmp_path))
    monkeypatch.setenv("IMAGO_BIN", str(tmp_path))
    settings = imago.ScriptSettings.from_options(
        {"job": "scfpacs", "edge": "1s"})
    with pytest.raises(imago.ImagoError, match="-scfpacs"):
        imago.run_prepared(str(tmp_path), settings)
    # Nothing was staged.
    assert os.listdir(str(tmp_path)) == []


# ==============================================================
#  Is a self-consistent cycle already done?
# ==============================================================

def ground_state_cycle():
    """Settings of step 1: the ground state's cycle in the FB basis."""
    return imago.step_settings(
        near_edge_settings(), "gs", (0, "scf"), "fb", "no")


def test_cycle_is_done_when_converged(tmp_path):
    (tmp_path / "gs_scfV-fb.dat").write_text("potential\n")
    write_iteration_file(tmp_path / "gs_iter-fb.dat", -10.0, 1)
    assert imago.cycle_is_done(str(tmp_path), ground_state_cycle())


def test_cycle_is_not_done_when_unconverged(tmp_path):
    (tmp_path / "gs_scfV-fb.dat").write_text("potential\n")
    write_iteration_file(tmp_path / "gs_iter-fb.dat", -10.0, 0)
    assert not imago.cycle_is_done(
        str(tmp_path), ground_state_cycle())


@pytest.mark.parametrize("missing", [
    "gs_scfV-fb.dat", "gs_iter-fb.dat",
])
def test_cycle_is_not_done_when_a_file_is_missing(tmp_path, missing):
    (tmp_path / "gs_scfV-fb.dat").write_text("potential\n")
    write_iteration_file(tmp_path / "gs_iter-fb.dat", -10.0, 1)
    os.remove(str(tmp_path / missing))
    assert not imago.cycle_is_done(
        str(tmp_path), ground_state_cycle())


def test_cycle_is_not_done_for_another_basis(tmp_path):
    # A converged cycle in the minimal basis says nothing about FB.
    (tmp_path / "gs_scfV-mb.dat").write_text("potential\n")
    write_iteration_file(tmp_path / "gs_iter-mb.dat", -10.0, 1)
    assert not imago.cycle_is_done(
        str(tmp_path), ground_state_cycle())


def test_cycle_is_not_done_with_only_a_heading(tmp_path):
    (tmp_path / "gs_scfV-fb.dat").write_text("potential\n")
    (tmp_path / "gs_iter-fb.dat").write_text(ITERATION_HEADING)
    assert not imago.cycle_is_done(
        str(tmp_path), ground_state_cycle())


# ==============================================================
#  Writing the edge energy
# ==============================================================

def run_update_pacs(run_dir, edge="1s"):
    """Call update_pacs on run_dir; return what it logged."""
    log = io.StringIO()
    imago.update_pacs(edge, "fb", imago.FileNames(),
                      str(run_dir), log)
    return log.getvalue()


def two_converged_cycles(run_dir, edge="1s"):
    """Iteration files of a ground state at -100 hartree and a
    core-hole state 70 hartree above it."""
    write_iteration_file(run_dir / "gs_iter-fb.dat", -100.0)
    write_iteration_file(run_dir / f"{edge}_iter-fb.dat", -30.0)


def test_unknown_edge_energy_is_written(tmp_path):
    two_converged_cycles(tmp_path)
    path = write_imago_dat(tmp_path)
    starting_dir = os.getcwd()

    log = run_update_pacs(tmp_path)

    lines = open(path).read().splitlines()
    fields = lines[7].split()
    assert fields[:4] == ["1", "0", "1", "1"]
    assert float(fields[4]) == pytest.approx(
        70.0 * imago.HARTREE_EV, abs=1e-6)
    assert fields[4] == f"{70.0 * imago.HARTREE_EV:.6f}"
    assert "Updated" in log

    # Nothing else in the file moved, and no work file is left.
    assert "\n".join(lines[:7]) + "\n" == IMAGO_DAT_HEAD
    assert lines[8] == "2 0 2 2 -1 ! QN_n QN_l Init1 Init2 TEDiff"
    assert lines[9] == "2 1 3 5 -1 ! QN_n QN_l Init1 Init2 TEDiff"
    assert "\n".join(lines[10:]) + "\n" == IMAGO_DAT_TAIL
    assert not os.path.exists(str(tmp_path / "pacs_temp"))

    # The working directory is where it was.
    assert os.getcwd() == starting_dir


def test_each_edge_writes_its_own_line(tmp_path):
    two_converged_cycles(tmp_path, edge="2p")
    path = write_imago_dat(tmp_path)

    run_update_pacs(tmp_path, edge="2p")

    lines = open(path).read().splitlines()
    assert lines[7].split()[4] == "-1"            # 1s untouched
    assert lines[8].split()[4] == "-1"            # 2s untouched
    fields = lines[9].split()
    assert fields[:4] == ["2", "1", "3", "5"]
    assert float(fields[4]) == pytest.approx(
        70.0 * imago.HARTREE_EV, abs=1e-6)


def test_edge_energy_given_by_hand_is_kept(tmp_path):
    two_converged_cycles(tmp_path)
    path = write_imago_dat(tmp_path, edge_energy_1s="1839.0")
    before = open(path).read()

    log = run_update_pacs(tmp_path)

    assert open(path).read() == before
    assert "kept" in log and "1839.0" in log


def test_an_edge_with_no_line_is_a_fault(tmp_path):
    two_converged_cycles(tmp_path, edge="3s")
    path = write_imago_dat(tmp_path)
    before = open(path).read()

    with pytest.raises(imago.ImagoError, match="no PACS_INPUT_DATA"):
        run_update_pacs(tmp_path, edge="3s")
    assert open(path).read() == before


@pytest.mark.parametrize("unconverged", ["gs", "1s"])
def test_an_unconverged_cycle_is_a_fault(tmp_path, unconverged):
    two_converged_cycles(tmp_path)
    write_iteration_file(
        tmp_path / f"{unconverged}_iter-fb.dat", -50.0, verdict=0)
    path = write_imago_dat(tmp_path)
    before = open(path).read()

    with pytest.raises(imago.ImagoError, match="not converged"):
        run_update_pacs(tmp_path)
    assert open(path).read() == before


def test_a_missing_iteration_file_is_a_fault(tmp_path):
    write_iteration_file(tmp_path / "gs_iter-fb.dat", -100.0)
    write_imago_dat(tmp_path)
    with pytest.raises(imago.ImagoError, match="Cannot open"):
        run_update_pacs(tmp_path)


def test_a_missing_input_file_is_a_fault(tmp_path):
    two_converged_cycles(tmp_path)
    with pytest.raises(imago.ImagoError, match="Cannot open"):
        run_update_pacs(tmp_path)


def test_a_damaged_block_is_a_fault(tmp_path):
    two_converged_cycles(tmp_path)
    path = os.path.join(str(tmp_path), "imago.dat")
    with open(path, 'w') as handle:
        handle.write(IMAGO_DAT_HEAD)
        handle.write("1 0 one 1 -1 ! QN_n QN_l Init1 Init2 TEDiff\n")
        handle.write("2 0 2 2 -1 ! QN_n QN_l Init1 Init2 TEDiff\n")
        handle.write("2 1 3 5 -1 ! QN_n QN_l Init1 Init2 TEDiff\n")
    with pytest.raises(imago.ImagoError, match="could not be read"):
        run_update_pacs(tmp_path)
