## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the two per-run controls ``imago.py`` has over the
engine process it starts: a time limit and the engine's verboseness
(PSEUDOCODE 48.4; DESIGN 22.8).

No real engine is run.  A small shell script stands in for it, so
that what is tested is the part ``imago.py`` owns: reading the two
settings, starting the engine with the right environment, stopping
all of it at the limit, and reporting that as an outcome of its own.
"""

import io
import os
import stat
import time
import types

import pytest

import imago

pytestmark = pytest.mark.unit


# ==============================================================
#  Reading a time limit
# ==============================================================

@pytest.mark.parametrize("text, seconds", [
    ("1-12:00:00", 129600.0),     # days, the scheduler's form
    ("0-00:30:00", 1800.0),
    ("02:30:00", 9000.0),         # hours:minutes:seconds
    ("45:00", 2700.0),            # minutes:seconds
    ("90", 90.0),                 # seconds
    (" 90 ", 90.0),               # stray blanks are harmless
    (120, 120.0),                 # a caller that holds seconds
    (0.5, 0.5),
])
def test_time_limit_forms(text, seconds):
    assert imago.checked_time_limit(text) == seconds


def test_no_time_limit_stays_none():
    assert imago.checked_time_limit(None) is None


@pytest.mark.parametrize("text", [
    "",                 # nothing
    "soon",             # not a time
    "1:2:3:4",          # four clock fields: days need the hyphen
    "1-30:00",          # days with a shortened clock
    "1-2-03:04:05",     # two hyphens
    "-1:00",            # a sign
    "1.5:00",           # a fraction inside a field
    "00:00:00",         # no time at all
    "0",
    0, -5, True,
    float("inf"), float("nan"),
])
def test_time_limit_refused(text):
    # A limit that cannot be understood must not become "no limit".
    with pytest.raises(imago.ImagoError):
        imago.checked_time_limit(text)


# ==============================================================
#  Reading a verboseness
# ==============================================================

def test_verboseness_is_rebuilt_from_its_words():
    assert imago.checked_verboseness("normal,detail") == (
        "normal,detail")
    assert imago.checked_verboseness(" normal , detail ") == (
        "normal,detail")
    assert imago.checked_verboseness("none") == "none"
    assert imago.checked_verboseness(None) is None


@pytest.mark.parametrize("text", [
    "", "normal,", "Normal", "normal detail", "normal;rm",
    "normal,de tail", "normal\ndetail", "$(date)"])
def test_verboseness_refused(text):
    with pytest.raises(imago.ImagoError):
        imago.checked_verboseness(text)


def test_both_settings_reach_the_run_settings(monkeypatch, tmp_path):
    # Through the callable API (the path kaleidoscope uses): the two
    #   keys are imago's, so a wingbeat routes them here.
    assert {"time_limit", "verboseness"} <= imago.OPTION_KEYS
    rc_dir = os.environ.get("IMAGO_RC")
    if not rc_dir:
        pytest.skip("$IMAGO_RC is not set")
    settings = imago.ScriptSettings.from_options(
        {"time_limit": "00:10:00", "verboseness": "normal,detail"})
    assert settings.time_limit == 600.0
    assert settings.verboseness == "normal,detail"
    plain = imago.ScriptSettings.from_options({})
    assert plain.time_limit is None
    assert plain.verboseness is None


# ==============================================================
#  Starting and stopping a stand-in engine
# ==============================================================

def _write_engine(bin_dir, body: str) -> None:
    """Write an executable shell script named ``engine`` to stand in
    for the Fortran program."""

    path = bin_dir / "engine"
    path.write_text("#!/bin/bash\n" + body)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


def _engine_settings(time_limit=None, verboseness=None):
    """The few settings ``execute_program`` reads.  Job id 0 is a
    plain SCF, which runs no secondary program after the engine."""

    return types.SimpleNamespace(
        job_id=0, time_limit=time_limit, verboseness=verboseness)


def _run_engine(tmp_path, monkeypatch, settings):
    """Call ``execute_program`` on the stand-in engine from a scratch
    directory, as ``_run_core`` does, and return what it wrote to the
    runtime file."""

    scratch = tmp_path / "scratch"
    scratch.mkdir(exist_ok=True)
    monkeypatch.chdir(scratch)
    runtime = io.StringIO()
    imago.execute_program(
        "", settings, imago.FileNames(), str(tmp_path / "bin"),
        "engine", "", "", 1, runtime)
    return runtime.getvalue()


def _is_running(pid: int) -> bool:
    """True while a process with this id still exists."""

    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    return True


def _wait_until_gone(pid: int, seconds: float = 5.0) -> bool:
    """Wait a short while for a process to disappear."""

    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        if not _is_running(pid):
            return True
        time.sleep(0.05)
    return not _is_running(pid)


@pytest.fixture
def engine_bin(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    return bin_dir


## A well-behaved engine: says what it was told, leaves the success
##   file, and ends.
_QUICK_ENGINE = (
    'echo "verboseness=[${IMAGO_VERBOSENESS-unset}]"\n'
    "touch fort.2\n")

## An engine that never finishes, with a child of its own, as a
##   launcher has the engine for a child.  Both record their ids.
_ENDLESS_ENGINE = (
    "sleep 300 &\n"
    "echo $! > child.pid\n"
    "echo $$ > self.pid\n"
    "wait\n")


def test_unlimited_run_is_unchanged(tmp_path, monkeypatch, engine_bin):
    _write_engine(engine_bin, _QUICK_ENGINE)
    monkeypatch.delenv("IMAGO_VERBOSENESS", raising=False)
    text = _run_engine(tmp_path, monkeypatch, _engine_settings())
    # With neither option the engine sees the caller's environment.
    assert "verboseness=[unset]" in text
    # The success file was found and consumed, as always.
    assert not (tmp_path / "scratch" / "fort.2").exists()


def test_environment_verboseness_passes_through(
        tmp_path, monkeypatch, engine_bin):
    _write_engine(engine_bin, _QUICK_ENGINE)
    monkeypatch.setenv("IMAGO_VERBOSENESS", "none")
    text = _run_engine(tmp_path, monkeypatch, _engine_settings())
    assert "verboseness=[none]" in text


def test_verboseness_reaches_only_the_engine(
        tmp_path, monkeypatch, engine_bin):
    _write_engine(engine_bin, _QUICK_ENGINE)
    monkeypatch.setenv("IMAGO_VERBOSENESS", "none")
    text = _run_engine(
        tmp_path, monkeypatch,
        _engine_settings(verboseness="normal,detail"))
    assert "verboseness=[normal,detail]" in text
    # The caller's own environment is as it was: a worker that runs
    #   many calculations is not changed by one of them.
    assert os.environ["IMAGO_VERBOSENESS"] == "none"


def test_run_under_its_limit_is_unaffected(
        tmp_path, monkeypatch, engine_bin):
    _write_engine(engine_bin, _QUICK_ENGINE)
    text = _run_engine(
        tmp_path, monkeypatch, _engine_settings(time_limit=30.0))
    assert "stopped at the time limit" not in text
    assert not (tmp_path / "scratch" / "fort.2").exists()


def test_run_over_its_limit_is_stopped_whole(
        tmp_path, monkeypatch, engine_bin):
    _write_engine(engine_bin, _ENDLESS_ENGINE)
    started = time.monotonic()
    runtime = io.StringIO()
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    monkeypatch.chdir(scratch)
    with pytest.raises(imago.EngineTimeLimit) as limit:
        imago.execute_program(
            "", _engine_settings(time_limit=1.0),
            imago.FileNames(), str(engine_bin), "engine", "", "",
            1, runtime)
    elapsed = time.monotonic() - started
    assert limit.value.seconds == 1.0
    # Stopped at the limit, well inside the limit plus the grace.
    assert 1.0 <= elapsed < 1.0 + imago.TIME_LIMIT_GRACE_SECONDS
    # The engine AND the process it started are both gone: stopping
    #   only the first would leave the real work running.
    self_pid = int((scratch / "self.pid").read_text())
    child_pid = int((scratch / "child.pid").read_text())
    assert _wait_until_gone(self_pid)
    assert _wait_until_gone(child_pid)
    assert "Engine stopped at the time limit of 1 s." in (
        runtime.getvalue())


def test_engine_that_ignores_the_request_is_forced(
        tmp_path, monkeypatch, engine_bin):
    # An engine that will not stop when asked is stopped anyway once
    #   the grace period has passed.
    _write_engine(engine_bin, "trap '' TERM\n" + _ENDLESS_ENGINE)
    monkeypatch.setattr(imago, "TIME_LIMIT_GRACE_SECONDS", 1)
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    monkeypatch.chdir(scratch)
    with pytest.raises(imago.EngineTimeLimit):
        imago.execute_program(
            "", _engine_settings(time_limit=1.0),
            imago.FileNames(), str(engine_bin), "engine", "", "",
            1, io.StringIO())
    assert _wait_until_gone(int((scratch / "self.pid").read_text()))
    assert _wait_until_gone(int((scratch / "child.pid").read_text()))


# ==============================================================
#  The outcome a caller sees
# ==============================================================

def test_time_limit_becomes_a_timed_out_result(
        tmp_path, monkeypatch):
    """``_run_core`` turns the engine's time limit into a TIMED_OUT
    result, releases the run directory's lock and closes the runtime
    file with its completion marker.  Everything around the engine
    is replaced by stand-ins; only the outcome handling is real."""

    run_dir = tmp_path / "run"
    (run_dir / "inputs").mkdir(parents=True)
    (run_dir / "imago.dat").write_text("stand-in\n")
    temp = tmp_path / "temp"
    temp.mkdir()
    monkeypatch.setenv("IMAGO_TEMP", str(tmp_path))
    monkeypatch.setenv("IMAGO_BIN", str(tmp_path))

    monkeypatch.setattr(
        imago, "init_directories",
        lambda fn: (str(run_dir), str(run_dir / "inputs"),
                    str(temp)))
    monkeypatch.setattr(
        imago, "init_exes", lambda settings, fn, inputs: (
            "imago", "", ""))
    monkeypatch.setattr(
        imago, "xc_code_spin", lambda proj_home, inputs, fn: 1)
    monkeypatch.setattr(
        imago, "manage_input", lambda *args, **kwargs: None)

    def engine_runs_out_of_time(*args, **kwargs):
        raise imago.EngineTimeLimit(5.0)

    monkeypatch.setattr(
        imago, "execute_program", engine_runs_out_of_time)

    def output_must_not_be_collected(*args, **kwargs):
        raise AssertionError(
            "manage_output was called after a time limit")

    monkeypatch.setattr(
        imago, "manage_output", output_must_not_be_collected)

    settings = types.SimpleNamespace(
        edge="gs", job_name="scf", job_id=0,
        basis_scf="fb", basis_pscf="no",
        basis_code_scf=2, basis_code_pscf=0,
        qn_n=0, qn_l=0, serialxyz=False)
    start_dir = os.getcwd()
    result = imago._run_core(str(run_dir), settings)

    assert result.status is imago.RunStatus.TIMED_OUT
    assert result.status.value == "timed_out"
    assert not result.success
    assert "time limit of 5 s" in result.message
    # The lock is released, so the directory can be run again.
    assert not (temp / imago.LOCK_FILE).exists()
    # The runtime file was closed properly.
    runtime_text = (run_dir / imago.RUNTIME_FILE).read_text()
    assert imago.COMPLETION_MARKER in runtime_text
    # And the caller is back where it started.
    assert os.getcwd() == start_dir


def test_default_wingbeat_counts_a_time_limit_as_not_completed():
    # kaleidoscope reuses only a unit that COMPLETED, so a run that
    #   was stopped at its limit is launched again at the next
    #   dispatch -- which is how a longer limit is applied (DESIGN
    #   22.8).  The default wingbeat names the statuses that count
    #   as completed; TIMED_OUT must not be among them.
    import inspect
    from kaleidoscope import wingbeats
    source = inspect.getsource(wingbeats.ImagoWingbeat.run)
    assert "RunStatus.TIMED_OUT" not in source
    assert "RunStatus.CONVERGED" in source
