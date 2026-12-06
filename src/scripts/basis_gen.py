#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""basis_gen.py -- run a set of reference systems with a set of
fitted basis sets and tabulate what happened (DESIGN 22; PSEUDOCODE
48.6 to 48.11).

What this program is for
------------------------
A basis set for an element is made by fitting Gaussian functions to
the orbitals of the isolated atom (``interFit.py``).  The fit has
settings -- how far the valence orbitals are compressed, how small
the smallest exponent may be, and so on -- and the only way to learn
what a setting does to a real calculation is to run real
calculations with the basis it produces.  This program does that
part, and only that part:

    for each chosen reference system
        for each basis set to be tried
            for each cell volume asked for
                run one self-consistent calculation
                read what the engine reported
    write one table

It does not make a basis (the fitter does), it does not choose the
systems (a curation manifest declares them and tags the ones meant
for this work), and it does not judge a result.  A row of its table
says what was run and what came out; whether the outcome is good
enough is a question for the person reading the table.

The three things it reads
-------------------------
1. **A plan** (one TOML file, the only argument).  It names the
   manifests, says which tagged systems to take from them, lists the
   basis databases to try, and may set a time limit for each run and
   a list of volume scales.  ``load_plan`` documents every key.
2. **Curation manifests** (schema version 3).  A system takes part
   only if it carries the ``[reference_solid.basis_development]``
   table, whose four keys (``role``, ``cost_tier``,
   ``tests_basis_of``, ``chemical_setting``) are what the plan's
   ``[select]`` table chooses by.  The run settings -- functional,
   k-point density, convergence threshold -- are the manifest's.
3. **Fitted basis databases**, one directory for each basis tried,
   as ``interFit.py`` writes them: ``<db>/<el>/<el>.wf`` and the
   record of the fit, ``<db>/<el>/<el>.fit.toml``.

How the runs are made
---------------------
This program is a client of kaleidoscope, exactly as the producer of
the initial-potential database is.  Each (system, basis, volume) is
one kaleidoscope unit.  kaleidoscope dispatches the units (in this
process, or to the scheduler), and keeps every finished run, so that
running the same plan again launches only what is new or what did
not finish.  A run that was stopped at its time limit counts as not
finished: giving a longer limit and running again repeats that run
and no other.

What it writes
--------------
Under the workspace (by default a directory named after the plan,
beside the plan file):

    plan.toml         a copy of the plan as it was run
    structures/       the volume-scaled copies of structure files
                      (a structure fetched from the database is
                      kept in $IMAGO_DATA/curation/structures/,
                      shared with the potential database)
    prepare/          each unit's input files, built before dispatch
    wingbeats/        the run directories, one for each unit:
                      wingbeats/<system>/basis-<name>/vol-<scale>/
    results.toml      every row in full, for a program to read
    results.txt       one line for each run, for a person to read
"""

import argparse
import contextlib
import io
import math
import os
import re
import shutil
import sys
import tempfile
import tomllib
from dataclasses import dataclass, field
from datetime import datetime
from typing import Any

import imago
from curation_manifest import (
    ELEMENT_SYMBOLS, VALID_CHEMICAL_SETTINGS, VALID_COST_TIERS,
    VALID_ROLES, ReferenceSolid, load_manifest_v2, resolve_settings)
from kaleidoscope import (
    CalcUnit, Flight, KeyFields, KeyFile, dispatch, make_executor)
from kaleidoscope.cluster_config import resolve_dispatch
from kaleidoscope.workspace import emit_scalar, toml_line, unit_run_dir
from reference_runs import git_sha, make_run_options, prepare_units
from reference_structures import materialize_structure
from structure_control import StructureControl


# ============================================================
#  Constants
# ============================================================

# The one plan layout this program reads.
PLAN_VERSION = 1

# The layout of results.toml, for a program that reads it later.
RESULTS_VERSION = 1

# The keys a plan may hold, table by table.  A key that is not listed
#   is refused by name: a misspelt key that was quietly ignored would
#   run a different plan from the one its author believes was run.
PLAN_TOP_KEYS = frozenset(
    {"plan_version", "name", "manifests", "select", "basis", "run"})
PLAN_SELECT_KEYS = frozenset(
    {"role", "cost_tier", "tests_basis_of", "chemical_setting",
     "without_tests_basis_of", "without_chemical_setting"})
PLAN_BASIS_KEYS = frozenset({"name", "database"})
PLAN_RUN_KEYS = frozenset({"time_limit", "volume_scales"})

# A plan's name and its basis names become directory names, and
#   kaleidoscope requires each level of a run directory to be a slug.
SLUG_PATTERN = re.compile(r"[a-z0-9_-]+")

# The bounds on a volume scale.  They guard against a slip of the pen
#   (0.1 written for 1.0) and are not a judgement of what is
#   physically sensible; the cost of a run rises steeply as the cell
#   shrinks, so the person writing the plan must still think.
VOLUME_SCALE_MIN = 0.5
VOLUME_SCALE_MAX = 2.0

# The kinds of output every run of this program asks the engine for.
#   "detail" is what makes the engine print the conditioning of the
#   overlap matrix at every k-point and the line naming the worst
#   one, which is the first number this program is run to obtain.
RUN_VERBOSENESS = "normal,detail"

# The files whose bytes identify a run to kaleidoscope: the resolved
#   structure, the k-point list, and the engine's main input.  The
#   last is the one that holds the basis functions, so it is what
#   tells two bases apart -- and what makes two directories that hold
#   the same basis one calculation instead of two.
KEY_FILE_PATHS = (
    "inputs/structure.dat", "inputs/kp-scf.dat", "inputs/imago.dat")

# The kind recorded on every unit, so that a workspace's units can be
#   told from the convergence runs of other kaleidoscope clients.
UNIT_KIND = "basis_development"

# The chemical setting whose systems are run at every volume scale of
#   the plan.  Compressing a cell probes how a basis behaves as atoms
#   approach one another, and that is asked of an element's own solid
#   first; every other system is run at its stated volume only.
VOLUME_SCALED_SETTING = "elemental"

# What a run can come to.
#   converged      the SCF cycle reached its threshold
#   not_converged  it ran to its iteration limit without doing so
#   timed_out      the engine was stopped at the run's time limit
#   stopped        the engine ended in an error
#   not_run        there is no record of the run at all
OUTCOMES = ("converged", "not_converged", "timed_out", "stopped",
            "not_run")

# The statuses imago.py reports, and the outcome each becomes.  Any
#   status not listed here is "stopped".
OUTCOME_OF_STATUS = {
    "converged": "converged",
    "not_converged": "not_converged",
    "timed_out": "timed_out",
    "failed": "stopped",
}

# The stages of the engine whose times are added together to stand
#   for the cost of the integrals, which is what a more diffuse basis
#   makes more expensive.
INTEGRAL_STAGES = (
    "Overlap Integrals", "Kinetic Energy Integrals",
    "Nuclear Potential Integrals", "Electronic Potential Integrals")

# The engine's main output while a run is still in its scratch
#   directory.  imago.py moves it into the run directory under its
#   proper name only after a run that completed, so the output of a
#   run that was stopped is read here, through the run directory's
#   link to its scratch directory.
SCRATCH_OUTPUT_FILE = "fort.20"

# The words in the engine's output that this program looks for.
CONDITIONING_HEADER = " Overlap matrix conditioning (valence dimension"
WORST_KPOINT_PREFIX = "   worst k-point"
WARNING_PREFIX = " WARNING"
TIMING_HEADER = " Run timing:"
TIMING_LAST_ROW = " run "
NOT_POSITIVE_DEFINITE = "is not positive definite"

# How many lines after the "worst k-point" line a warning about it
#   can be: the engine writes the warning directly beneath.
WARNING_SEARCH_LINES = 12

# A stage banner of the engine: asterisks, two spaces, the title, two
#   spaces, asterisks.
STAGE_BANNER = re.compile(r"\*+  (.+?)  \*+")

# The columns of one row of the engine's timing table: the stage name
#   occupies columns 2 to 41, and the numbers follow.
TIMING_NAME_START = 1
TIMING_NAME_END = 41


class BasisGenError(Exception):
    """Something this program refuses: a plan it cannot read, a
    manifest without what the plan needs, a basis database that is
    incomplete or whose fit failed, or a run whose output lacks the
    report the program exists to collect.  The message is written
    for the person who must fix it."""


# ============================================================
#  The plan
# ============================================================

@dataclass
class Plan:
    """A plan after it has been read and checked.

    name
        The plan's slug; the default workspace is named after it.
    plan_path, plan_dir
        Where the plan file is.  Every path written in the plan is
        taken from ``plan_dir``.
    manifests
        Absolute paths of the curation manifests.
    select
        The ``[select]`` table: any of ``role`` (a word),
        ``cost_tier`` (a list of integers), ``tests_basis_of`` (a
        list of element symbols, lower case) and
        ``chemical_setting`` (a list of words).  A key that is
        absent places no condition on a system.
    bases
        ``(name, absolute database directory)`` for each basis, in
        the order of the plan.
    time_limit_seconds
        The most time one run may take, or None for no limit.
    volume_scales
        The factors the volume of an ``elemental`` system is
        multiplied by, one run for each.
    """
    name: str
    plan_path: str
    plan_dir: str
    manifests: list[str]
    select: dict[str, Any]
    bases: list[tuple[str, str]]
    time_limit_seconds: float | None
    volume_scales: list[float]


def _refuse_unlisted_keys(table: dict, allowed: frozenset,
                          where: str) -> None:
    """Refuse a table that holds a key the plan layout does not
    define, naming the key."""

    unlisted = sorted(set(table) - allowed)
    if unlisted:
        raise BasisGenError(
            f"{where} has no key {unlisted[0]!r}; the keys are "
            f"{sorted(allowed)}")


def _is_number(value: Any) -> bool:
    """True for a TOML integer or float, but not for a boolean
    (which Python counts among the integers)."""

    return (isinstance(value, (int, float))
            and not isinstance(value, bool))


def _list_of_words(value: Any, where: str) -> list[str]:
    """Return ``value`` as a list of non-empty strings, or refuse.
    A single string is accepted for a list of one."""

    words = [value] if isinstance(value, str) else value
    if (not isinstance(words, list) or not words
            or not all(isinstance(word, str) and word
                       for word in words)):
        raise BasisGenError(
            f"{where} must be a word or a list of words")
    return list(words)


def parse_time_limit(value: Any) -> float | None:
    """Read a plan's time limit as seconds, or None when the plan
    states none.

    There is one reading of the format, ``imago.checked_time_limit``,
    for the plan and for ``imago.py -timelimit`` alike: the
    scheduler's ``D-HH:MM:SS`` and the shorter ``HH:MM:SS``,
    ``MM:SS`` and ``SS``.  A TOML number is accepted too and is
    seconds."""

    if value is None:
        return None
    try:
        return imago.checked_time_limit(value)
    except imago.ImagoError as fault:
        raise BasisGenError(f"[run] time_limit: {fault}")


def _checked_select(select_table: dict) -> dict[str, Any]:
    """Check the plan's ``[select]`` table and return it in the form
    ``select_systems`` uses.

    Each value is compared against the same vocabulary the manifest
    reader enforces, so that a misspelt word is refused here instead
    of quietly selecting nothing."""

    _refuse_unlisted_keys(select_table, PLAN_SELECT_KEYS, "[select]")
    select: dict[str, Any] = {}

    if "role" in select_table:
        role = select_table["role"]
        if role not in VALID_ROLES:
            raise BasisGenError(
                f"[select] role {role!r} is not one of "
                f"{sorted(VALID_ROLES)}")
        select["role"] = role

    if "cost_tier" in select_table:
        tiers = select_table["cost_tier"]
        if not isinstance(tiers, list):
            tiers = [tiers]
        # The manifest module lists the tiers each role may carry;
        #   a selection may name any tier of any role.
        known_tiers = sorted({
            tier for role_tiers in VALID_COST_TIERS.values()
            for tier in role_tiers})
        if not tiers or not all(
                isinstance(tier, int) and not isinstance(tier, bool)
                and tier in known_tiers for tier in tiers):
            raise BasisGenError(
                f"[select] cost_tier must be one of {known_tiers} "
                f"or a list of them")
        select["cost_tier"] = list(tiers)

    # A list of elements may be given twice: once to choose systems
    #   (any element in common) and once, with the prefix "without_",
    #   to leave systems out (see _is_selected).  Both lists are read
    #   and checked in the same way.
    for key in ("tests_basis_of", "without_tests_basis_of"):
        if key not in select_table:
            continue
        symbols = _list_of_words(select_table[key], f"[select] {key}")
        for symbol in symbols:
            if symbol.lower() not in ELEMENT_SYMBOLS:
                raise BasisGenError(
                    f"[select] {key}: {symbol!r} is not an element")
        # Symbols are compared without regard to case.
        select[key] = [symbol.lower() for symbol in symbols]

    # And the same pair for the kind of bonding.
    for key in ("chemical_setting", "without_chemical_setting"):
        if key not in select_table:
            continue
        settings = _list_of_words(select_table[key], f"[select] {key}")
        for setting in settings:
            if setting not in VALID_CHEMICAL_SETTINGS:
                raise BasisGenError(
                    f"[select] {key} {setting!r} is not one of "
                    f"{sorted(VALID_CHEMICAL_SETTINGS)}")
        select[key] = settings

    return select


def load_plan(path: str) -> Plan:
    """Read and check a plan file.

    A plan is one TOML file.  Paths written in it are taken from the
    directory the plan is in::

        plan_version = 1
        name         = "stage1_smallest_exponent"   # a slug
        manifests    = ["first_wave.toml"]          # one or more

        [select]            # every key optional; absent = any
        role             = "calibration"
        cost_tier        = 1          # an integer or a list of them
        tests_basis_of   = ["Si"]     # any of these among the tag's
        chemical_setting = ["elemental"]   # any of these likewise

        [[basis]]           # one or more, and the order is kept
        name     = "s0p20"  # a slug, unique in the plan
        database = "basis_sets/s0p20"

        [run]
        time_limit    = "0-00:30:00"  # optional: D-HH:MM:SS, or
                                      #   HH:MM:SS, MM:SS, SS
        volume_scales = [1.0]         # optional; default [1.0]

    Everything that can be checked without running anything is
    checked here, and the first fault found is refused with a
    message naming it.
    """
    plan_path = os.path.abspath(path)
    plan_dir = os.path.dirname(plan_path)
    try:
        with open(plan_path, "rb") as plan_file:
            table = tomllib.load(plan_file)
    except OSError as fault:
        raise BasisGenError(f"cannot read the plan {path}: {fault}")
    except tomllib.TOMLDecodeError as fault:
        raise BasisGenError(
            f"the plan {path} is not valid TOML: {fault}")

    if table.get("plan_version") != PLAN_VERSION:
        raise BasisGenError(
            f"the plan {path} must state plan_version = "
            f"{PLAN_VERSION}")
    _refuse_unlisted_keys(table, PLAN_TOP_KEYS, "the plan")

    # ----- The name.
    name = table.get("name")
    if not isinstance(name, str) or not SLUG_PATTERN.fullmatch(name):
        raise BasisGenError(
            f"the plan's name {name!r} must be a slug: lower-case "
            f"letters, digits, '_' and '-'")

    # ----- The manifests.
    manifest_names = table.get("manifests")
    if (not isinstance(manifest_names, list) or not manifest_names
            or not all(isinstance(item, str) and item
                       for item in manifest_names)):
        raise BasisGenError(
            "the plan's manifests must be a list of one or more "
            "file names")
    manifests = [os.path.normpath(os.path.join(plan_dir, item))
                 for item in manifest_names]
    for manifest_path in manifests:
        if not os.path.isfile(manifest_path):
            raise BasisGenError(
                f"the manifest {manifest_path} does not exist")

    # ----- The selection.
    select_table = table.get("select", {})
    if not isinstance(select_table, dict):
        raise BasisGenError("[select] must be a table")
    select = _checked_select(select_table)

    # ----- The basis sets.
    basis_tables = table.get("basis")
    if not isinstance(basis_tables, list) or not basis_tables:
        raise BasisGenError(
            "the plan needs at least one [[basis]] table")
    bases: list[tuple[str, str]] = []
    for basis_table in basis_tables:
        if not isinstance(basis_table, dict):
            raise BasisGenError("each [[basis]] must be a table")
        _refuse_unlisted_keys(
            basis_table, PLAN_BASIS_KEYS, "[[basis]]")
        basis_name = basis_table.get("name")
        if (not isinstance(basis_name, str)
                or not SLUG_PATTERN.fullmatch(basis_name)):
            raise BasisGenError(
                f"the basis name {basis_name!r} must be a slug: "
                f"lower-case letters, digits, '_' and '-'")
        if any(basis_name == seen_name for seen_name, _ in bases):
            raise BasisGenError(
                f"the basis name {basis_name!r} is used twice")
        database_text = basis_table.get("database")
        if not isinstance(database_text, str) or not database_text:
            raise BasisGenError(
                f"[[basis]] {basis_name} must name its database "
                f"directory")
        database = os.path.normpath(
            os.path.join(plan_dir, database_text))
        if not os.path.isdir(database):
            raise BasisGenError(
                f"the database {database} of basis {basis_name} is "
                f"not a directory")
        bases.append((basis_name, database))

    # ----- The run settings that are the plan's own.
    run_table = table.get("run", {})
    if not isinstance(run_table, dict):
        raise BasisGenError("[run] must be a table")
    _refuse_unlisted_keys(run_table, PLAN_RUN_KEYS, "[run]")
    time_limit_seconds = parse_time_limit(run_table.get("time_limit"))

    scales = run_table.get("volume_scales", [1.0])
    if not isinstance(scales, list) or not scales:
        raise BasisGenError(
            "[run] volume_scales must be a list of one or more "
            "numbers")
    volume_scales: list[float] = []
    for scale in scales:
        if not _is_number(scale) or not (
                VOLUME_SCALE_MIN <= scale <= VOLUME_SCALE_MAX):
            raise BasisGenError(
                f"[run] volume_scales: {scale!r} is not a number "
                f"from {VOLUME_SCALE_MIN} to {VOLUME_SCALE_MAX}")
        if float(scale) in volume_scales:
            raise BasisGenError(
                f"[run] volume_scales: {scale!r} is given twice")
        volume_scales.append(float(scale))

    return Plan(
        name=name, plan_path=plan_path, plan_dir=plan_dir,
        manifests=manifests, select=select, bases=bases,
        time_limit_seconds=time_limit_seconds,
        volume_scales=volume_scales)


# ============================================================
#  From the plan to the systems
# ============================================================

def tagged_symbols_of(tags) -> set[str]:
    """The elements a system's tags say it tests, lower case, as a
    set, so that they compare with a plan's lists without regard to
    case."""

    return {symbol.lower() for symbol in tags.tests_basis_of}


def _is_selected(solid: ReferenceSolid, select: dict) -> bool:
    """True when a tagged system meets every condition of the plan's
    ``[select]`` table.  A condition on a list-valued tag is met by
    any one value in common; a ``without_`` condition on the same
    tag is broken by any one value in common."""

    tags = solid.basis_development
    if tags is None:
        return False
    if "role" in select and tags.role != select["role"]:
        return False
    if ("cost_tier" in select
            and tags.cost_tier not in select["cost_tier"]):
        return False
    if "tests_basis_of" in select:
        if not tagged_symbols_of(tags) & set(
                select["tests_basis_of"]):
            return False
    if "chemical_setting" in select:
        if not set(tags.chemical_setting) & set(
                select["chemical_setting"]):
            return False
    # Leaving out comes last, so it always wins over choosing.  The
    #   conditions above can only widen a choice ("any of these"), and
    #   a plan sometimes needs the opposite: every first-tier system
    #   EXCEPT those that hold iron, or except those tagged "magnetic"
    #   while the runner cannot yet ask for a spin-polarized run.  One
    #   value in common with a "without_" list is enough to leave a
    #   system out.
    if "without_tests_basis_of" in select:
        if tagged_symbols_of(tags) & set(
                select["without_tests_basis_of"]):
            return False
    if "without_chemical_setting" in select:
        if set(tags.chemical_setting) & set(
                select["without_chemical_setting"]):
            return False
    return True


def select_systems(plan: Plan) -> list[tuple[ReferenceSolid, str]]:
    """Read the plan's manifests and return the systems the plan
    selects, each with the directory of the manifest it came from
    (a structure given by a file is found from there).

    The systems come back in the order of the manifests, with every
    run setting resolved.  Three things are refused: a selected
    system with no k-point density (this program runs at one stated
    mesh and does not search for one), a ``reference_id`` that
    appears twice (it names the run directory), and a selection that
    is empty."""

    selected: list[tuple[ReferenceSolid, str]] = []
    seen_ids: set[str] = set()
    for manifest_path in plan.manifests:
        try:
            manifest = load_manifest_v2(
                manifest_path, known_methods=None)
        except (ValueError, OSError) as fault:
            # The manifest reader states each broken rule as a
            #   ValueError whose message names the rule.
            raise BasisGenError(f"{manifest_path}: {fault}")
        manifest_dir = os.path.dirname(manifest_path)
        for solid in manifest.reference_solids:
            if not _is_selected(solid, plan.select):
                continue
            resolved = resolve_settings(
                solid, manifest.defaults, manifest.harvest)
            if "density" not in (resolved.kpoint_spec or {}):
                raise BasisGenError(
                    f"{resolved.reference_id}: the runner does not "
                    f"search for a k-point mesh; state "
                    f"kpoint_spec.density in {manifest_path}")
            if resolved.reference_id in seen_ids:
                raise BasisGenError(
                    f"the reference_id {resolved.reference_id!r} is "
                    f"selected twice across the plan's manifests")
            seen_ids.add(resolved.reference_id)
            selected.append((resolved, manifest_dir))

    if not selected:
        raise BasisGenError(
            "the plan selects no system: no reference solid of its "
            "manifests carries a basis_development table that meets "
            "[select]")
    return selected


# ============================================================
#  Skeleton files: the elements, and a changed volume
# ============================================================

def _body_start(lines: list[str]) -> int:
    """The index of the first line after a skeleton's title block.

    The title block opens with a line whose only word is ``title``
    and closes with the next line whose only word is ``end``.  What
    lies between is free text -- a citation, a note -- and may hold
    any word, so the functions below never search it for keywords.
    A file with no title block is searched from its first line."""

    for line_index, line in enumerate(lines):
        if line.split() == ["title"]:
            for end_index in range(line_index + 1, len(lines)):
                if lines[end_index].split() == ["end"]:
                    return end_index + 1
            break
    return 0


def shared_structure_pool() -> str:
    """The directory where structures fetched from the database are
    kept: ``$IMAGO_DATA/curation/structures``.

    This is the same directory the producer of the initial-potential
    database uses (``structure_cache_dir`` in
    ``reference_structures.py``).  The two programs do the same
    three things -- collect structures, write a manifest, run -- and
    many structures serve both, so a structure that either one has
    fetched and converted is found here by the other and is not
    fetched again.

    Refused when ``$IMAGO_DATA`` is not set, since the pool cannot
    then be found."""

    data_root = os.environ.get("IMAGO_DATA", "")
    if not data_root:
        raise BasisGenError(
            "a structure must be fetched from the database and "
            "$IMAGO_DATA is not set, so the shared structure pool "
            "($IMAGO_DATA/curation/structures) cannot be found")
    return os.path.join(data_root, "curation", "structures")


def read_skeleton(skeleton_path: str) -> StructureControl:
    """Read a skeleton file with the one reader of that format,
    ``StructureControl.read_imago_skl``, and return the structure.

    Imago has a single reader of skeleton files, and everything this
    program needs to know about a structure -- its atoms, its
    elements, its cell -- is asked of that reader.  A second reader
    written here would have to be found and repaired separately each
    time the format, or a defect in its reading, came to light.

    Two habits of that reader are managed here so that its callers
    need not think about them.  It applies the structure's space
    group by running the ``applySpaceGroup`` program, which leaves
    two working files (``sginput`` and ``sgoutput``) in the current
    directory; so the reading is done from inside a temporary
    directory, which is removed afterwards.  And it prints a line
    for each file it reads, which is held back so that reading the
    structures of a plan does not fill the screen.

    Any failure of the reader is refused with the file named."""

    absolute_path = os.path.abspath(skeleton_path)
    if not os.path.isfile(absolute_path):
        raise BasisGenError(
            f"the structure file {skeleton_path} does not exist")
    start_dir = os.getcwd()
    structure = StructureControl()
    with tempfile.TemporaryDirectory() as working_dir:
        os.chdir(working_dir)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                structure.read_imago_skl(absolute_path)
        except (Exception, SystemExit) as fault:
            raise BasisGenError(
                f"{skeleton_path}: the skeleton reader could not "
                f"read this file: {fault}")
        finally:
            os.chdir(start_dir)
    return structure


def skeleton_elements(skeleton_path: str) -> list[str]:
    """The elements of a structure, lower case, in the order first
    met among its atoms (after the space group has been applied)."""

    structure = read_skeleton(skeleton_path)
    elements: list[str] = []
    # The reader's per-atom lists are numbered from 1; entry 0 is a
    #   placeholder.
    for element_name in structure.atom_element_name[1:]:
        symbol = str(element_name).lower()
        if symbol not in elements:
            elements.append(symbol)
    if not elements:
        raise BasisGenError(f"{skeleton_path}: no atoms were read")
    return elements


def scaled_skeleton(skeleton_path: str, scale: float,
                    out_path: str) -> None:
    """Write a copy of a skeleton whose cell volume is ``scale``
    times the original's.

    The three cell lengths are each multiplied by the cube root of
    the scale, which multiplies the volume by the scale and leaves
    the shape of the cell alone.  The angles, and every other line
    of the file, are written exactly as they were read: atom
    positions given as fractions of the cell move with it, which is
    what a uniform compression is.

    The cell is the line after the line whose first word is ``cell``
    (the word ``fixed`` may follow it), and must hold six numbers:
    a, b, c, alpha, beta, gamma.  A skeleton that gives its lattice
    as three vectors (``cellxyz``) is refused: nothing that is run
    at several volumes is written that way so far."""

    length_factor = scale ** (1.0 / 3.0)
    with open(skeleton_path) as skeleton_file:
        lines = skeleton_file.read().splitlines()

    cell_index = None
    for line_index in range(_body_start(lines), len(lines)):
        words = lines[line_index].split()
        if words and words[0] == "cellxyz":
            raise BasisGenError(
                f"{skeleton_path}: the lattice is given as three "
                f"vectors (cellxyz); only a 'cell' line of six "
                f"numbers can be scaled")
        if words and words[0] == "cell":
            cell_index = line_index + 1
            break
    if cell_index is None or cell_index >= len(lines):
        raise BasisGenError(
            f"{skeleton_path}: no 'cell' line followed by the cell "
            f"was found")

    cell_words = lines[cell_index].split()
    try:
        cell_numbers = [float(word) for word in cell_words]
    except ValueError:
        cell_numbers = []
    if len(cell_numbers) != 6:
        raise BasisGenError(
            f"{skeleton_path}: the cell line must hold six numbers "
            f"(a b c alpha beta gamma) to be scaled; it reads "
            f"{lines[cell_index]!r}")

    scaled_lengths = [
        f"{length * length_factor:.8f}"
        for length in cell_numbers[:3]]
    lines[cell_index] = "   " + " ".join(
        scaled_lengths + cell_words[3:])

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as out_file:
        out_file.write("\n".join(lines) + "\n")

    # The change was made to one line of text, found here by its
    #   keyword.  It is now CHECKED by the one reader of skeleton
    #   files: read by that reader, the copy must be the original
    #   with every cell length multiplied by the same factor and
    #   nothing else different.  If the line found here were not the
    #   one the reader takes for the cell, this is where it shows.
    before = read_skeleton(skeleton_path)
    after = read_skeleton(out_path)
    same_atoms = (
        before.num_atoms == after.num_atoms
        and before.atom_element_name == after.atom_element_name)
    same_shape = all(
        math.isclose(after.mag[axis],
                     length_factor * before.mag[axis], rel_tol=1e-6)
        and math.isclose(after.angle_deg[axis],
                         before.angle_deg[axis], abs_tol=1e-6)
        for axis in (1, 2, 3))
    if not (same_atoms and same_shape):
        os.remove(out_path)
        raise BasisGenError(
            f"{skeleton_path}: the volume-scaled copy {out_path} "
            f"did not read back as the same structure with its "
            f"cell lengths multiplied by {length_factor:.8f}; it "
            f"was removed")


# ============================================================
#  The basis databases
# ============================================================

@dataclass
class FitFacts:
    """What the record of one element's fit says about it."""
    element: str
    passed: bool
    date: str | None
    fitter_version: str | None


def _table_element(symbol: str, where: str) -> str:
    """Return the element table's own entry for ``symbol``, or
    refuse.

    The value returned is what file paths are built from.  It is the
    table's entry, not the text that was read from a structure file,
    so a name such as ``../si`` can never become part of a path: it
    is not in the table and is refused before any path exists."""

    for table_symbol in ELEMENT_SYMBOLS:
        if table_symbol == symbol:
            return table_symbol
    raise BasisGenError(f"{where}: {symbol!r} is not an element")


def check_databases(plan: Plan,
                    systems: list[tuple[ReferenceSolid, str]],
                    skeletons: dict[str, str],
                    allow_failed: bool
                    ) -> dict[tuple[str, str], FitFacts]:
    """Check that every basis database can run every selected system,
    and collect what each fit record says.

    For each basis and each element of each system the database must
    hold the basis file and the record of its fit.  A fit whose
    record does not say ``passed = true`` is refused unless
    ``allow_failed`` is set, in which case it is used and marked in
    the results.  Each system's tags are checked too: an element the
    system is tagged as a test of must be in its structure.

    Every fault is collected and all are reported together, so that
    one run of the program shows everything that must be put right.
    This is done before anything is prepared or dispatched.

    ``skeletons`` maps each system's ``reference_id`` to its
    structure file.  Returns the fit facts keyed by ``(basis name,
    element)``."""

    faults: list[str] = []
    fit_info: dict[tuple[str, str], FitFacts] = {}

    # The elements of each system, read once.
    system_elements: dict[str, list[str]] = {}
    for solid, _ in systems:
        skeleton_path = skeletons[solid.reference_id]
        elements = [
            _table_element(symbol, skeleton_path)
            for symbol in skeleton_elements(skeleton_path)]
        system_elements[solid.reference_id] = elements
        for tagged_symbol in solid.basis_development.tests_basis_of:
            if tagged_symbol.lower() not in elements:
                faults.append(
                    f"{solid.reference_id}: tagged as a test of the "
                    f"basis of {tagged_symbol}, which is not in its "
                    f"structure {skeleton_path}")

    for basis_name, database in plan.bases:
        needed_elements: list[str] = []
        for elements in system_elements.values():
            for element in elements:
                if element not in needed_elements:
                    needed_elements.append(element)

        for element in needed_elements:
            element_dir = os.path.join(database, element)
            basis_path = os.path.join(element_dir, element + ".wf")
            record_path = os.path.join(
                element_dir, element + ".fit.toml")
            if not os.path.isfile(basis_path):
                faults.append(
                    f"{database}: no basis of {element} "
                    f"({basis_path} does not exist)")
                continue
            try:
                with open(record_path, "rb") as record_file:
                    record = tomllib.load(record_file)
            except OSError:
                faults.append(
                    f"{database}: the basis of {element} has no fit "
                    f"record {record_path}")
                continue
            except tomllib.TOMLDecodeError as fault:
                faults.append(
                    f"{database}: the fit record {record_path} "
                    f"cannot be read: {fault}")
                continue

            fit_table = record.get("fit")
            if not isinstance(fit_table, dict):
                fit_table = {}
            # Only the plain TOML value `true` counts as passed.
            passed = fit_table.get("passed") is True
            if not passed and not allow_failed:
                faults.append(
                    f"{database}: the fit of {element} did not pass "
                    f"its tolerance; fit it again or allow it with "
                    f"--allow-failed-fit")
            date = fit_table.get("date")
            fitter_version = fit_table.get("fitter_version")
            fit_info[(basis_name, element)] = FitFacts(
                element=element, passed=passed,
                date=None if date is None else str(date),
                fitter_version=(None if fitter_version is None
                                else str(fitter_version)))

    if faults:
        raise BasisGenError(
            "the plan cannot be run:\n  " + "\n  ".join(faults))
    return fit_info


# ============================================================
#  From the systems to kaleidoscope units
# ============================================================

@dataclass
class UnitFacts:
    """What is known about one unit when it is built, kept for the
    results table.  One of these stands beside each unit."""
    solid: ReferenceSolid
    skeleton: str
    basis_name: str
    database: str
    volume_scale: float


def volume_tag(scale: float) -> str:
    """The directory name of a volume scale: ``vol-1p000`` for 1.0,
    ``vol-0p950`` for 0.95.  The decimal point is written as ``p``
    because a run directory's levels must be slugs."""

    return "vol-" + f"{scale:.3f}".replace(".", "p")


def build_units(plan: Plan,
                systems: list[tuple[ReferenceSolid, str]],
                workspace: str
                ) -> tuple[list[CalcUnit], list[UnitFacts],
                           dict[str, str]]:
    """Make one kaleidoscope unit for each (system, volume, basis).

    Returns the units, the facts kept beside each (same order), and
    the structure file of each system keyed by ``reference_id``.

    What goes into a unit, and why:

    * ``id`` is the system's ``reference_id`` and ``calc`` is
      ``("basis-<name>", "vol-<scale>")``, so a run directory reads
      ``wingbeats/<system>/basis-<name>/vol-<scale>``.
    * ``options`` are the manifest's run settings in the tools' own
      coded form (``make_run_options``), to which are added the
      k-point density the manifest states, the basis database, the
      instruction not to compute a fingerprint (it is not needed and
      can fail on a compressed cell), the engine's verboseness, and
      the time limit when the plan gives one.
    * ``key_fields`` is what identifies the run for reuse: the bytes
      of the three input files of ``KEY_FILE_PATHS`` and two
      scalars.  The time limit is deliberately not part of it, so a
      longer limit does not repeat the runs that finished.  The
      basis database is not part of it by name either: the basis
      reaches the identity through the bytes of the engine's input.
    * ``record`` carries facts about the run that are not inputs to
      it.

    Structures are fetched or located here.  One named by a file is
    read where it lies; one fetched from the database is kept in the
    shared pool (:func:`shared_structure_pool`).  A volume-scaled
    copy is written for each scale other than 1 of each
    ``elemental`` system, into ``structures/`` under the workspace,
    because such a copy belongs to this plan alone."""

    commit = git_sha()
    structure_dir = os.path.join(workspace, "structures")
    units: list[CalcUnit] = []
    facts: list[UnitFacts] = []
    skeletons: dict[str, str] = {}

    for solid, manifest_dir in systems:
        # The pool is asked for only when a structure must be
        #   fetched, so a plan whose structures are all files does
        #   not need $IMAGO_DATA here.  The third argument serves
        #   materialize_structure only to find a default cache when
        #   none is given, and is not used.
        if solid.cod_id is not None:
            structure_pool = shared_structure_pool()
        else:
            structure_pool = None
        skeleton = materialize_structure(
            solid, manifest_dir, workspace, cache_dir=structure_pool)
        skeletons[solid.reference_id] = skeleton

        tags = solid.basis_development
        if VOLUME_SCALED_SETTING in tags.chemical_setting:
            scales = plan.volume_scales
        else:
            scales = [1.0]

        for scale in scales:
            tag = volume_tag(scale)
            if scale == 1.0:
                # The stated volume: the structure file is used
                #   untouched.
                run_skeleton = skeleton
            else:
                run_skeleton = os.path.join(
                    structure_dir,
                    f"{solid.reference_id}-{tag}.skl")
                scaled_skeleton(skeleton, scale, run_skeleton)

            for basis_name, database in plan.bases:
                options = make_run_options(solid)
                options["kpd"] = solid.kpoint_spec["density"]
                options["basisdb"] = database
                options["no_fingerprint"] = True
                options["verboseness"] = RUN_VERBOSENESS
                if plan.time_limit_seconds is not None:
                    options["time_limit"] = plan.time_limit_seconds

                # The sources of the key files are provisional here;
                #   prepare_units points each at the copy it builds.
                key_fields = KeyFields(
                    scalars={"scf_basis": options["scf_basis"],
                             "verboseness": RUN_VERBOSENESS},
                    files=[KeyFile(path, source=run_skeleton)
                           for path in KEY_FILE_PATHS])
                units.append(CalcUnit(
                    id=solid.reference_id,
                    structure=run_skeleton,
                    options=options,
                    calc=("basis-" + basis_name, tag),
                    kind=UNIT_KIND,
                    key_fields=key_fields,
                    record={"imago_commit": commit,
                            "basis": basis_name,
                            "volume_scale": scale}))
                facts.append(UnitFacts(
                    solid=solid, skeleton=run_skeleton,
                    basis_name=basis_name, database=database,
                    volume_scale=scale))

    return units, facts, skeletons


# ============================================================
#  Reading one run
# ============================================================

@dataclass
class RunRow:
    """One line of the results: one (system, basis, volume) and what
    came of running it.  A value that is not known is None, and is
    left out of ``results.toml`` and printed as ``-`` in
    ``results.txt``.

    Identity: ``reference_id``, ``basis``, ``volume_scale``,
    ``run_dir``.  Settings: ``settings`` (the manifest's, resolved).
    The fit: ``fit`` (one ``FitFacts`` for each element) and
    ``fit_passed`` (False if ANY element's fit failed).

    From imago.py's record of the run: ``outcome`` (one of
    ``OUTCOMES``), ``total_energy``, ``iterations``,
    ``run_seconds``, ``message``.

    From the engine's own output: ``valence_dimension`` (the size of
    the secular equation), ``worst_rcond`` and
    ``worst_rcond_kpoint`` (the reciprocal condition number of the
    overlap matrix at the k-point where it is smallest: 1 for a
    perfectly conditioned basis, falling toward 1e-16 as the basis
    functions approach linear dependence), ``rcond_warning`` (the
    engine warned that it is close to singular), ``stage_seconds``
    and ``integral_seconds`` (the time table of a run that reached
    its end), ``last_stage`` (for a run that did not: the last stage
    it began) and ``engine_message`` (for a run that stopped: why,
    in the engine's words when it gave them)."""

    reference_id: str
    basis: str
    volume_scale: float
    run_dir: str
    settings: dict[str, Any] = field(default_factory=dict)
    fit: list[FitFacts] = field(default_factory=list)
    fit_passed: bool = True
    outcome: str = "not_run"
    total_energy: float | None = None
    iterations: int | None = None
    run_seconds: float | None = None
    message: str | None = None
    valence_dimension: int | None = None
    worst_rcond: float | None = None
    worst_rcond_kpoint: int | None = None
    rcond_warning: bool = False
    stage_seconds: dict[str, float] = field(default_factory=dict)
    integral_seconds: float | None = None
    last_stage: str | None = None
    engine_message: str | None = None


def _is_asterisk_line(line: str) -> bool:
    """True for a line made of asterisks and nothing else."""

    stripped = line.strip()
    return bool(stripped) and set(stripped) == {"*"}


def read_engine_output(path: str, row: RunRow) -> None:
    """Fill a row from the engine's main output file.

    The file is read once, top to bottom, for four things:

    1. The overlap conditioning report.  Its header gives the
       valence dimension, and its closing line names the k-point
       with the smallest reciprocal condition number::

            Overlap matrix conditioning (valence dimension      26)
              ...
              worst k-point     2   rcond     9.9083E-05

       Only the FIRST report is taken: it is the one printed at the
       first iteration of the self-consistent cycle, and a later
       solver pass would print another that is not wanted here.
    2. A warning directly beneath that line, which the engine prints
       when the overlap matrix is close to singular.
    3. The stage banners (``*****  Title  *****``).  The last one
       seen is the last stage the run began.
    4. The timing table that a run prints when it reaches its end::

            Run timing: 1 rank, 1.9 s wall
            stage                         calls   wall s % run ...
            Overlap Integrals                 1      0.0   1.3 ...
            ...
            all stages                               1.7  90.3
            run                                      1.9 100.0

       Each stage's wall time is kept, and the four integral stages
       are added together.  A run whose output holds the table
       reached its end, so its ``last_stage`` is cleared.
    """
    with open(path, errors="replace") as output_file:
        lines = output_file.read().splitlines()

    worst_line_index = None
    timing_index = None
    for line_index, line in enumerate(lines):
        if (row.valence_dimension is None
                and line.startswith(CONDITIONING_HEADER)):
            dimension_text = line[len(CONDITIONING_HEADER):]
            try:
                row.valence_dimension = int(
                    dimension_text.replace(")", " ").split()[0])
            except (ValueError, IndexError):
                pass
        elif (worst_line_index is None
                and line.startswith(WORST_KPOINT_PREFIX)):
            words = line.split()
            try:
                row.worst_rcond_kpoint = int(words[2])
                row.worst_rcond = float(words[4])
                worst_line_index = line_index
            except (ValueError, IndexError):
                pass
        elif line.startswith(TIMING_HEADER):
            timing_index = line_index
        else:
            banner = STAGE_BANNER.fullmatch(line.strip())
            if banner is not None:
                row.last_stage = banner.group(1).strip()

    # ----- A warning directly beneath the "worst k-point" line.
    if worst_line_index is not None:
        following = lines[
            worst_line_index + 1:
            worst_line_index + 1 + WARNING_SEARCH_LINES]
        for line in following:
            if _is_asterisk_line(line):
                break
            if line.startswith(WARNING_PREFIX):
                row.rcond_warning = True
                break

    # ----- The timing table.
    if timing_index is not None:
        for line in lines[timing_index + 1:]:
            if line.startswith(TIMING_LAST_ROW):
                break
            stage_name = line[
                TIMING_NAME_START:TIMING_NAME_END].strip()
            numbers = line[TIMING_NAME_END:].split()
            if stage_name in ("", "stage", "all stages"):
                continue
            try:
                # The numbers are: calls, wall seconds, and more.
                row.stage_seconds[stage_name] = float(numbers[1])
            except (ValueError, IndexError):
                continue
        present = [row.stage_seconds[stage_name]
                   for stage_name in INTEGRAL_STAGES
                   if stage_name in row.stage_seconds]
        if present:
            row.integral_seconds = round(sum(present), 6)
        # The table is the last thing a completed run prints.
        row.last_stage = None


def _first_line_containing(path: str, words: str) -> str | None:
    """The first line of a file that contains ``words``, stripped, or
    None when there is none or the file cannot be read."""

    try:
        with open(path, errors="replace") as text_file:
            for line in text_file:
                if words in line:
                    return line.strip()
    except OSError:
        return None
    return None


def read_run(run_dir: str, unit: CalcUnit, facts: UnitFacts,
             fit_info: dict[tuple[str, str], FitFacts]) -> RunRow:
    """Read one unit's run directory into a row of the results.

    Three sources are read, each written by a different program:

    * ``result.toml``, which kaleidoscope's wingbeat writes from what
      ``imago.py`` returned.  Without it the run was never made (or
      was removed), and the outcome is ``not_run``.
    * the engine's main output.  For a completed run ``result.toml``
      says where it is.  For a run that did not complete it is still
      in the scratch directory, where the run directory's
      ``intermediate`` link points.
    * for a run that stopped, the engine's error message, looked for
      in that output and then in the run directory's ``runtime``
      file, where ``imago.py`` records what the engine wrote to the
      terminal.
    """
    solid = facts.solid
    elements = [
        _table_element(symbol, facts.skeleton)
        for symbol in skeleton_elements(facts.skeleton)]
    fit = [fit_info[(facts.basis_name, element)]
           for element in elements
           if (facts.basis_name, element) in fit_info]
    row = RunRow(
        reference_id=unit.id, basis=facts.basis_name,
        volume_scale=facts.volume_scale, run_dir=run_dir,
        settings={
            "basis": solid.basis,
            "functional": solid.functional,
            "kpoint_integration": solid.kpoint_integration,
            "kpoint_density": solid.kpoint_spec["density"],
            "scf_threshold": solid.scf_threshold,
            "cell": solid.cell},
        fit=fit,
        fit_passed=all(element_fit.passed for element_fit in fit))

    result_path = os.path.join(run_dir, "result.toml")
    try:
        with open(result_path, "rb") as result_file:
            result = tomllib.load(result_file)
    except (OSError, tomllib.TOMLDecodeError):
        row.outcome = "not_run"
        return row

    row.outcome = OUTCOME_OF_STATUS.get(
        result.get("status"), "stopped")
    row.total_energy = result.get("total_energy")
    row.iterations = result.get("scf_iterations")
    row.run_seconds = result.get("runtime_seconds")
    row.message = result.get("message") or None

    # ----- Where the engine's output is.
    output_path = None
    outputs_table = result.get("outputs")
    if isinstance(outputs_table, dict):
        recorded_path = outputs_table.get("out")
        if isinstance(recorded_path, str):
            if not os.path.isabs(recorded_path):
                recorded_path = os.path.join(run_dir, recorded_path)
            if os.path.isfile(recorded_path):
                output_path = recorded_path
    if output_path is None:
        scratch_path = os.path.join(
            run_dir, imago.INTERMEDIATE_LINK, SCRATCH_OUTPUT_FILE)
        if os.path.isfile(scratch_path):
            output_path = scratch_path
    if output_path is not None:
        read_engine_output(output_path, row)

    # ----- Why a stopped run stopped.
    if row.outcome == "stopped":
        engine_message = None
        if output_path is not None:
            engine_message = _first_line_containing(
                output_path, NOT_POSITIVE_DEFINITE)
        if engine_message is None:
            engine_message = _first_line_containing(
                os.path.join(run_dir, imago.RUNTIME_FILE),
                NOT_POSITIVE_DEFINITE)
        row.engine_message = engine_message or row.message
    return row


def refuse_if_report_missing(rows: list[RunRow]) -> None:
    """Refuse results in which a run that reached its end has no
    overlap conditioning report.

    That can only mean the installed engine is older than the
    report, and a table of blanks would look like a finding.  A run
    that stopped or ran out of time may honestly have no report, and
    is not refused."""

    for row in rows:
        if (row.outcome in ("converged", "not_converged")
                and row.worst_rcond is None):
            raise BasisGenError(
                f"{row.run_dir}: the engine printed no overlap "
                f"conditioning report. The installed engine is "
                f"older than the report; update it and run again "
                f"with --force.")


# ============================================================
#  The result files
# ============================================================

def _one_line(text: Any) -> str | None:
    """Text reduced to one line, for a TOML string or a table cell;
    None stays None."""

    if text is None:
        return None
    return " ".join(str(text).split())


def _finite_or_none(value: Any) -> Any:
    """A number that TOML's plain notation cannot hold as this
    program writes it (infinity, not-a-number) becomes None, and is
    then left out."""

    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def format_results_toml(plan: Plan, rows: list[RunRow],
                        commit: str, written: str) -> str:
    """The text of ``results.toml``: a short header and one
    ``[[run]]`` table for each row, in the order of the units.

    A key whose value is not known is left out.  The settings, the
    stage times and the fit of each element are sub-tables of their
    run."""

    parts = [
        "# Written by basis_gen.py: one [[run]] for each system,\n"
        "#   basis and volume of the plan.  Energies in Hartree,\n"
        "#   times in seconds.  A key that is absent was not known.\n",
        toml_line("results_version", RESULTS_VERSION),
        toml_line("plan", plan.name),
        toml_line("written", written),
        toml_line("imago_commit", commit),
    ]
    for row in rows:
        unfinished = row.outcome not in ("converged", "not_converged")
        parts.append("\n[[run]]\n")
        parts.append(toml_line("reference_id", row.reference_id))
        parts.append(toml_line("basis", row.basis))
        parts.append(toml_line("volume_scale", row.volume_scale))
        parts.append(toml_line("outcome", row.outcome))
        parts.append(toml_line(
            "total_energy", _finite_or_none(row.total_energy)))
        parts.append(toml_line("iterations", row.iterations))
        parts.append(toml_line(
            "valence_dimension", row.valence_dimension))
        parts.append(toml_line(
            "worst_rcond", _finite_or_none(row.worst_rcond)))
        parts.append(toml_line(
            "worst_rcond_kpoint", row.worst_rcond_kpoint))
        parts.append(toml_line("rcond_warning", row.rcond_warning))
        parts.append(toml_line(
            "run_seconds", _finite_or_none(row.run_seconds)))
        parts.append(toml_line(
            "integral_seconds", _finite_or_none(row.integral_seconds)))
        if unfinished:
            parts.append(toml_line(
                "last_stage", _one_line(row.last_stage)))
        if row.outcome == "stopped":
            parts.append(toml_line(
                "engine_message", _one_line(row.engine_message)))
        parts.append(toml_line("fit_passed", row.fit_passed))
        parts.append(toml_line("run_dir", row.run_dir))

        parts.append("[run.settings]\n")
        for key, value in row.settings.items():
            parts.append(toml_line(key, value))

        if row.stage_seconds:
            parts.append("[run.stage_seconds]\n")
            for stage_name, seconds in row.stage_seconds.items():
                # A stage name holds spaces and may hold a full
                #   stop, so as a key it must be quoted.
                parts.append(toml_line(
                    emit_scalar(_one_line(stage_name)), seconds))

        for element_fit in row.fit:
            parts.append("[[run.fit]]\n")
            parts.append(toml_line("element", element_fit.element))
            parts.append(toml_line("passed", element_fit.passed))
            parts.append(toml_line(
                "date", _one_line(element_fit.date)))
            parts.append(toml_line(
                "fitter_version",
                _one_line(element_fit.fitter_version)))
    return "".join(parts)


def _cell(value: Any, number_format: str = "") -> str:
    """One cell of the text table: ``-`` for a value that is not
    known, the formatted value otherwise."""

    if value is None:
        return "-"
    return format(value, number_format) if number_format else str(
        value)


def row_note(row: RunRow) -> str:
    """The note at the end of a line of the text table: anything a
    reader should see before trusting the numbers on it.  Nothing
    here is a judgement of the result."""

    notes: list[str] = []
    if not row.fit_passed:
        notes.append("failed fit")
    if row.rcond_warning:
        notes.append("rcond warning")
    if (row.outcome not in ("converged", "not_converged")
            and row.last_stage):
        notes.append("last stage: " + _one_line(row.last_stage))
    return "; ".join(notes)


def format_results_text(rows: list[RunRow]) -> str:
    """The text of ``results.txt``: a header line and one line for
    each run, in the order of the units, in aligned columns."""

    header = ["system", "basis", "volume", "outcome", "energy",
              "iter", "valeDim", "rcond", "k-point", "integrals(s)",
              "run(s)", "note"]
    table = [header]
    for row in rows:
        table.append([
            row.reference_id,
            row.basis,
            _cell(row.volume_scale, ".3f"),
            row.outcome,
            _cell(row.total_energy, ".8f"),
            _cell(row.iterations),
            _cell(row.valence_dimension),
            _cell(row.worst_rcond, ".4e"),
            _cell(row.worst_rcond_kpoint),
            _cell(row.integral_seconds, ".1f"),
            _cell(row.run_seconds, ".1f"),
            row_note(row)])

    # Every column but the last is padded to its widest cell.
    widths = [max(len(line[column]) for line in table)
              for column in range(len(header) - 1)]
    text_lines = []
    for line in table:
        padded = [cell.ljust(width)
                  for cell, width in zip(line[:-1], widths)]
        text_lines.append(
            ("  ".join(padded) + "  " + line[-1]).rstrip())
    return "\n".join(text_lines) + "\n"


def write_results(workspace: str, plan: Plan, rows: list[RunRow],
                  commit: str) -> tuple[str, str]:
    """Write ``results.toml`` and ``results.txt`` in the workspace
    and return their paths."""

    written = datetime.now().isoformat(timespec="seconds")
    toml_path = os.path.join(workspace, "results.toml")
    text_path = os.path.join(workspace, "results.txt")
    with open(toml_path, "w") as toml_file:
        toml_file.write(
            format_results_toml(plan, rows, commit, written))
    with open(text_path, "w") as text_file:
        text_file.write(format_results_text(rows))
    return toml_path, text_path


# ============================================================
#  Running a plan
# ============================================================

def run_plan(plan: Plan, workspace: str, *,
             dispatch_shape: str | None = None,
             partition: str | None = None,
             nodes: int | None = None,
             walltime: str | None = None,
             profile: str | None = None,
             force: bool = False,
             allow_failed: bool = False,
             read_only: bool = False) -> list[RunRow]:
    """Run a plan from start to finish and return its rows.

    The steps, in order:

    1. Choose the systems (``select_systems``).
    2. Locate each structure and build the units (``build_units``).
    3. Check the basis databases against the structures' elements
       (``check_databases``).  This comes after step 2 because it
       needs the elements, and before step 4, which is the first
       step that costs anything.
    4. Unless ``read_only``: build every unit's input files in this
       process (``prepare_units``), then hand the units to
       kaleidoscope, which runs those that have no finished run
       already (all of them under ``force``).
    5. Read every unit's run directory (``read_run``) and write the
       two result files.

    ``read_only`` skips step 4, so the tables can be made again from
    runs already on disk without launching anything.

    This function never repeats a run that failed, changes a setting
    to make one succeed, or leaves a unit out: what the table shows
    is what the plan asked for."""

    workspace = os.path.abspath(workspace)
    os.makedirs(workspace, exist_ok=True)

    systems = select_systems(plan)
    units, facts, skeletons = build_units(plan, systems, workspace)
    fit_info = check_databases(plan, systems, skeletons, allow_failed)

    # Keep a copy of the plan as it was run beside its results.
    plan_copy = os.path.join(workspace, "plan.toml")
    if os.path.abspath(plan.plan_path) != plan_copy:
        shutil.copyfile(plan.plan_path, plan_copy)

    flight = Flight(root=workspace, units=units)
    print(f"basis_gen: {len(systems)} systems, "
          f"{len(plan.bases)} basis sets, {len(units)} runs")

    if not read_only:
        parsl_config, _ = resolve_dispatch(
            dispatch_shape, partition, nodes, walltime, profile)
        flight.parsl_config = parsl_config
        prepare_units(flight, workspace)
        # One executor for the whole plan, closed in a `finally` so
        #   that a fault part-way through still releases whatever
        #   the scheduler granted.
        executor = make_executor(parsl_config)
        try:
            dispatch(flight, executor=executor, force=force)
        finally:
            executor.close()

    rows = [
        read_run(unit_run_dir(flight, unit), unit, unit_facts,
                 fit_info)
        for unit, unit_facts in zip(units, facts)]
    refuse_if_report_missing(rows)

    commit = units[0].record["imago_commit"]
    toml_path, text_path = write_results(
        workspace, plan, rows, commit)
    print(f"basis_gen: wrote {toml_path}")
    print(f"basis_gen: wrote {text_path}")
    return rows


# ============================================================
#  Command line
# ============================================================

def build_parser() -> argparse.ArgumentParser:
    """The command-line interface.  Every default is stated in the
    help text."""

    parser = argparse.ArgumentParser(
        prog="basis_gen.py",
        description=(
            "Run each selected reference system with each fitted "
            "basis set of a plan, and tabulate the outcome, the "
            "total energy, the conditioning of the overlap matrix "
            "and the time taken.  Finished runs are kept, so "
            "running a plan again launches only what is new or did "
            "not finish."))
    parser.add_argument(
        "plan",
        help="the plan file (TOML): the manifests, the selection, "
             "the basis databases and the run settings")
    parser.add_argument(
        "--workspace", default=None,
        help="directory for the run directories and the results "
             "(default: a directory named after the plan, beside "
             "the plan file)")
    parser.add_argument(
        "--dispatch", default=None,
        choices=["local", "slurm-pooled", "slurm-per-job"],
        help="where to run: 'local' runs every unit in this process "
             "and needs no cluster settings file; 'slurm-pooled' "
             "streams units through one shared allocation; "
             "'slurm-per-job' submits one scheduler job per unit "
             "(default: the cluster settings file's "
             "default_topology value)")
    parser.add_argument(
        "--partition", default=None,
        help="scheduler queue for a cluster dispatch (default: the "
             "first partition in the cluster settings file)")
    parser.add_argument(
        "--nodes", type=int, default=None,
        help="nodes per allocation for a cluster dispatch (default: "
             "the cluster settings file's nodes value)")
    parser.add_argument(
        "--walltime", default=None,
        help="time limit of the scheduler allocation for a cluster "
             "dispatch, e.g. 02:00:00; the limit on each single run "
             "is the plan's time_limit (default: the cluster "
             "settings file's walltime value)")
    parser.add_argument(
        "--profile", default=None,
        help="named cluster profile to select from the settings "
             "file (default: the file's base settings)")
    parser.add_argument(
        "--allow-failed-fit", action="store_true",
        help="use a basis whose fit record says the fit did not "
             "pass its tolerance, and mark its rows in the results "
             "(default: such a basis is refused before anything is "
             "run)")
    parser.add_argument(
        "--read-only", action="store_true",
        help="launch nothing; read the runs already in the "
             "workspace and write the results again (default: runs "
             "are dispatched)")
    parser.add_argument(
        "--force", action="store_true",
        help="run every unit again even if a finished run of it "
             "exists (default: finished runs are reused)")
    return parser


def main(argv=None) -> int:
    """Read the command line, run the plan, and return the exit
    status: 0 when the program did its work, whatever the outcomes
    of the calculations were, and 1 when it refused."""

    args = build_parser().parse_args(argv)
    try:
        plan = load_plan(args.plan)
        workspace = args.workspace or os.path.join(
            plan.plan_dir, plan.name)
        rows = run_plan(
            plan, workspace,
            dispatch_shape=args.dispatch, partition=args.partition,
            nodes=args.nodes, walltime=args.walltime,
            profile=args.profile, force=args.force,
            allow_failed=args.allow_failed_fit,
            read_only=args.read_only)
    except BasisGenError as refusal:
        sys.stderr.write(f"basis_gen: {refusal}\n")
        return 1
    sys.stdout.write(format_results_text(rows))
    return 0


def record_command():
    """Append the issued command line to a file named "command" in
    the current directory, so the exact invocation can be recovered
    later.  This is a standing project convention: each run appends
    a dated block, so the file builds up a history of how the script
    was called."""

    with open("command", "a") as cmd:
        now = datetime.now()
        stamp = now.strftime("%b. %d, %Y: %H:%M:%S")
        cmd.write(f"Date: {stamp}\n")
        cmd.write("Cmnd:")
        for argument in sys.argv:
            cmd.write(f" {argument}")
        cmd.write("\n\n")


if __name__ == "__main__":
    record_command()
    sys.exit(main())
