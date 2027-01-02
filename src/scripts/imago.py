#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

######################################################################
#
# PROGRAM: imago
#
# This is the driver script for the Imago (Orthogonalized
#   Linear Combination of Atomic Orbitals) electronic structure code.
#   It orchestrates the execution of Fortran programs that perform
#   self-consistent field (SCF) calculations and a variety of
#   post-SCF property calculations. The script manages:
#     - Input file preparation and staging
#     - Selection of the correct Fortran executable (gamma vs.
#       non-gamma k-point versions)
#     - Intermediate/temporary directory management
#     - Output file collection and renaming
#     - Checkpointing (completed calculations are skipped on
#       restart)
#     - Lock file management to prevent concurrent runs
#
# The script supports a rich set of calculation types including:
#   density of states (DOS), bond order, dipole moment,
#   polarization (MTOP), optical properties (linear and
#   nonlinear), photo-absorption cross section (PACS), sigma(E),
#   symmetric band structure (SYBD), forces, field (charge
#   density, potential, wave function), and local environment
#   (LoEn) analysis.
#
# Each calculation type can be run as:
#   - An SCF-only job (e.g., -scfdos): performs SCF with the
#     property-specific basis, then computes the property
#   - A post-SCF job (e.g., -dos): performs SCF with one basis
#     and the property calculation with a (possibly different)
#     basis
#
# Three basis set sizes are available:
#   MB = Minimal Basis, FB = Full Basis, EB = Extended Basis
#
######################################################################

import argparse as ap
import copy
import math
import os
import re
import shutil
import signal
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import datetime
from enum import Enum


# ------------------------------------------------------------------ #
#                     File Name Components                           #
# ------------------------------------------------------------------ #

# A handful of these names are also read by tools that inspect a
#   finished run from the outside -- above all tidy_scratch.py,
#   which recognizes a completed hand run by the ABSENCE of the
#   lock file and the PRESENCE of the completion marker at the end
#   of the runtime log (DESIGN 6.2.12).  Naming them once here, at
#   module level, keeps that external recognizer and this engine
#   reading from a single definition: a rename cannot silently
#   desync the two, because there is only one string to change.
LOCK_FILE = "imagoLock"
RUNTIME_FILE = "runtime"
INTERMEDIATE_LINK = "intermediate"

# The exact line the driver appends to the runtime log as it
#   closes it, marking that the run reached cleanup.  Written from
#   a `finally`, so it records that the driver finished, not that
#   the calculation succeeded (a distinction tidy_scratch.py's
#   job-tree contract depends on; DESIGN 6.2.12).
COMPLETION_MARKER = "Program Sequence Complete."


class FileNames:
    """Container for all file name components used throughout the
    program. Centralizing them here provides a quick overview of
    every file the program touches and makes renaming easy.

    File names are built by concatenating these components. For
    example, the SCF potential file is:
        edge_ + initPot + basis + dat
        => "gs_scfV-fb.dat"

    All edge-dependent output files are prefixed with the edge
    name when actually used."""

    def __init__(self):

        # Miscellaneous control and tracking files.  The three
        #   shared with external inspectors are sourced from the
        #   module constants above, so there is one definition.
        self.imago_kill = "imagoKill"
        self.imago_lock = LOCK_FILE
        self.runtime = RUNTIME_FILE
        self.intermediate = INTERMEDIATE_LINK
        self.energy = "enrg"
        self.iteration = "iter"
        self.kp_scf = "kp-scf"
        self.kp_pscf = "kp-pscf"
        # Magnetic moment. For spin polarized calculations only.
        self.moment = "mgmo"
        self.init_pot = "scfV"
        self.structure = "structure"
        self.imago = "imago"
        self.atom_pos = "atomPos"
        self.lattice = "lattice"
        # The sorted-dat <-> skeleton atom-number map makeinput
        #   writes into the run's inputs/ directory; the initial-
        #   potential producer harvests it to recover each site's
        #   species/type and assemble the DESIGN 5.2.1 label (C87).
        self.dat_skl_map = "datSkl.map"
        # The expanded full-cell skeleton makeinput writes into the
        #   run's inputs/ directory (every atom explicit, space group
        #   1, sorted/dat numbering).  The reduce-fingerprint harvest
        #   reads it as the run's actual geometry (DESIGN 5.7 / C60).
        self.fract_mi = "imago.fract-mi"

        # Replacements (SCF vs post-SCF tags).
        self.scf = "scf"
        self.pscf = "pscf"

        # File nature components (property names).
        self.dos = "dos"
        self.bond = "bond"
        self.dimo = "dimo"
        self.optc = "optc"
        self.pacs = "pacs"
        self.nlop = "nlop"
        self.sige = "sige"
        self.sybd = "sybd"
        self.force = "force"
        self.field = "field"
        self.mtop = "mtop"
        self.loen = "loen"
        self.vdim = "vdim"

        # Auxiliary suffix components (property sub-types).
        self.loci = ".loci"
        self.tot = ".t"        # total
        self.par = ".p"        # partial
        self.bo3c = ".3c"
        self.elf = ".elf"
        self.eps1 = ".eps1"
        self.eps1i = ".eps1i"
        self.eps2 = ".eps2"
        self.chi2 = ".chi2"
        self.chi1 = ".chi1"
        self.cond = ".cond"    # Optical conductivity
        self.kkc = ".kkc"      # Partial kramers-kronig
        self.extnct = ".kext"  # Extinction coefficient
        self.refrac = ".nref"  # Refractive index
        self.absorp = ".aabs"  # Absorption coefficient
        self.reflec = ".Rref"  # Reflectivity
        self.pot = ".pot"
        self.rho = ".rho"
        self.wave = ".wave"
        self.up = ".up"
        self.dn = ".dn"
        self.up_p_dn = ".up+dn"
        self.up_m_dn = ".up-dn"
        # A suffix of a suffix. Minus the neutral atom.
        self.minus_neut = "-N"
        self.profile = ".prof"
        self.bs_comp = ".bc"

        # File name extensions.
        self.plot = ".plot"
        self.raw = ".raw"
        self.out = ".out"
        self.dat = ".dat"
        self.hdf = ".hdf5"
        self.xdmf3 = ".xdmf3"


# ------------------------------------------------------------------ #
#                   Job Type Definitions                              #
# ------------------------------------------------------------------ #

# Information about which job to run for a given jobID.
# SCF only = 0
# dosSCF=101;   dosPSCF=201
# bondSCF=102;  bondPSCF=202
# dimoSCF=103;  dimoPSCF=203
# optcSCF=104;  optcPSCF=204
# pacsSCF=105;  pacsPSCF=205
# nlopSCF=106;  nlopPSCF=206
# sigeSCF=107;  sigePSCF=207
# sybdSCF=108;  sybdPSCF=208
# forceSCF=109; forcePSCF=209
# fieldSCF=110; fieldPSCF=210
# mtopSCF=111;  mtopPSCF=211
# loenPSCF=311

# The last two digits of a job ID name the kind of job, whether it
#   is done with the SCF calculation or after it. Kind 9 is the
#   force calculation, which _run_core refuses because the engine
#   cannot yet compute forces.
FORCE_JOB_KIND = 9

# The near-edge spectrum (XANES/ELNES; the job flag -pacs). It is the
#   one request that takes more than one call of the engine: see
#   run_near_edge. The job of the same kind inside the SCF call
#   (-scfpacs) is refused by _run_core, because a single call holds
#   only one of the two electronic states that the spectrum needs.
NEAR_EDGE_JOB_ID = 205
NEAR_EDGE_SCF_JOB_ID = 105

# Job number and job name of a post-SCF pass with no property: the
#   engine computes and stores the wave functions at the post-SCF
#   k-points and makes nothing from them. It has no command line flag
#   of its own; run_near_edge issues it to store the ground state's
#   wave functions.
WAVE_FUNCTION_JOB = (200, "pscf")

# Each entry: (jobID, jobName, default_scf_basis, default_pscf_basis)
# A value of None means "do not override if already set".
JOB_DEFS = {
    # SCF-only jobs (100-series): only scf basis is defaulted.
    "scfdos":   (101, "scf+dos",   "fb", None),
    "scfbond":  (102, "scf+bond",  "mb", None),
    "scfdimo":  (103, "scf+dimo",  "fb", None),
    "scfoptc":  (104, "scf+optc",  "eb", None),
    "scfpacs":  (105, "scf+pacs",  "eb", None),
    "scfnlop":  (106, "scf+nlop",  "eb", None),
    "scfsige":  (107, "scf+sige",  "fb", None),
    "scfsybd":  (108, "scf+sybd",  "fb", None),
    "scfforce": (109, "scf+force", "fb", None),
    "scffield": (110, "scf+field", "fb", None),
    "scfmtop":  (111, "scf+mtop",  "fb", None),
    # Post-SCF jobs (200-series): both bases defaulted.
    "dos":   (201, "pscf+dos",   "fb", "fb"),
    "bond":  (202, "pscf+bond",  "fb", "mb"),
    "dimo":  (203, "pscf+dimo",  "mb", "mb"),
    "optc":  (204, "pscf+optc",  "fb", "eb"),
    "pacs":  (205, "pscf+pacs",  "fb", "eb"),
    "nlop":  (206, "pscf+nlop",  "fb", "eb"),
    "sige":  (207, "pscf+sige",  "fb", "fb"),
    "sybd":  (208, "pscf+sybd",  "fb", "fb"),
    "force": (209, "pscf+force", "fb", "fb"),
    "field": (210, "pscf+field", "fb", "fb"),
    "mtop":  (211, "pscf+mtop",  "fb", "fb"),
    # Special jobs (300-series).  loen is a standalone,
    #   geometry-only job (DESIGN 5.10.2): it reads the structure
    #   and the LOEN_INPUT_DATA parameters and runs neither an
    #   SCF nor a post-SCF pass, so BOTH bases default to "no".
    #   Combining it with a basis is refused in Settings below.
    "loen":  (311, "loen",        "no", "no"),
}


# ------------------------------------------------------------------ #
#                     Edge Code Mapping                               #
# ------------------------------------------------------------------ #

# Map edge string to (QN_n, QN_l) quantum numbers.
EDGE_MAP = {
    "gs": (0, 0),
    "1s": (1, 0),
    "2s": (2, 0), "2p": (2, 1),
    "3s": (3, 0), "3p": (3, 1), "3d": (3, 2),
    "4s": (4, 0), "4p": (4, 1), "4d": (4, 2), "4f": (4, 3),
    "5s": (5, 0), "5p": (5, 1), "5d": (5, 2),
    "6s": (6, 0), "6p": (6, 1),
    "7s": (7, 0),
}

# Map basis string to numeric code.
BASIS_CODE_MAP = {"mb": 1, "fb": 2, "eb": 3}

# The option keys the imago callable API recognises (the run-time
#   selections of DESIGN 6.1.3).  A kaleidoscope wingbeat routes
#   exactly these keys to ``ScriptSettings.from_options`` and lets
#   every other key fall through to makeinput, so the makeinput/imago
#   split lives in one place and a setting migrates between the tools
#   by editing this set rather than reworking the router (DESIGN
#   6.2.10).  Kept in sync with ``_args_from_options`` below, the sole
#   reader of these keys.
OPTION_KEYS = frozenset(
    {"job", "edge", "scf_basis", "pscf_basis",
     "serialxyz", "valgrind", "time_limit", "verboseness"})

# How long the engine is given to stop after it has been asked to
#   (SIGTERM) at its time limit, before it is forced to (SIGKILL).
#   Thirty seconds is ample for a launcher such as mpirun to pass the
#   request on to every rank and for the ranks to exit.
TIME_LIMIT_GRACE_SECONDS = 30


# ------------------------------------------------------------------ #
#                  Callable API: Result and Errors                    #
# ------------------------------------------------------------------ #

# These types make imago.py callable as a library, not only
#   as a CLI (DESIGN 6.1; PSEUDOCODE 12.1). A run returns an
#   ImagoResult describing its outcome, and the CLI (main,
#   below) becomes a thin wrapper that translates that result
#   into a process exit code. Higher layers -- the ASE adapter
#   and the kaleidoscope flight runner -- call the API
#   directly and must never be killed by a sys.exit from deep
#   inside a run, so run-level failures come back as a status
#   while only environment/programmer faults raise ImagoError.

class RunStatus(Enum):
    """Outcome of a single Imago run (DESIGN 6.1.2)."""
    CONVERGED = "converged"          # ran; SCF met threshold
    NOT_CONVERGED = "not_converged"  # ran; hit iter ceiling
    FAILED = "failed"                # did not complete
    SKIPPED = "skipped"              # checkpoint: nothing to do
    TIMED_OUT = "timed_out"          # engine stopped at its limit


class ImagoError(Exception):
    """A contract-level fault that no per-job retry can fix:
    the environment is unconfigured ($IMAGO_RC / $IMAGO_TEMP /
    $IMAGO_BIN unset), the run directory is missing or holds no
    inputs, or the per-run-dir lock is already held by another
    process. Run-level failures (non-convergence, a Fortran
    abort, a missing-at-run-time input) are NOT raised; they
    come back as a FAILED / NOT_CONVERGED ImagoResult so a
    flight can record-and-continue (VISION Principle 10)."""
    pass


class EngineTimeLimit(Exception):
    """The engine was still running at the run's time limit and was
    stopped (PSEUDOCODE 48.4).  Private to this module: it is raised
    where the engine is started (``execute_program``) and caught in
    ``_run_core``, which turns it into a TIMED_OUT result.  A run
    over its limit is an outcome to be recorded -- "this calculation
    costs more than was allowed" -- and so, like every other
    run-level outcome, it never reaches the caller as an exception.

    ``seconds`` is the limit that was reached."""

    def __init__(self, seconds):
        super().__init__(seconds)
        self.seconds = seconds


def checked_time_limit(value):
    """Return a run's time limit in seconds, or None for no limit.

    The limit is written the way the job scheduler writes one,
    ``D-HH:MM:SS`` (days, hours, minutes, seconds), and the shorter
    forms ``HH:MM:SS``, ``MM:SS`` and ``SS`` are accepted.  A caller
    that already holds a number of seconds may pass the number.

    Examples: ``"1-12:00:00"`` is 129600 s, ``"02:30:00"`` is 9000 s,
    ``"45:00"`` is 2700 s and ``"90"`` is 90 s.

    The value returned is built here from the digits that were read,
    never the text that was passed in.  Anything that is not one of
    the forms above, or is not a positive length of time, raises
    ``ImagoError``: a limit that cannot be understood must not turn
    quietly into "no limit".
    """
    if value is None:
        return None

    # bool is a subclass of int in Python, and True is not a time.
    if isinstance(value, bool):
        raise ImagoError(f"time limit {value!r} is not a time")

    if isinstance(value, (int, float)):
        seconds = float(value)
    else:
        text = str(value).strip()
        # The optional days field is set off by a hyphen, and with
        #   it the clock part must be written in full.
        if "-" in text:
            days_text, clock_text = text.split("-", 1)
            clock_fields = clock_text.split(":")
            well_formed = (days_text.isdigit()
                           and len(clock_fields) == 3)
        else:
            days_text = "0"
            clock_fields = text.split(":")
            well_formed = 1 <= len(clock_fields) <= 3
        if not (well_formed
                and all(field_text.isdigit()
                        for field_text in clock_fields)):
            raise ImagoError(
                f"time limit {value!r} is not of the form "
                f"D-HH:MM:SS, HH:MM:SS, MM:SS or SS")
        # Missing leading fields are zero: "45:00" has no hours.
        while len(clock_fields) < 3:
            clock_fields.insert(0, "0")
        hours, minutes, whole_seconds = (
            int(field_text) for field_text in clock_fields)
        seconds = float(
            ((int(days_text) * 24 + hours) * 60 + minutes) * 60
            + whole_seconds)

    if not (math.isfinite(seconds) and seconds > 0.0):
        raise ImagoError(
            f"time limit {value!r} must be a positive length of time")
    return seconds


def checked_verboseness(text):
    """Return a value for the engine's ``IMAGO_VERBOSENESS`` setting,
    or None when none was asked for.

    The engine reads from that environment variable a comma-separated
    list of the kinds of output it should write, for example
    ``normal,detail`` (``src/imago/verboseness.f90`` lists the kinds).
    The engine is the judge of which names exist.  What is guaranteed
    here is only the shape -- lower-case words separated by commas --
    and the value returned is put together again from those words,
    not passed through as it came.  Anything else raises
    ``ImagoError``.
    """
    if text is None:
        return None
    words = [word.strip() for word in str(text).split(",")]
    for word in words:
        if re.fullmatch(r"[a-z]+", word) is None:
            raise ImagoError(
                f"verboseness {text!r} must be lower-case words "
                f"separated by commas, such as 'normal,detail'")
    return ",".join(words)


@dataclass
class JobIdentity:
    """Echo of which calculation ran, carried on the result."""
    edge: str
    job_name: str
    basis_scf: str
    basis_pscf: str


@dataclass
class ImagoResult:
    """The outcome of one Imago run (DESIGN 6.1.2). Returned by
    both API entry points and consumed by the CLI wrapper and
    higher layers. `outputs` maps a logical key (e.g. "scfV",
    "energy", "iteration") to an absolute path; the database
    producer harvests outputs["scfV"], trustworthy only when
    status is CONVERGED."""
    status: RunStatus
    run_dir: str
    temp_dir: str
    job: JobIdentity
    runtime_seconds: float
    outputs: dict = field(default_factory=dict)
    scf_iterations: int | None = None
    converged: bool = False
    reused_checkpoint: bool = False
    total_energy: float | None = None
    total_magnetization: float | None = None
    gap_ev: float | None = None        # band gap in eV
    gap_kind: str | None = None        # none | direct | indirect
    scf_threshold: float | None = None  # SCF convergence criterion
    #                                     used (from imago.dat)
    kpoint_mesh: list | None = None    # resolved axial counts
    #                                    [n_a, n_b, n_c] (6.1.2)
    kpoint_count: int | None = None    # k-points actually
    #                                    computed (IBZ or full)
    message: str = ""

    @property
    def success(self):
        """True iff the SCF converged (DESIGN 6.1.2)."""
        return self.status is RunStatus.CONVERGED


# ------------------------------------------------------------------ #
#                       Script Settings                               #
# ------------------------------------------------------------------ #

class ScriptSettings():
    """The instance variables of this object are the user settings
    that control the program. The variable values are pulled from
    a list that is created within a resource control file and that
    are then reconciled with command line parameters."""


    def __init__(self):
        """Load default values from the resource control file
        only. The job-type, edge, and basis fields stay unset
        until reconcile() runs -- invoked by from_command_line()
        (the CLI path) or from_options() (the callable-API
        path). Splitting construction this way is what lets the
        API build settings without a command line (DESIGN
        6.1.3). The rc file is read from $IMAGO_RC/imagorc.py."""

        # Read default variables from the resource control
        #   file in $IMAGO_RC. A missing $IMAGO_RC is a contract
        #   fault -- it cannot be fixed by retrying a job -- so
        #   it raises rather than calling sys.exit, which would
        #   kill a long-lived kaleidoscope worker (DESIGN
        #   6.1.2).
        rc_dir = os.getenv('IMAGO_RC')
        if not rc_dir:
            raise ImagoError(
                "$IMAGO_RC is not set. See instructions."
            )
        sys.path.insert(1, rc_dir)
        from imagorc import parameters_and_defaults
        default_rc = parameters_and_defaults()

        # Assign values to the settings from the rc defaults.
        self.assign_rc_defaults(default_rc)


    @classmethod
    def from_command_line(cls, argv=None):
        """Build settings from the command line (the CLI path).
        Parse argv (or sys.argv when None), reconcile against
        the rc defaults, and record the invocation to the
        `command` file. This is the historical behavior, now
        behind a named constructor (DESIGN 6.1.3)."""
        settings = cls()
        args = settings.parse_command_line(argv)
        settings.reconcile(args)
        settings.recordCLP()
        return settings


    @classmethod
    def from_options(cls, options):
        """Build settings from a plain options mapping (the
        callable-API path). No argv and no `command`-file side
        effect, so it is safe to call in-process many times.
        Recognized keys: 'job' (a JOB_DEFS key, or omitted for
        a plain SCF), 'edge' (default 'gs'), 'scf_basis',
        'pscf_basis', 'serialxyz', 'valgrind', 'time_limit' (the
        most time the engine may run, as checked_time_limit
        reads it; default no limit) and 'verboseness' (the
        engine's IMAGO_VERBOSENESS for this run; default the
        environment's own) (DESIGN 6.1.3)."""
        settings = cls()
        args = settings._args_from_options(options or {})
        settings.reconcile(args)
        return settings


    def _args_from_options(self, options):
        """Translate an options mapping into the same argparse
        namespace shape that reconcile() consumes, so a single
        reconcile() serves both entry paths. Every job-type
        dest defaults to None (the plain-SCF case); at most one
        is set, from the optional 'job' key."""
        args = ap.Namespace()
        args.scf_basis = options.get('scf_basis')
        args.pscf_basis = options.get('pscf_basis')
        args.serialxyz = options.get('serialxyz',
                                     self.serialxyz)
        args.valgrind = options.get('valgrind', self.valgrind)
        args.time_limit = options.get('time_limit')
        args.verboseness = options.get('verboseness')

        # reconcile() scans these dests to find the chosen
        #   job; all-None means a default SCF-only run.
        for job_name in JOB_DEFS:
            setattr(args, job_name, None)

        job = options.get('job')
        if job is not None:
            if job not in JOB_DEFS:
                raise ImagoError(f"unknown job type: {job}")
            setattr(args, job, options.get('edge', 'gs'))
        return args


    def assign_rc_defaults(self, default_rc):

        # Optical properties x,y,z serial vs. simultaneous.
        self.serialxyz = default_rc["serialxyz"]

        # Valgrind execution mode.
        self.valgrind = default_rc["valgrind"]


    def parse_command_line(self, argv=None):

        # Create the parser tool.
        prog_name = "imago"

        description_text = """
Driver script for the unified Imago electronic-structure code.

Orchestrates SCF and post-SCF calculations by managing input
files, selecting the correct Fortran executable, and collecting
output. Supports checkpointing: completed calculations are
skipped on restart.

EDGE is either "gs", "1s", "2s", "2p", "3s", "3p", "3d",
  "4s", "4p", "4d", "4f", "5s", "5p", "5d", "6s", "6p",
  or "7s".
BASIS is either "MB" (minimal), "FB" (full), or "EB" (extended).
"""

        epilog_text = """
PROPERTY DESCRIPTIONS:

-dos / -scfdos:
  Density of states. Default basis: FB. Outputs include TDOS
  localization index plot files (directly plottable) and a PDOS
  raw file (postprocess with makePDOS).

-bond / -scfbond:
  Bond order and Q*. Default basis: -bond uses SCF FB, post-SCF
  MB; -scfbond uses MB. Output includes bond and Q* raw files
  (postprocess with makeBOND).

-dimo / -scfdimo:
  Dipole moment. Default basis: MB. Output is a total dipole
  moment output file.

-mtop / -scfmtop:
  Polarization (multipole). Default basis: FB. Output is a
  polarization output file.

-optc / -scfoptc:
  Optical properties. Default basis: -optc uses SCF FB, post-SCF
  EB; -scfoptc uses EB. Output includes x,y,z decompositions of
  optical conductivity, epsilon1, epsilon2, energy loss function
  (ELF), refractive index, absorption coefficient, reflectivity,
  and imaginary epsilon1. Also a total eps1, eps2, and ELF file.

-pacs / -scfpacs:
  Photo-absorption cross section (the near-edge spectrum,
  XANES/ELNES). EDGE is REQUIRED and names the core orbital that
  is excited (1s, 2p, ...). Default basis: SCF FB, post-SCF EB.
  Run it in the near-edge directory that makeinput.py -xanes
  made for the target atom. One request runs four calculations:
  the self-consistent cycle of the ground state, the cycle of
  the state with a core hole, the wave functions of the ground
  state, and the wave functions of the core-hole state together
  with the transitions between the two. A cycle that has already
  converged in the directory is not repeated. The energy of the
  edge is the difference of the two total energies and is
  written into imago.dat; a value already given there is kept.
  -scfpacs is not available: one SCF call holds only one of the
  two states that the spectrum needs.

-nlop / -scfnlop:
  Nonlinear optical properties. Default basis: -nlop uses SCF FB,
  post-SCF EB; -scfnlop uses EB.

-sige / -scfsige:
  Sigma(E) curve of optical transitions near the Fermi energy.
  Default basis: FB.

-sybd / -scfsybd:
  Symmetric band structure. Default basis: FB. Should be done as
  a separate post-SCF calculation because it uses a k-point set
  that usually should not be used for the SCF part.

-force / -scfforce:
  Forces on the atoms. Not available: this version of Imago
  cannot compute forces, and a run that asks for them is refused
  with a message before anything is started.

-field / -scffield:
  Complex wave function (or real for Gamma k-point), charge
  density rho, electronic potential, spin-dependent wave function
  charge density and potential, and the difference between
  interacting and non-interacting system wave function, rho, and
  potential (with spin dependency). Also computes 1-D axial
  profiles and charge centers. Default basis: FB.

-loen:
  Local environment analysis. Quantifies the local environment
  around each atom via a cutoff factor and bispectrum components.

CHECKPOINTING:
  Checkpointing is used internally for SCF and post-SCF
  calculations. Any completed checkpointed calculations will be
  skipped if found. For example, if a job dies part way through
  SCF integrals, the job will not recompute them on restart.
  Similarly, if an SCF calculation for a specific basis is already
  complete, requesting another calculation that requires the same
  basis SCF will skip it.

Please contact Paul Rulis (rulisp@umkc.edu) regarding questions.
Defaults are given in ./imagorc.py or $IMAGO_RC/imagorc.py.
"""

        parser = ap.ArgumentParser(
            prog=prog_name,
            formatter_class=ap.RawDescriptionHelpFormatter,
            description=description_text,
            epilog=epilog_text,
        )

        # Add arguments to the parser.
        self.add_parser_arguments(parser)

        # Parse the arguments and return the results. When argv
        #   is None argparse falls back to sys.argv, preserving
        #   the CLI's behavior; the API passes an explicit list.
        return parser.parse_args(argv)


    def add_parser_arguments(self, parser):

        # SCF basis selection.
        parser.add_argument(
            '-scf', dest='scf_basis', type=str,
            default=None, metavar='BASIS',
            help='Basis for the SCF portion: MB, FB, EB, or '
                 'NO (skip SCF). Default depends on job type.'
        )

        # Post-SCF basis selection.
        parser.add_argument(
            '-pscf', dest='pscf_basis', type=str,
            default=None, metavar='BASIS',
            help='Basis for the post-SCF portion: MB, FB, EB. '
                 'Default depends on job type.'
        )

        # Serial xyz treatment for optical properties.
        parser.add_argument(
            '-serialxyz', dest='serialxyz',
            action='store_true', default=self.serialxyz,
            help='Compute optical x,y,z components in serial '
                 'fashion (conserves memory, costs time). '
                 f'Default: {self.serialxyz}'
        )

        # Valgrind execution mode.
        parser.add_argument(
            '-valgrind', dest='valgrind',
            action='store_true', default=self.valgrind,
            help='Run Fortran programs under valgrind with '
                 '--leak-check. '
                 f'Default: {self.valgrind}'
        )

        # A limit on how long the engine may run.
        parser.add_argument(
            '-timelimit', dest='time_limit', type=str,
            default=None, metavar='D-HH:MM:SS',
            help='Stop the Fortran program if it is still '
                 'running after this long, and report the run '
                 'as timed out. Written as D-HH:MM:SS; the '
                 'shorter forms HH:MM:SS, MM:SS and SS are '
                 'accepted. Default: no limit.'
        )

        # The engine's output categories for this run.
        parser.add_argument(
            '-verboseness', dest='verboseness', type=str,
            default=None, metavar='LIST',
            help='Comma-separated kinds of output the Fortran '
                 'program should write, for example '
                 '"normal,detail". Given to the program as '
                 'IMAGO_VERBOSENESS for this run only. Default: '
                 'whatever IMAGO_VERBOSENESS already holds in '
                 'the environment, or the program\'s own '
                 'default ("normal") when it is not set.'
        )

        # Create a mutually exclusive group for job types.
        #   Each flag stores two pieces of information:
        #     1. Which calculation was requested (identified
        #        by which dest is non-None after parsing).
        #     2. Which edge to use (the value stored at that
        #        dest; defaults to "gs" if not supplied).
        #   For most flags, the edge is optional (nargs='?',
        #   const='gs'). For -pacs and -scfpacs the edge is
        #   required (no nargs, so argparse demands a value).
        jobs = parser.add_mutually_exclusive_group()

        # --- SCF-only job types (100-series) --- #

        jobs.add_argument(
            '-scfdos', dest='scfdos', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + DOS calculation. '
                 'Default SCF basis: FB.'
        )
        jobs.add_argument(
            '-scfbond', dest='scfbond', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + bond order/Q*. '
                 'Default SCF basis: MB.'
        )
        jobs.add_argument(
            '-scfdimo', dest='scfdimo', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + dipole moment. '
                 'Default SCF basis: FB.'
        )
        jobs.add_argument(
            '-scfoptc', dest='scfoptc', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + optical properties. '
                 'Default SCF basis: EB.'
        )
        jobs.add_argument(
            '-scfpacs', dest='scfpacs', type=str,
            default=None, metavar='EDGE',
            help='Not available; use -pacs. The near-edge '
                 'spectrum needs the ground state and the '
                 'core-hole state, and one SCF call has only '
                 'one of them. Default: not requested.'
        )
        jobs.add_argument(
            '-scfnlop', dest='scfnlop', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + nonlinear optical properties. '
                 'Default SCF basis: EB.'
        )
        jobs.add_argument(
            '-scfsige', dest='scfsige', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + sigma(E). '
                 'Default SCF basis: FB.'
        )
        jobs.add_argument(
            '-scfsybd', dest='scfsybd', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + symmetric band structure. '
                 'Default SCF basis: FB.'
        )
        jobs.add_argument(
            '-scfforce', dest='scfforce', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + forces. Not available: the run is '
                 'refused. Default SCF basis: FB.'
        )
        jobs.add_argument(
            '-scffield', dest='scffield', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + field. '
                 'Default SCF basis: FB.'
        )
        jobs.add_argument(
            '-scfmtop', dest='scfmtop', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='SCF + polarization. '
                 'Default SCF basis: FB.'
        )

        # --- Post-SCF job types (200-series) --- #

        jobs.add_argument(
            '-dos', dest='dos', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF DOS. '
                 'Default SCF basis: FB, post-SCF: FB.'
        )
        jobs.add_argument(
            '-bond', dest='bond', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF bond order/Q*. '
                 'Default SCF basis: FB, post-SCF: MB.'
        )
        jobs.add_argument(
            '-dimo', dest='dimo', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF dipole moment. '
                 'Default SCF: MB, post-SCF: MB.'
        )
        jobs.add_argument(
            '-optc', dest='optc', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF optical properties. '
                 'Default SCF: FB, post-SCF: EB.'
        )
        jobs.add_argument(
            '-pacs', dest='pacs', type=str,
            default=None, metavar='EDGE',
            help='Near-edge spectrum (PACS) of the core edge '
                 'EDGE, which is required (1s, 2p, ...). Runs '
                 'the ground state and the core-hole state, '
                 'then the transitions between them. '
                 'Default SCF: FB, post-SCF: EB.'
        )
        jobs.add_argument(
            '-nlop', dest='nlop', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF nonlinear optical. '
                 'Default SCF: FB, post-SCF: EB.'
        )
        jobs.add_argument(
            '-sige', dest='sige', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF sigma(E). '
                 'Default SCF: FB, post-SCF: FB.'
        )
        jobs.add_argument(
            '-sybd', dest='sybd', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF symmetric band structure. '
                 'Default SCF: FB, post-SCF: FB.'
        )
        jobs.add_argument(
            '-force', dest='force', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF forces. Not available: the run is '
                 'refused. Default SCF: FB, post-SCF: FB.'
        )
        jobs.add_argument(
            '-field', dest='field', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF field. '
                 'Default SCF: FB, post-SCF: FB.'
        )
        jobs.add_argument(
            '-mtop', dest='mtop', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Post-SCF polarization. '
                 'Default SCF: FB, post-SCF: FB.'
        )
        jobs.add_argument(
            '-loen', dest='loen', nargs='?',
            const='gs', default=None, metavar='EDGE',
            help='Local environment analysis.'
        )


    def reconcile(self, args):
        """Reconcile command line arguments with rc defaults.

        This method resolves the job type, edge, and basis set
        selections. The logic mirrors the original Perl parseCLP
        subroutine where each job type flag sets two variables:
          1. The calculation type (jobID / jobName), identified
             by which argument dest is non-None.
          2. The edge (the value stored at that dest).
        Default bases are applied only if the user did not set
        them explicitly via -scf or -pscf."""

        self.serialxyz = args.serialxyz
        self.valgrind = args.valgrind

        # The two per-run controls of the engine process itself
        #   (PSEUDOCODE 48.4).  Both are None unless asked for, and
        #   a run with neither is started exactly as it always was.
        #   Each is checked and rebuilt here, so that a value that
        #   cannot be understood stops the run before it starts.
        self.time_limit = checked_time_limit(args.time_limit)
        self.verboseness = checked_verboseness(args.verboseness)

        # Track whether the user explicitly set each basis.
        scf_explicit = args.scf_basis is not None
        pscf_explicit = args.pscf_basis is not None

        # Start with the user-supplied basis or defaults.
        # String for which scf basis to use (default full).
        self.basis_scf = (
            args.scf_basis.lower()
            if scf_explicit else "fb"
        )
        # String for which pscf basis to use (default none).
        self.basis_pscf = (
            args.pscf_basis.lower()
            if pscf_explicit else "no"
        )

        # Scan the job-type dests to find which one was set.
        #   Each job-type flag has its own dest (e.g.,
        #   args.dos, args.scfdos). Exactly one will be
        #   non-None if a job flag was given, or all will be
        #   None for a default SCF-only run.
        job_type = None
        edge = None
        for name in JOB_DEFS:
            val = getattr(args, name, None)
            if val is not None:
                job_type = name
                edge = val
                break

        if job_type is None:
            # No job type specified: default SCF-only.
            self.job_id = 0
            self.job_name = "scf"
            self.edge = "gs"
        else:
            job_id, job_name, def_scf, def_pscf = (
                JOB_DEFS[job_type]
            )
            self.job_id = job_id
            self.job_name = job_name
            self.edge = edge

            # Apply default bases only if the user did not
            #   set them explicitly on the command line.
            if not scf_explicit and def_scf is not None:
                self.basis_scf = def_scf
            if not pscf_explicit and def_pscf is not None:
                self.basis_pscf = def_pscf

            # loen is a standalone, geometry-only job and never
            #   shares a run with an SCF or post-SCF pass (DESIGN
            #   5.10.2).  imago's input readers index per-type
            #   arrays by the basis code of the pass being parsed,
            #   and loen parses as a post-SCF pass, so an SCF
            #   basis alone hands the reader a zero index, and a
            #   post-SCF basis after an SCF pass re-parses onto
            #   arrays that pass left allocated.  Refuse both
            #   here, before anything runs; imago's own loen entry
            #   refuses the same combination for a hand-issued
            #   command line.
            if (self.job_id == 311
                    and (self.basis_scf != "no"
                         or self.basis_pscf != "no")):
                sys.exit(
                    "-loen is a standalone, geometry-only job: "
                    "it does not combine with an SCF or post-SCF "
                    "basis in one run. Drop -scf/-pscf (or give "
                    "-scf no -pscf no) and run the SCF or "
                    "post-SCF job separately."
                )

        # Determine numeric basis codes.
        self.basis_code_scf = BASIS_CODE_MAP.get(
            self.basis_scf, 0
        )
        self.basis_code_pscf = BASIS_CODE_MAP.get(
            self.basis_pscf, 0
        )

        # Determine edge quantum numbers.
        if self.edge not in EDGE_MAP:
            sys.exit(
                f"Error: unknown edge '{self.edge}'. "
                f"Valid: "
                f"{', '.join(EDGE_MAP.keys())}"
            )
        self.qn_n, self.qn_l = EDGE_MAP[self.edge]


    def recordCLP(self):
        with open("command", "a") as cmd:
            now = datetime.now()
            formatted_dt = now.strftime(
                "%b. %d, %Y: %H:%M:%S"
            )
            cmd.write(f"Date: {formatted_dt}\n")
            cmd.write("Cmnd:")
            for argument in sys.argv:
                cmd.write(f" {argument}")
            cmd.write("\n\n")


# ------------------------------------------------------------------ #
#                      File Operation Helpers                         #
# ------------------------------------------------------------------ #

def safe_copy(src, dst, runtime_fh):
    """Copy src to dst. If src does not exist but dst does,
    log and skip. Dies on failure."""
    if not os.path.exists(src) and os.path.exists(dst):
        runtime_fh.write(
            f"{src} not found but {dst} exists. "
            f"No copy done.\n"
        )
        return
    try:
        shutil.copy2(src, dst)
    except Exception as e:
        sys.exit(f"Cannot copy {src} to {dst}. {e}")


def safe_move(src, dst, runtime_fh):
    """Move src to dst. If src does not exist but dst does,
    log and skip. Dies on failure."""
    if not os.path.exists(src) and os.path.exists(dst):
        runtime_fh.write(
            f"{src} not found but {dst} exists. "
            f"No move done.\n"
        )
        return
    try:
        shutil.move(src, dst)
    except Exception as e:
        sys.exit(f"Cannot move {src} to {dst}. {e}")


def safe_append(src, dst, skip_lines, runtime_fh):
    """Append src to dst, skipping the first skip_lines lines
    of src. If dst does not exist, copy src entirely. If src
    does not exist but dst does, log and skip."""
    if not os.path.exists(dst):
        try:
            shutil.copy2(src, dst)
        except Exception as e:
            sys.exit(
                f"Cannot full append {src} to {dst}. {e}"
            )
        return
    if not os.path.exists(src) and os.path.exists(dst):
        runtime_fh.write(
            f"{src} not found but {dst} exists. "
            f"No append done.\n"
        )
        return
    try:
        with open(src, 'r') as f_in:
            lines = f_in.readlines()
        # skip_lines is 1-based (like tail -n +N).
        with open(dst, 'a') as f_out:
            for line in lines[skip_lines - 1:]:
                f_out.write(line)
    except Exception as e:
        sys.exit(
            f"Cannot append {src} to {dst}. {e}"
        )


def safe_delete(path):
    """Delete a file. Dies on failure."""
    try:
        os.remove(path)
    except Exception as e:
        sys.exit(f"Cannot delete {path}. {e}")


def imago_exit(msg, runtime_fh):
    """Record a reason for exiting to the RUNTIME file and
    exit the script."""
    runtime_fh.write(f"{msg}\n")
    runtime_fh.close()
    sys.exit(msg)


# ------------------------------------------------------------------ #
#                   XC Code / Spin Polarization                       #
# ------------------------------------------------------------------ #

def xc_code_spin(proj_home, inputs, fn):
    """Determine the XC code from imago.dat and look up the
    spin polarization value from the XC functional database.

    This subroutine reads the XC_CODE from the imago.dat input
    file and cross-references it with the xc_code.dat database
    to determine whether the calculation is spin polarized.

    Returns:
        int: 1 for non-spin-polarized, 2 for spin-polarized.
    """

    # Locate and open imago.dat for reading.
    imago_path = os.path.join(
        proj_home, f"{fn.imago}{fn.dat}"
    )
    if not os.path.exists(imago_path):
        imago_path = os.path.join(
            inputs, f"{fn.imago}{fn.dat}"
        )
    if not os.path.exists(imago_path):
        sys.exit(
            f"No {fn.imago}{fn.dat} input file found "
            f"in {proj_home} or {inputs}."
        )

    # Read the IMAGODAT file looking for XC_CODE.
    xc_code = None
    with open(imago_path, 'r') as f:
        for line in f:
            if "XC_CODE" in line:
                next_line = next(f).strip()
                xc_code = next_line.split()[0]
                break

    if xc_code is None:
        sys.exit("XC_CODE not found in imago.dat.")

    # Open XC functional database file for reading.
    imago_data = os.environ.get('IMAGO_DATA', '')
    db_path = os.path.join(imago_data, "xc_code.dat")
    if not os.path.exists(db_path):
        sys.exit(
            "Could not open XC functional database file "
            f"for reading: {db_path}"
        )

    # Search the database for the row whose code matches.  A data row
    # has at least five whitespace-separated fields:
    #
    ##   name   code   spin   rel   gga
    #
    # The code is compared as a NUMBER with the second field only.
    # Testing whether the code text occurs anywhere in the line would
    # be wrong as soon as any other field could contain those digits.
    # Lines with fewer than five fields (the header's count line) and
    # lines whose second field is not a number (the header itself,
    # and the lines of explanation that follow the last row) are
    # passed over.
    try:
        wanted_code = int(xc_code)
    except ValueError:
        sys.exit(
            f"XC_CODE in {imago_path} is not an integer: {xc_code}"
        )

    with open(db_path, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) < 5:
                continue
            try:
                row_code = int(parts[1])
            except ValueError:
                continue
            if row_code == wanted_code:
                return int(parts[2])

    # No row matched.  The Fortran program stops on the same
    # condition; stopping here too gives the message before any
    # work is done, and avoids guessing a spin count.
    sys.exit(
        f"XC_CODE {wanted_code} (from {imago_path}) is not in the "
        f"table of exchange-correlation codes: {db_path}"
    )


# ------------------------------------------------------------------ #
#                  Temporary Directory Setup                           #
# ------------------------------------------------------------------ #

def get_temp_dir():
    """Determine the location for the temporary storage
    directory based on the name of the current directory.

    The function finds the user's home directory component in
    the current path and appends everything after it to the
    $IMAGO_TEMP base directory. This creates a parallel
    directory structure under the temp location."""
    directory = os.getcwd()
    directories = directory.split('/')
    user = os.environ.get('USER', '')
    imago_temp = os.environ.get('IMAGO_TEMP', '')

    # Look for the directory where the username is specified.
    #   Once found, append the remaining directories to the
    #   temp directory.
    found = False
    temp = imago_temp
    for d in directories:
        if found:
            temp = os.path.join(temp, d)
        if d == user:
            found = True

    return temp


def init_directories(fn):
    """Initialize the directories used by the script.

    Sets up the project home directory, inputs directory, and
    temporary storage directory. Creates a symbolic link named
    'intermediate' pointing to the temp directory. If an
    existing link points to the wrong location, it is renamed
    with a FIXME suffix and a new link is created.

    Returns:
        tuple: (proj_home, inputs, temp) directory paths.
    """

    # Define the project's home directory.
    proj_home = os.getcwd()

    # Define the location where the input files are kept.
    inputs = os.path.join(proj_home, "inputs")

    # Determine the location for the temporary storage
    #   directory based on the name of the current directory.
    temp = get_temp_dir()

    # Create the temp directory if it does not already exist.
    os.makedirs(temp, exist_ok=True)

    # If a link to the temp directory does not yet exist, then
    #   create one. If a link already exists but points to the
    #   wrong place, then rename the existing link and create
    #   a new one.
    intermediate = fn.intermediate
    if not os.path.exists(intermediate):
        os.symlink(temp, intermediate)
    else:
        # Check where the existing link points.
        if os.path.islink(intermediate):
            current_target = os.readlink(intermediate)
        else:
            current_target = None
        if current_target != temp:
            safe_move(
                intermediate,
                intermediate + "FIXME",
                sys.stderr,
            )
            os.symlink(temp, intermediate)

    return proj_home, inputs, temp


# ------------------------------------------------------------------ #
#                        IO Initialization                            #
# ------------------------------------------------------------------ #

def init_io(proj_home, fn):
    """Initialize IO for storing results to the RUNTIME file.

    Opens (or creates) the runtime log file and redirects
    stderr to it.

    Returns:
        file: The open RUNTIME file handle for writing.
    """
    runtime_path = os.path.join(proj_home, fn.runtime)

    # Open the RUNTIME file for appending (or create it).
    runtime_fh = open(runtime_path, 'a')

    return runtime_fh


# ------------------------------------------------------------------ #
#                   Executable Initialization                         #
# ------------------------------------------------------------------ #

def _kp_value_tokens(lines, label, kp_path):
    """Return the whitespace-split tokens of the value line that
    follows ``label`` in a k-point file's lines.

    ``readKPoints`` in ``src/imago/kpoints.f90`` -- the
    authoritative grammar -- consumes the file as label/value pairs,
    checking every label by name (``readAndCheckLabel``) before
    reading the value line beneath it.  Locating each value by its
    label here mirrors that behavior, so a grammar change that
    inserts or reorders fields shifts nothing this script reads: a
    moved field is found wherever it lands, and a missing label is a
    loud error naming the file and the field, just as the Fortran
    reader refuses a malformed file rather than misreading it.

    Args:
        lines: the k-point file's lines, in file order.
        label: the field's label text, e.g. ``NUM_KP_A_B_C``.
        kp_path: path of the file, used in the error message only.

    Returns:
        list[str]: the tokens of the line following the label line.
    """
    for index, line in enumerate(lines[:-1]):
        tokens = line.split()
        if tokens and tokens[0] == label:
            return lines[index + 1].split()
    sys.exit(
        f"Label {label} not found in {kp_path}; the file does not "
        f"follow the k-point grammar of readKPoints (kpoints.f90)."
    )


def check_gamma_kp(kp_file, inputs):
    """Open a kpoint file and check if it requests a gamma
    kpoint (single k-point at 0,0,0).

    The detection logic depends on the kpoint style code, the value
    under the ``KPOINT_STYLE_CODE`` label.  Three styles are
    supported.  All of them share four leading label/value pairs --
    ``KPOINT_STYLE_CODE``, ``KPOINT_INTG_CODE``,
    ``NUM_TETRA_DIAGONALS``, and ``SYMMETRIZE_LAT_PARTIALS`` -- and
    diverge after that.  See ``readKPoints`` in
    ``src/imago/kpoints.f90`` for the authoritative file grammar.
    Every value is located by its LABEL (``_kp_value_tokens``
    above), never by a fixed line offset, so this mirror survives
    grammar changes that insert or reorder fields.

    Style code 0 (explicit list, legacy): ``NUM_BLOCH_VECTORS``
    carries the total kpoint count, and the explicit kpoint lines
    follow the ``NUM_WEIGHT_KA_KB_KC`` header, each written as
    ``<index> <weight> <ka> <kb> <kc>`` -- so the first kpoint's
    coordinates are tokens 2..4 of the line after that header.

    Style code 1 (axial counts; produced by mesh mode):
    ``NUM_KP_A_B_C`` holds the per-axis kpoint counts and
    ``KP_SHIFT_A_B_C`` the per-axis mesh shift.

    Style code 2 (density; produced by ``-kpd``):
    ``MIN_KP_LINE_DENSITY`` gives the requested density as a float
    (e.g. 200.0); mesh sizing is deferred to Imago at runtime.

    Returns:
        bool: True if this is a gamma-point-only calculation
        and the gamma-specialized executable can be used.
    """
    kp_path = os.path.join(inputs, kp_file)
    if not os.path.exists(kp_path):
        sys.exit(
            f"Cannot open {kp_path} for reading."
        )

    with open(kp_path, 'r') as f:
        lines = f.readlines()

    style_code = int(
        _kp_value_tokens(lines, 'KPOINT_STYLE_CODE', kp_path)[0])

    if style_code == 0:
        # Legacy explicit-list path.  Gamma-only means exactly one
        #   listed kpoint, and that kpoint sitting at the origin.
        #   The count test short-circuits first, so the coordinate
        #   reads only happen on a one-kpoint file where the line
        #   after the header is guaranteed to be a kpoint line.
        num_kp = int(
            _kp_value_tokens(lines, 'NUM_BLOCH_VECTORS', kp_path)[0])
        kp_line = _kp_value_tokens(lines, 'NUM_WEIGHT_KA_KB_KC',
                                   kp_path)
        return (num_kp == 1
                and float(kp_line[2]) == 0.0
                and float(kp_line[3]) == 0.0
                and float(kp_line[4]) == 0.0)

    if style_code == 1:
        # Axial-count path.  A gamma-only mesh corresponds to
        #   exactly one kpoint along each reciprocal axis and zero
        #   shift on every axis -- any other combination produces a
        #   multi-point mesh that the general executable must
        #   handle.
        axial = [int(x) for x in _kp_value_tokens(
            lines, 'NUM_KP_A_B_C', kp_path)[:3]]
        shift = [float(x) for x in _kp_value_tokens(
            lines, 'KP_SHIFT_A_B_C', kp_path)[:3]]
        return (axial == [1, 1, 1]
                and all(s == 0.0 for s in shift))

    if style_code == 2:
        # Density-mode files defer mesh sizing to Imago at
        #   runtime, where the per-axis counts are
        #   computed from the reciprocal lattice and the
        #   requested volume density.  The script has no
        #   reciprocal lattice in hand, so it cannot decide
        #   gamma-only here.  Returning False routes the
        #   job to the general executable, which is always
        #   correct (and gamma-mode would only buy a
        #   speedup that density-mode users are not asking
        #   for in the first place).
        return False

    sys.exit(
        f"Unrecognized KPOINT_STYLE_CODE {style_code} "
        f"in {kp_path}; cannot determine gamma status."
    )


def init_exes(settings, fn, inputs):
    """Initialize the executables and execution method.

    Determines whether to use the gamma-point version
    (imagoG) or the general k-point version (imago) of
    the executable.  This is the ONE place that decision is
    made: the k-point files decide it in general, and two
    job families override them (DESIGN 3.6).  A symmetric
    band structure walks a path of k-points, and a modern-
    theory-of-polarization run walks strings of k-points on
    a full mesh; both are sets of general k-points that only
    the general (complex) executable can evaluate -- the
    gamma executable's integrals are real and hold for the
    origin alone, and the polarization routine exists only in
    the general build.

    Returns:
        tuple: (executable, exe_mechanism, sub_mechanism)
    """
    bin_dir = os.environ.get('IMAGO_BIN', '')

    # Open each kpoint file and check if it requests a
    #   gamma kpoint.
    do_gamma_scf = check_gamma_kp(
        f"{fn.kp_scf}{fn.dat}", inputs
    )
    do_gamma_pscf = check_gamma_kp(
        f"{fn.kp_pscf}{fn.dat}", inputs
    )

    # A symmetric band structure (job 108 = SCF+SYBD, 208 =
    #   PSCF SYBD) always runs on the general executable,
    #   whatever the k-point files say: the path k-points are
    #   generated inside imago from the band-path input, and
    #   the gamma executable cannot evaluate them.  (The SCF
    #   potential a PSCF band-structure job reads is the same
    #   file either executable writes, so a gamma SCF followed
    #   by a general-executable band structure is a valid
    #   sequence.)
    #
    # A modern-theory-of-polarization run (111 = SCF+MTOP,
    #   211 = PSCF MTOP) is routed the same way, and for the
    #   same reason: imago builds the polarization mesh itself
    #   from the MTOP_INPUT_DATA counts, and only the general
    #   build holds the polarization routine.  Those counts are
    #   written by makeinput from the post-SCF mesh request, so
    #   a deck whose post-SCF group is Gamma carries the
    #   '0 0 0' sentinel there -- a mesh with no strings for the
    #   Berry phase to walk.  Refuse that deck here, before any
    #   executable runs, with the remedy spelled out (imago
    #   itself also stops on a non-positive MTOP count, so a
    #   hand-edited input fails loudly rather than dividing by
    #   zero).
    if settings.job_id in (108, 208):
        executable = "imago"
    elif settings.job_id in (111, 211):
        if do_gamma_pscf:
            sys.exit(
                "a modern-theory-of-polarization run "
                "(-mtop / -scfmtop) walks strings of k-points "
                "on a full mesh, but this deck's post-SCF "
                "k-point group is Gamma, so its MTOP mesh is "
                "the empty '0 0 0' sentinel. Regenerate the "
                "input with a post-SCF mesh (makeinput.py "
                "-pscfkp or -pscfkpd) and run again."
            )
        executable = "imago"

    # Otherwise the k-point files decide: gamma in both
    #   groups selects the gamma executable, general in both
    #   selects the general one, and a mix is refused below.
    elif do_gamma_scf and do_gamma_pscf:
        executable = "imagoG"
    elif not do_gamma_scf and not do_gamma_pscf:
        executable = "imago"
    else:
        # NEED TO FIX! If someone runs an SCF gamma and then
        #   a postSCF non-gamma, we need to switch executables
        #   when going from SCF to postSCF. I.e., two
        #   different executions would need to be run. For now,
        #   we just tell the user to do two separate
        #   calculations explicitly.
        sys.exit(
            "Attempting mixed gamma/non-gamma calculations. "
            "Run separately."
        )

    # Set the command line execution mechanism.
    if not settings.valgrind:
        exe_mechanism = "time"
    else:
        exe_mechanism = "time valgrind --leak-check=yes"

    # Determine the mechanism for submitting a serial imago
    #   job.
    sub_mechanism = os.environ.get('IMAGO_EXE', '')

    return executable, exe_mechanism, sub_mechanism


# ------------------------------------------------------------------ #
#                     Input File Management                           #
# ------------------------------------------------------------------ #

def manage_input(settings, fn, proj_home, inputs, temp,
                 runtime_fh):
    """Check for the input files needed for this job.

    Checks for the primary 'imago' input file and the system
    structure in the home directory; if not found, copies them
    from the inputs directory. Copies the universally required
    input files to fort.* unit numbers in the intermediate
    directory. Handles kpoint files and potential coefficient
    files based on the job type."""

    dat = fn.dat

    # Check for the primary "imago" input file and the system
    #   structure in the home directory and if they are not
    #   there, get them from the inputs directory.
    imago_dat = f"{fn.imago}{dat}"
    struct_dat = f"{fn.structure}{dat}"
    if not os.path.exists(
            os.path.join(proj_home, imago_dat)):
        safe_copy(
            os.path.join(inputs, imago_dat),
            os.path.join(proj_home, imago_dat),
            runtime_fh,
        )
    if not os.path.exists(
            os.path.join(proj_home, struct_dat)):
        safe_copy(
            os.path.join(inputs, struct_dat),
            os.path.join(proj_home, struct_dat),
            runtime_fh,
        )

    # Copy the universally required input files into the
    #   intermediate dir.
    safe_copy(
        os.path.join(proj_home, imago_dat),
        "fort.5", runtime_fh,
    )
    safe_copy(
        os.path.join(proj_home, struct_dat),
        "fort.4", runtime_fh,
    )

    # Check for the set of kpoints needed for the job.
    kp_scf_dat = f"{fn.kp_scf}{dat}"
    kp_pscf_dat = f"{fn.kp_pscf}{dat}"

    if 0 <= settings.job_id < 200:
        # Doing an SCF job only.
        if not os.path.exists(
                os.path.join(proj_home, kp_scf_dat)):
            safe_copy(
                os.path.join(inputs, kp_scf_dat),
                os.path.join(proj_home, kp_scf_dat),
                runtime_fh,
            )
        safe_copy(
            os.path.join(proj_home, kp_scf_dat),
            "fort.15", runtime_fh,
        )
        get_pot_coeffs(
            settings.basis_scf, settings.edge, fn,
            proj_home, inputs, runtime_fh,
        )
    elif 200 <= settings.job_id < 300:
        # Doing a postSCF job.
        if not os.path.exists(
                os.path.join(proj_home, kp_pscf_dat)):
            safe_copy(
                os.path.join(inputs, kp_pscf_dat),
                os.path.join(proj_home, kp_pscf_dat),
                runtime_fh,
            )
        safe_copy(
            os.path.join(proj_home, kp_pscf_dat),
            "fort.16", runtime_fh,
        )
        get_pot_coeffs(
            settings.basis_pscf, settings.edge, fn,
            proj_home, inputs, runtime_fh,
        )

        # If the SCF part does not have an explicit "NO" for
        #   the basis, then we should also copy the scf
        #   kpoints.
        if settings.basis_code_scf > 0:
            if not os.path.exists(
                    os.path.join(proj_home, kp_scf_dat)):
                safe_copy(
                    os.path.join(inputs, kp_scf_dat),
                    os.path.join(proj_home, kp_scf_dat),
                    runtime_fh,
                )
            safe_copy(
                os.path.join(proj_home, kp_scf_dat),
                "fort.15", runtime_fh,
            )
    elif settings.job_id == 311:
        # A local environment (LoEn) job. Like a post SCF job.
        if not os.path.exists(
                os.path.join(proj_home, kp_pscf_dat)):
            safe_copy(
                os.path.join(inputs, kp_pscf_dat),
                os.path.join(proj_home, kp_pscf_dat),
                runtime_fh,
            )
        safe_copy(
            os.path.join(proj_home, kp_pscf_dat),
            "fort.16", runtime_fh,
        )
        get_pot_coeffs(
            settings.basis_pscf, settings.edge, fn,
            proj_home, inputs, runtime_fh,
        )

        # If the SCF part does not have an explicit "NO" for
        #   the basis, then we should also copy the scf
        #   kpoints.
        if settings.basis_code_scf > 0:
            if not os.path.exists(
                    os.path.join(proj_home, kp_scf_dat)):
                safe_copy(
                    os.path.join(inputs, kp_scf_dat),
                    os.path.join(proj_home, kp_scf_dat),
                    runtime_fh,
                )
            safe_copy(
                os.path.join(proj_home, kp_scf_dat),
                "fort.15", runtime_fh,
            )

    # Check for a potential coefficient file for SCF
    #   calculations.
    if settings.basis_code_scf > 0:
        init_pot_dat = f"{fn.init_pot}{dat}"
        if not os.path.exists(
                os.path.join(proj_home, init_pot_dat)):
            safe_copy(
                os.path.join(inputs, init_pot_dat),
                os.path.join(proj_home, init_pot_dat),
                runtime_fh,
            )


def get_pot_coeffs(task_basis, edge, fn, proj_home,
                   inputs, runtime_fh):
    """Search for a suitable set of potential coefficients.

    The search order is:
      1. Same edge and basis as the current task
      2. Same edge, alternative bases (EB, FB, MB)
      3. Ground state with the current basis
      4. Ground state, alternative bases (EB, FB, MB)
      5. Initial non-SCF potential in project home
      6. Initial non-SCF potential in inputs directory

    The first match found is copied to fort.8 for use by
    the Fortran programs."""

    dat = fn.dat
    init_pot = fn.init_pot
    edge_ = f"{edge}_"
    basis = f"-{task_basis}"
    alt_basis_list = ["-eb", "-fb", "-mb"]

    # Check for the potential from the same edge and basis
    #   of the current task.
    pot_path = os.path.join(
        proj_home, f"{edge_}{init_pot}{basis}{dat}"
    )
    if os.path.exists(pot_path):
        safe_copy(pot_path, "fort.8", runtime_fh)
        runtime_fh.write(
            f"Using {edge_}{init_pot}{basis}{dat}\n"
        )
        return

    # Check each of the alternative basis sets for the
    #   current edge.
    for alt_basis in alt_basis_list:
        pot_path = os.path.join(
            proj_home,
            f"{edge_}{init_pot}{alt_basis}{dat}",
        )
        if os.path.exists(pot_path):
            safe_copy(pot_path, "fort.8", runtime_fh)
            runtime_fh.write(
                f"Using "
                f"{edge_}{init_pot}{alt_basis}{dat}\n"
            )
            return

    # Check the ground state of the current basis.
    pot_path = os.path.join(
        proj_home, f"gs_{init_pot}{basis}{dat}"
    )
    if os.path.exists(pot_path):
        safe_copy(pot_path, "fort.8", runtime_fh)
        runtime_fh.write(
            f"Using gs_{init_pot}{basis}{dat}\n"
        )
        return

    # Check each of the alternative basis sets for the
    #   ground state.
    for alt_basis in alt_basis_list:
        pot_path = os.path.join(
            proj_home,
            f"gs_{init_pot}{alt_basis}{dat}",
        )
        if os.path.exists(pot_path):
            safe_copy(pot_path, "fort.8", runtime_fh)
            runtime_fh.write(
                f"Using gs_{init_pot}{alt_basis}{dat}\n"
            )
            return

    # Check for the initial non-scf potential in the project
    #   home directory.
    pot_path = os.path.join(
        proj_home, f"{init_pot}{dat}"
    )
    if os.path.exists(pot_path):
        runtime_fh.write(
            f"Using {init_pot}{dat} from {proj_home}.\n"
        )
        safe_copy(pot_path, "fort.8", runtime_fh)
        return

    # Check for the initial non-scf potential in the inputs
    #   directory.
    pot_path = os.path.join(inputs, f"{init_pot}{dat}")
    if os.path.exists(pot_path):
        runtime_fh.write(
            f"Using {init_pot}{dat} from {inputs}.\n"
        )
        safe_copy(pot_path, "fort.8", runtime_fh)
        return


# ------------------------------------------------------------------ #
#                     Program Execution                               #
# ------------------------------------------------------------------ #

def execute_program(job_clp, settings, fn, bin_dir,
                    executable, exe_mechanism,
                    sub_mechanism, spin_pol, runtime_fh):
    """Execute the requested Fortran program.

    Constructs and runs the command line for the Imago Fortran
    executable. After execution, handles secondary jobs that
    must run immediately afterwards:
      - SYBD (jobID % 100 == 8): runs makeSYBD.py
      - OPTC/NLOP (jobID % 100 == 4 or 6): runs imagoKKc
        for Kramers-Kronig conversion, and processPOPTC for
        partial optical properties if applicable.

    Finally, checks for the fort.2 success file that signals
    the Fortran executable completed without abortive error.
    """

    # Call the executable.  Which executable (gamma or general)
    #   was decided once, in init_exes, including the band-
    #   structure override; nothing is re-decided here.
    cmd = (
        f"{sub_mechanism} {exe_mechanism} "
        f"{bin_dir}/{executable} {job_clp}"
    )

    # The engine's environment is this process's own, with one
    #   possible addition: the kinds of output asked for through
    #   the verboseness setting (PSEUDOCODE 48.4).  It is set in a
    #   COPY handed to the one engine process, never in os.environ,
    #   so a long-lived caller that drives many runs (a kaleidoscope
    #   worker) is left exactly as it was.
    engine_env = dict(os.environ)
    if settings.verboseness is not None:
        engine_env["IMAGO_VERBOSENESS"] = settings.verboseness

    # The command is a launcher, `time`, and the engine, given to a
    #   shell, so what runs is a small TREE of processes.  A run
    #   with a time limit must be able to stop all of that tree, and
    #   only a process group reaches all of it; so a limited run
    #   starts its engine in a session (and so a process group) of
    #   its own.  A run without a limit is started exactly as it
    #   always has been -- in particular it stays in the terminal's
    #   own group, where an interrupt typed at the keyboard reaches
    #   the engine directly.
    time_limit = settings.time_limit
    is_limited = time_limit is not None
    engine = subprocess.Popen(
        cmd, shell=True,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        text=True, env=engine_env,
        start_new_session=is_limited,
    )
    over_limit = False
    try:
        engine_out, engine_err = engine.communicate(
            timeout=time_limit)
    except subprocess.TimeoutExpired:
        # The limit was reached.  Ask the whole tree to stop, wait
        #   a short while for it to do so, and only then force it.
        over_limit = True
        os.killpg(engine.pid, signal.SIGTERM)
        try:
            engine_out, engine_err = engine.communicate(
                timeout=TIME_LIMIT_GRACE_SECONDS)
        except subprocess.TimeoutExpired:
            os.killpg(engine.pid, signal.SIGKILL)
            engine_out, engine_err = engine.communicate()
    except BaseException:
        # An interrupt, or any other fault while waiting.  Do not
        #   leave an engine running that nothing is waiting for.
        if is_limited:
            os.killpg(engine.pid, signal.SIGKILL)
        else:
            engine.kill()
        engine.communicate()
        raise

    runtime_fh.write(engine_out)
    if engine_err:
        runtime_fh.write(engine_err)

    if over_limit:
        # Say why in the runtime file, where a person looking at the
        #   run directory will read it, and hand the outcome up.  The
        #   engine's own output so far stays in the scratch
        #   directory (reachable through the `intermediate` link):
        #   it is not moved into place, exactly as after any run
        #   that did not complete.
        runtime_fh.write(
            f"Engine stopped at the time limit of "
            f"{time_limit:.0f} s.\n")
        raise EngineTimeLimit(time_limit)

    # In certain cases secondary jobs need to be run
    #   immediately afterwards.
    if settings.job_id % 100 == 8:  # SYBD
        subprocess.run(
            f"{bin_dir}/makeSYBD.py -dat fort.5 -out fort.20 "
            f"-raw fort.31 -plot fort.41",
            shell=True,
        )
        if spin_pol == 2:  # Spin polarized case
            subprocess.run(
                f"{bin_dir}/makeSYBD.py -dat fort.5 "
                f"-out fort.20 -raw fort.32 -plot fort.42",
                shell=True,
            )
    elif settings.job_id % 100 in (4, 6):  # OPTC or NLOP
        # Perform the Kramers-Kronig conversion of eps2 to
        #   eps1 for the linear optical properties and of
        #   chi2 to chi1 for the nonlinear optical properties.
        #   Also compute the energy loss function (all done in
        #   imagoKKc). We need to pass the program the number
        #   of lines in the input file and which set of file
        #   numbers to use. A 1 means use the spin up or
        #   default file numbers, and a 2 means use the spin
        #   down file numbers.
        result = subprocess.run(
            "wc -l fort.50",
            shell=True, capture_output=True, text=True,
        )
        optc_lines = result.stdout.split()[0]

        # The optc, poptc, and nlop calculations all need to
        #   run imagoKKc on the "standard" total eps2.

        # We always use the #1 file numbers.
        subprocess.run(
            f"{bin_dir}/imagoKKc "
            f"{optc_lines} 1 0 1",
            shell=True, capture_output=True, text=True,
        )

        # We only use the #2 set of file numbers for the
        #   spin polarized calculations.
        if spin_pol == 2:
            subprocess.run(
                f"{bin_dir}/imagoKKc "
                f"{optc_lines} 2 0 1",
                shell=True,
                capture_output=True, text=True,
            )

        # If we are doing the partial optical properties,
        #   call processPOPTC.py for the imagoKKc calculation.
        #   (The fort.209 file contains the information
        #   needed to produce partial epsilon1 using
        #   Kramers-Kronig conversion. It is only produced
        #   by partial optical properties calculations.)
        #   The processPOPTC.py script will repeatedly call
        #   the imagoKKc program, once per partial pair.
        if os.path.exists("fort.209"):

            # A non-spin-polarized run carries only the "up
            #   or total" channel. A spin polarized run needs
            #   both channels processed separately because
            #   each one reads its own raw partial eps2 file
            #   (fort.250 for channel 1, fort.251 for 2).
            if spin_pol == 1:
                poptc_channels = (1,)
            else:
                poptc_channels = (1, 2)

            for channel in poptc_channels:
                poptc_result = subprocess.run(
                    f"{bin_dir}/processPOPTC.py -s {channel}",
                    shell=True,
                    capture_output=True, text=True,
                )

                # Record whatever the post-processor said. A
                #   silent call here is how a broken partial
                #   optical properties pipeline stays hidden:
                #   the total spectra still appear and only
                #   the partial files quietly go missing.
                runtime_fh.write(poptc_result.stdout)
                if poptc_result.stderr:
                    runtime_fh.write(poptc_result.stderr)

    # Check for the existence of the fort.2 file that signals
    #   completion of the fortran executable without abortive
    #   error.
    if not os.path.exists("fort.2"):
        imago_exit(
            "Fortran success file missing. Exiting Script.",
            runtime_fh,
        )
    else:
        os.remove("fort.2")


# ------------------------------------------------------------------ #
#                     Output File Management                          #
# ------------------------------------------------------------------ #

def manage_output(settings, fn, proj_home, spin_pol,
                  runtime_fh):
    """Manage the output files produced by the Fortran programs.

    Copies and moves fort.* files to their proper named
    locations in both the intermediate directory (for
    archival) and the project home directory (for the user).
    The naming convention encodes the edge, job name, basis,
    and property type.

    The operations are organized by job type (jobID % 100)
    and handle both spin-polarized and non-spin-polarized
    cases."""

    job_id = settings.job_id
    edge_ = f"{settings.edge}_"

    # Define the basis tag.
    if 0 <= job_id < 200:
        basis = f"-{settings.basis_scf}"
    elif 200 <= job_id < 300:
        basis = f"-{settings.basis_pscf}"
    else:
        basis = "-fb"

    jn = settings.job_name
    ph = proj_home
    rt = runtime_fh

    # --- SCF output (always produced unless basis is NO) --- #
    if job_id < 200 or settings.basis_scf != "no":
        safe_append(
            "fort.7",
            f"{edge_}{jn}{basis}.{fn.iteration}.7",
            2, rt,
        )
        safe_append(
            "fort.7",
            f"{ph}/{edge_}{fn.iteration}{basis}{fn.dat}",
            2, rt,
        )
        safe_delete("fort.7")
        safe_copy(
            "fort.14",
            f"{edge_}{jn}{basis}.{fn.energy}.14",
            rt,
        )
        safe_move(
            "fort.14",
            f"{ph}/{edge_}{fn.energy}{basis}{fn.dat}",
            rt,
        )
        safe_move(
            "fort.15",
            f"{fn.kp_scf}.15",
            rt,
        )
        safe_copy(
            "fort.8",
            f"{edge_}{jn}{basis}.SCFV.8",
            rt,
        )
        safe_move(
            "fort.8",
            f"{ph}/{edge_}{fn.init_pot}{basis}{fn.dat}",
            rt,
        )
        if os.path.exists("fort.1000"):
            safe_copy(
                "fort.1000",
                f"{edge_}{jn}{basis}.iterTDOS.1000",
                rt,
            )
            safe_move(
                "fort.1000",
                f"{ph}/{edge_}{jn}{basis}"
                f".iterTDOS{fn.plot}",
                rt,
            )
    else:
        # A "-scf no" run (e.g. a loen pass) reads the converged
        #   potential in on fort.8 but produces no SCF output, so
        #   the SCF block above is skipped and fort.8 is left
        #   behind in the scratch directory.  It is only a copy of
        #   the inputs/ scfV.dat the run was handed, so discard it
        #   rather than leave a stray fort.## file in scratch.
        if os.path.exists("fort.8"):
            safe_delete("fort.8")

    # --- Property-specific output --- #

    if job_id % 100 == 1:  # Density of states
        _manage_dos_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 2:  # Bond order + Q*
        _manage_bond_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 3:  # Dipole moment
        _manage_dimo_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 4:  # Optical properties
        _manage_optc_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 5:  # PACS
        _manage_pacs_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 6:  # Nonlinear optical
        _manage_nlop_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 7:  # Sigma(E)
        _manage_sige_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 8:  # Symmetric band structure
        _manage_sybd_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 9:  # Force
        _manage_force_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 10:  # Field
        _manage_field_output(
            edge_, basis, fn, ph, spin_pol, rt
        )
    elif job_id % 100 == 11 and job_id < 300:  # Polariz. (mtop)
        _manage_mtop_output(
            edge_, basis, fn, ph, spin_pol, rt
        )

    # Local environment (loen) is jobID 311.  It shares the
    #   property code 11 (job_id % 100) with polarization (mtop),
    #   but mtop only ever lives in the 100/200 bands (111, 211 --
    #   see JOB_DEFS), never the 300 band.  Without the "job_id <
    #   300" bound above, a loen run would fall into the mtop
    #   branch and _manage_mtop_output would die hunting for a
    #   fort.180 that a loen run never writes -- aborting before
    #   this block could copy out the fort.21 it does write.
    if job_id == 311:
        _manage_loen_output(
            edge_, basis, fn, ph, rt
        )

    # If a post SCF job was done, then do this.
    if 200 <= job_id < 300:
        safe_move("fort.16", f"{fn.kp_pscf}.16", rt)

    # If a local environment job was done, then do this.
    if job_id == 311:
        safe_move("fort.16", f"{fn.kp_pscf}.16", rt)

    # Perform these moves for all tasks.
    safe_move(
        "fort.5",
        f"{edge_}{jn}{basis}{fn.dat}.5",
        rt,
    )
    safe_move(
        "fort.4",
        f"{fn.structure}{fn.dat}.4",
        rt,
    )
    safe_copy(
        "fort.20",
        f"{edge_}{jn}{basis}{fn.out}.20",
        rt,
    )
    safe_move(
        "fort.20",
        f"{ph}/{edge_}{jn}{basis}{fn.out}",
        rt,
    )


# ---- Per-property output management helpers ---- #

def _manage_dos_output(e_, b, fn, ph, sp, rt):
    """Density of states output files."""
    if sp == 2:
        safe_copy("fort.60",
                  f"{e_}{fn.dos}{b}{fn.tot}{fn.plot}.60", rt)
        safe_move("fort.60",
                  f"{ph}/{e_}{fn.dos}{b}{fn.tot}{fn.up}"
                  f"{fn.plot}", rt)
        safe_copy("fort.70",
                  f"{e_}{fn.dos}{b}{fn.par}{fn.raw}.70", rt)
        safe_move("fort.70",
                  f"{ph}/{e_}{fn.dos}{b}{fn.par}{fn.up}"
                  f"{fn.raw}", rt)
        safe_copy("fort.80",
                  f"{e_}{fn.dos}{b}{fn.loci}{fn.plot}.80",
                  rt)
        safe_move("fort.80",
                  f"{ph}/{e_}{fn.dos}{b}{fn.loci}{fn.up}"
                  f"{fn.plot}", rt)
        safe_copy("fort.61",
                  f"{e_}{fn.dos}{b}{fn.tot}{fn.plot}.61", rt)
        safe_move("fort.61",
                  f"{ph}/{e_}{fn.dos}{b}{fn.tot}{fn.dn}"
                  f"{fn.plot}", rt)
        safe_copy("fort.71",
                  f"{e_}{fn.dos}{b}{fn.par}{fn.raw}.71", rt)
        safe_move("fort.71",
                  f"{ph}/{e_}{fn.dos}{b}{fn.par}{fn.dn}"
                  f"{fn.raw}", rt)
        safe_copy("fort.81",
                  f"{e_}{fn.dos}{b}{fn.loci}{fn.plot}.81",
                  rt)
        safe_move("fort.81",
                  f"{ph}/{e_}{fn.dos}{b}{fn.loci}{fn.dn}"
                  f"{fn.plot}", rt)
    else:
        safe_copy("fort.60",
                  f"{e_}{fn.dos}{b}{fn.tot}{fn.plot}.60", rt)
        safe_move("fort.60",
                  f"{ph}/{e_}{fn.dos}{b}{fn.tot}"
                  f"{fn.plot}", rt)
        safe_copy("fort.70",
                  f"{e_}{fn.dos}{b}{fn.par}{fn.raw}.70", rt)
        safe_move("fort.70",
                  f"{ph}/{e_}{fn.dos}{b}{fn.par}"
                  f"{fn.raw}", rt)
        safe_copy("fort.80",
                  f"{e_}{fn.dos}{b}{fn.loci}{fn.plot}.80",
                  rt)
        safe_move("fort.80",
                  f"{ph}/{e_}{fn.dos}{b}{fn.loci}"
                  f"{fn.plot}", rt)


def _manage_bond_output(e_, b, fn, ph, sp, rt):
    """Bond order + Q* output files."""
    if sp == 2:
        safe_copy("fort.10",
                  f"{e_}{fn.bond}{b}{fn.raw}.10", rt)
        safe_move("fort.10",
                  f"{ph}/{e_}{fn.bond}{b}{fn.up}"
                  f"{fn.raw}", rt)
        safe_copy("fort.11",
                  f"{e_}{fn.bond}{b}{fn.raw}.11", rt)
        safe_move("fort.11",
                  f"{ph}/{e_}{fn.bond}{b}{fn.dn}"
                  f"{fn.raw}", rt)
        if os.path.exists("fort.12"):
            safe_copy("fort.12",
                      f"{e_}{fn.bond}{b}{fn.bo3c}"
                      f"{fn.raw}.12", rt)
            safe_move("fort.12",
                      f"{ph}/{e_}{fn.bond}{b}{fn.bo3c}"
                      f"{fn.up}{fn.raw}", rt)
            safe_copy("fort.13",
                      f"{e_}{fn.bond}{b}{fn.bo3c}"
                      f"{fn.raw}.13", rt)
            safe_move("fort.13",
                      f"{ph}/{e_}{fn.bond}{b}{fn.bo3c}"
                      f"{fn.dn}{fn.raw}", rt)
    else:
        safe_copy("fort.10",
                  f"{e_}{fn.bond}{b}{fn.raw}.10", rt)
        safe_move("fort.10",
                  f"{ph}/{e_}{fn.bond}{b}{fn.raw}", rt)
        if os.path.exists("fort.12"):
            safe_copy("fort.12",
                      f"{e_}{fn.bond}{b}{fn.bo3c}"
                      f"{fn.raw}.12", rt)
            safe_move("fort.12",
                      f"{ph}/{e_}{fn.bond}{b}{fn.bo3c}"
                      f"{fn.raw}", rt)


def _manage_dimo_output(e_, b, fn, ph, sp, rt):
    """Dipole moment output files."""
    if sp == 2:
        safe_copy("fort.74",
                  f"{e_}{fn.dimo}{b}{fn.tot}"
                  f"{fn.plot}.74", rt)
        safe_move("fort.74",
                  f"{ph}/{e_}{fn.dimo}{b}{fn.tot}{fn.up}"
                  f"{fn.plot}", rt)
        safe_copy("fort.75",
                  f"{e_}{fn.dimo}{b}{fn.tot}"
                  f"{fn.plot}.61", rt)
        safe_move("fort.75",
                  f"{ph}/{e_}{fn.dimo}{b}{fn.tot}{fn.dn}"
                  f"{fn.plot}", rt)
    else:
        safe_copy("fort.74",
                  f"{e_}{fn.dimo}{b}{fn.tot}"
                  f"{fn.plot}.74", rt)
        safe_move("fort.74",
                  f"{ph}/{e_}{fn.dimo}{b}{fn.tot}"
                  f"{fn.plot}", rt)


def _manage_optc_output(e_, b, fn, ph, sp, rt):
    """Valence band optical properties output files."""
    if sp == 2:  # Spin polarized case.
        # In all cases, the total optc output file set from
        #   IMAGO_OPTC and imagoKKc needs to be copied.
        safe_copy("fort.40",
                  f"{e_}{fn.optc}{b}{fn.tot}{fn.cond}"
                  f"{fn.up}.40", rt)
        safe_copy("fort.50",
                  f"{e_}{fn.optc}{b}{fn.tot}{fn.eps2}"
                  f"{fn.up}.50", rt)
        safe_move("fort.40",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.cond}"
                  f"{fn.up}{fn.plot}", rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.eps2}"
                  f"{fn.up}{fn.plot}", rt)
        safe_move("fort.100",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.up}"
                  f"{fn.plot}", rt)
        safe_move("fort.110",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.eps1}"
                  f"{fn.up}{fn.plot}", rt)
        safe_move("fort.120",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.elf}"
                  f"{fn.up}{fn.plot}", rt)
        safe_move("fort.130",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.refrac}{fn.up}{fn.plot}", rt)
        safe_move("fort.140",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.extnct}{fn.up}{fn.plot}", rt)
        safe_move("fort.150",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.eps1i}{fn.up}{fn.plot}", rt)
        safe_move("fort.160",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.reflec}{fn.up}{fn.plot}", rt)
        safe_move("fort.170",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.absorp}{fn.up}{fn.plot}", rt)

        safe_copy("fort.41",
                  f"{e_}{fn.optc}{b}{fn.tot}{fn.cond}"
                  f"{fn.dn}.41", rt)
        safe_copy("fort.51",
                  f"{e_}{fn.optc}{b}{fn.tot}{fn.eps2}"
                  f"{fn.dn}.51", rt)
        safe_move("fort.41",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.cond}"
                  f"{fn.dn}{fn.plot}", rt)
        safe_move("fort.51",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.eps2}"
                  f"{fn.dn}{fn.plot}", rt)
        safe_move("fort.101",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.dn}"
                  f"{fn.plot}", rt)
        safe_move("fort.111",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.eps1}"
                  f"{fn.dn}{fn.plot}", rt)
        safe_move("fort.121",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.elf}"
                  f"{fn.dn}{fn.plot}", rt)
        safe_move("fort.131",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.refrac}{fn.dn}{fn.plot}", rt)
        safe_move("fort.141",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.extnct}{fn.dn}{fn.plot}", rt)
        safe_move("fort.151",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.eps1i}{fn.dn}{fn.plot}", rt)
        safe_move("fort.161",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.reflec}{fn.dn}{fn.plot}", rt)
        safe_move("fort.171",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.absorp}{fn.dn}{fn.plot}", rt)

        # Check for the existence of a certain file (fort.240)
        #   to decide if this optical properties calculation
        #   contains POPTC results.
        if os.path.exists("fort.240"):  # POPTC Scenario
            _manage_poptc_spin(e_, b, fn, ph, rt)
    else:  # Spin non-polarized case.
        # Always do the total optc results.
        safe_copy("fort.40",
                  f"{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.cond}.40", rt)
        safe_copy("fort.50",
                  f"{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.eps2}.50", rt)
        safe_move("fort.40",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.cond}"
                  f"{fn.plot}", rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.eps2}"
                  f"{fn.plot}", rt)
        safe_move("fort.100",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.plot}", rt)
        safe_move("fort.110",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.eps1}"
                  f"{fn.plot}", rt)
        safe_move("fort.120",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}{fn.elf}"
                  f"{fn.plot}", rt)
        safe_move("fort.130",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.refrac}{fn.plot}", rt)
        safe_move("fort.140",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.extnct}{fn.plot}", rt)
        safe_move("fort.150",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.eps1i}{fn.plot}", rt)
        safe_move("fort.160",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.reflec}{fn.plot}", rt)
        safe_move("fort.170",
                  f"{ph}/{e_}{fn.optc}{b}{fn.tot}"
                  f"{fn.absorp}{fn.plot}", rt)

        if os.path.exists("fort.240"):  # Partial optc
            _manage_poptc_nonspin(e_, b, fn, ph, rt)


def _manage_poptc_spin(e_, b, fn, ph, rt):
    """Partial optical properties output - spin polarized."""
    safe_copy("fort.209",
              f"{e_}{fn.optc}{b}{fn.par}{fn.kkc}"
              f"{fn.dat}.209", rt)
    safe_move("fort.209",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.kkc}"
              f"{fn.dat}", rt)

    # Spin up partial results.
    safe_copy("fort.240",
              f"{e_}{fn.optc}{b}{fn.par}{fn.cond}{fn.up}"
              f"{fn.raw}.240", rt)
    safe_move("fort.240",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.cond}"
              f"{fn.up}{fn.raw}", rt)
    safe_copy("fort.250",
              f"{e_}{fn.optc}{b}{fn.par}{fn.eps2}{fn.up}"
              f"{fn.raw}.250", rt)
    safe_move("fort.250",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps2}"
              f"{fn.up}{fn.raw}", rt)
    safe_move("fort.300",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.up}"
              f"{fn.raw}", rt)
    safe_move("fort.310",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps1}"
              f"{fn.up}{fn.raw}", rt)
    safe_move("fort.320",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.elf}"
              f"{fn.up}{fn.raw}", rt)
    safe_move("fort.330",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.refrac}"
              f"{fn.up}{fn.raw}", rt)
    safe_move("fort.340",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.extnct}"
              f"{fn.up}{fn.raw}", rt)
    safe_move("fort.350",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps1i}"
              f"{fn.up}{fn.raw}", rt)
    safe_move("fort.360",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.reflec}"
              f"{fn.up}{fn.raw}", rt)
    safe_move("fort.370",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.absorp}"
              f"{fn.up}{fn.raw}", rt)

    # Spin down partial results.
    safe_copy("fort.241",
              f"{e_}{fn.optc}{b}{fn.par}{fn.cond}{fn.dn}"
              f"{fn.raw}.241", rt)
    safe_move("fort.241",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.cond}"
              f"{fn.dn}{fn.raw}", rt)
    safe_copy("fort.251",
              f"{e_}{fn.optc}{b}{fn.par}{fn.eps2}{fn.dn}"
              f"{fn.raw}.251", rt)
    safe_move("fort.251",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps2}"
              f"{fn.dn}{fn.raw}", rt)
    safe_move("fort.301",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.dn}"
              f"{fn.raw}", rt)
    safe_move("fort.311",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps1}"
              f"{fn.dn}{fn.raw}", rt)
    safe_move("fort.321",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.elf}"
              f"{fn.dn}{fn.raw}", rt)
    safe_move("fort.331",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.refrac}"
              f"{fn.dn}{fn.raw}", rt)
    safe_move("fort.341",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.extnct}"
              f"{fn.dn}{fn.raw}", rt)
    safe_move("fort.351",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps1i}"
              f"{fn.dn}{fn.raw}", rt)
    safe_move("fort.361",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.reflec}"
              f"{fn.dn}{fn.raw}", rt)
    safe_move("fort.371",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.absorp}"
              f"{fn.dn}{fn.raw}", rt)


def _manage_poptc_nonspin(e_, b, fn, ph, rt):
    """Partial optical properties output - non-spin-pol."""
    safe_copy("fort.209",
              f"{e_}{fn.optc}{b}{fn.par}{fn.kkc}"
              f"{fn.dat}.209", rt)
    safe_move("fort.209",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.kkc}"
              f"{fn.dat}", rt)
    safe_copy("fort.240",
              f"{e_}{fn.optc}{b}{fn.par}{fn.cond}"
              f"{fn.raw}.240", rt)
    safe_move("fort.240",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.cond}"
              f"{fn.raw}", rt)
    safe_copy("fort.250",
              f"{e_}{fn.optc}{b}{fn.par}{fn.eps2}"
              f"{fn.raw}.250", rt)
    safe_move("fort.250",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps2}"
              f"{fn.raw}", rt)
    safe_move("fort.300",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}"
              f"{fn.raw}", rt)
    safe_move("fort.310",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps1}"
              f"{fn.raw}", rt)
    safe_move("fort.320",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.elf}"
              f"{fn.raw}", rt)
    safe_move("fort.330",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.refrac}"
              f"{fn.raw}", rt)
    safe_move("fort.340",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.extnct}"
              f"{fn.raw}", rt)
    safe_move("fort.350",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.eps1i}"
              f"{fn.raw}", rt)
    safe_move("fort.360",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.reflec}"
              f"{fn.raw}", rt)
    safe_move("fort.370",
              f"{ph}/{e_}{fn.optc}{b}{fn.par}{fn.absorp}"
              f"{fn.raw}", rt)


def _manage_pacs_output(e_, b, fn, ph, sp, rt):
    """Photo-absorption cross section output files."""
    if sp == 2:
        safe_copy("fort.50",
                  f"{e_}{fn.pacs}{b}{fn.plot}{fn.up}.50",
                  rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.pacs}{b}{fn.up}"
                  f"{fn.plot}", rt)
        safe_copy("fort.51",
                  f"{e_}{fn.pacs}{b}{fn.plot}{fn.dn}.51",
                  rt)
        safe_move("fort.51",
                  f"{ph}/{e_}{fn.pacs}{b}{fn.dn}"
                  f"{fn.plot}", rt)
    else:
        safe_copy("fort.50",
                  f"{e_}{fn.pacs}{b}{fn.plot}.50", rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.pacs}{b}{fn.plot}", rt)


def _manage_nlop_output(e_, b, fn, ph, sp, rt):
    """Non-linear optical properties output files."""
    if sp == 2:
        safe_copy("fort.50",
                  f"{e_}{fn.optc}{b}{fn.chi2}{fn.up}.50",
                  rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.optc}{b}{fn.chi2}{fn.up}"
                  f"{fn.plot}", rt)
        safe_move("fort.100",
                  f"{ph}/{e_}{fn.optc}{b}{fn.up}"
                  f"{fn.plot}", rt)
        safe_move("fort.110",
                  f"{ph}/{e_}{fn.optc}{b}{fn.chi1}{fn.up}"
                  f"{fn.plot}", rt)

        safe_copy("fort.51",
                  f"{e_}{fn.optc}{b}{fn.chi2}{fn.dn}.51",
                  rt)
        safe_move("fort.51",
                  f"{ph}/{e_}{fn.optc}{b}{fn.chi2}{fn.dn}"
                  f"{fn.plot}", rt)
        safe_move("fort.101",
                  f"{ph}/{e_}{fn.optc}{b}{fn.dn}"
                  f"{fn.plot}", rt)
        safe_move("fort.111",
                  f"{ph}/{e_}{fn.optc}{b}{fn.chi1}{fn.dn}"
                  f"{fn.plot}", rt)
    else:
        safe_copy("fort.50",
                  f"{e_}{fn.optc}{b}{fn.chi2}.50", rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.optc}{b}{fn.chi2}"
                  f"{fn.plot}", rt)
        safe_move("fort.100",
                  f"{ph}/{e_}{fn.optc}{b}{fn.plot}", rt)
        safe_move("fort.110",
                  f"{ph}/{e_}{fn.optc}{b}{fn.chi1}"
                  f"{fn.plot}", rt)


def _manage_sige_output(e_, b, fn, ph, sp, rt):
    """Sigma(E) output files."""
    if sp == 2:
        safe_copy("fort.50",
                  f"{e_}{fn.sige}{b}{fn.cond}{fn.up}.50",
                  rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.sige}{b}{fn.cond}{fn.up}"
                  f"{fn.plot}", rt)
        safe_copy("fort.51",
                  f"{e_}{fn.sige}{b}{fn.cond}{fn.dn}.51",
                  rt)
        safe_move("fort.51",
                  f"{ph}/{e_}{fn.sige}{b}{fn.cond}{fn.dn}"
                  f"{fn.plot}", rt)
    else:
        safe_copy("fort.50",
                  f"{e_}{fn.sige}{b}{fn.cond}.50", rt)
        safe_move("fort.50",
                  f"{ph}/{e_}{fn.sige}{b}{fn.cond}"
                  f"{fn.plot}", rt)


def _manage_sybd_output(e_, b, fn, ph, sp, rt):
    """Symmetric band structure output files."""
    if sp == 2:
        safe_move("fort.31",
                  f"{e_}{fn.sybd}{b}{fn.raw}.31", rt)
        safe_copy("fort.33",
                  f"{ph}/{fn.vdim}{b}{fn.raw}", rt)
        safe_move("fort.33",
                  f"{e_}{fn.sybd}{b}{fn.raw}.33", rt)
        safe_move("fort.41",
                  f"{ph}/{e_}{fn.sybd}{b}{fn.up}"
                  f"{fn.plot}", rt)
        safe_move("fort.32",
                  f"{e_}{fn.sybd}{b}{fn.raw}.32", rt)
        safe_copy("fort.34",
                  f"{ph}/{fn.vdim}{b}{fn.raw}", rt)
        safe_move("fort.34",
                  f"{e_}{fn.sybd}{b}{fn.raw}.34", rt)
        safe_move("fort.42",
                  f"{ph}/{e_}{fn.sybd}{b}{fn.dn}"
                  f"{fn.plot}", rt)
    else:
        safe_move("fort.31",
                  f"{e_}{fn.sybd}{b}{fn.raw}.31", rt)
        safe_copy("fort.33",
                  f"{ph}/{fn.vdim}{b}{fn.raw}", rt)
        safe_move("fort.33",
                  f"{e_}{fn.sybd}{b}{fn.raw}.33", rt)
        safe_move("fort.41",
                  f"{ph}/{e_}{fn.sybd}{b}{fn.plot}", rt)


def _manage_force_output(e_, b, fn, ph, sp, rt):
    """Force output files."""
    if sp == 2:
        safe_copy("fort.98",
                  f"{e_}{fn.force}{b}{fn.dat}.98", rt)
        safe_move("fort.98",
                  f"{ph}/{e_}{fn.force}{b}{fn.up}"
                  f"{fn.dat}", rt)
        safe_copy("fort.99",
                  f"{e_}{fn.force}{b}{fn.dat}.99", rt)
        safe_move("fort.99",
                  f"{ph}/{e_}{fn.force}{b}{fn.dn}"
                  f"{fn.dat}", rt)
    else:
        safe_copy("fort.98",
                  f"{e_}{fn.force}{b}{fn.dat}.98", rt)
        safe_move("fort.98",
                  f"{ph}/{e_}{fn.force}{b}{fn.dat}", rt)


def _manage_field_output(e_, b, fn, ph, sp, rt):
    """Field output files (wave function, charge density,
    potential, profiles, charge centers)."""
    # If the profile files were created, then move them.
    if os.path.exists("fort.30"):
        safe_move("fort.30",
                  f"{ph}/{e_}{fn.field}{b}{fn.profile}"
                  f"-a{fn.dat}", rt)
        safe_move("fort.31",
                  f"{ph}/{e_}{fn.field}{b}{fn.profile}"
                  f"-b{fn.dat}", rt)
        safe_move("fort.32",
                  f"{ph}/{e_}{fn.field}{b}{fn.profile}"
                  f"-c{fn.dat}", rt)

    # If the charge center file was created, then move it.
    if os.path.exists("fort.56"):
        safe_move("fort.56",
                  f"{ph}/{e_}{fn.field}{b}{fn.rho}"
                  f"{fn.dat}", rt)

    # Only move XDMF-HDF5 files if they were created.
    if os.path.exists("fort.78"):
        safe_move("fort.78",
                  f"{ph}/{e_}{fn.field}{b}{fn.xdmf3}", rt)


def _manage_mtop_output(e_, b, fn, ph, sp, rt):
    """Polarization (mtop) output files."""
    if sp == 2:
        safe_copy("fort.180",
                  f"{e_}{fn.mtop}{b}{fn.tot}"
                  f"{fn.plot}.180", rt)
        safe_move("fort.180",
                  f"{ph}/{e_}{fn.mtop}{b}{fn.tot}{fn.up}"
                  f"{fn.plot}", rt)
        safe_copy("fort.181",
                  f"{e_}{fn.mtop}{b}{fn.tot}"
                  f"{fn.plot}.181", rt)
        safe_move("fort.181",
                  f"{ph}/{e_}{fn.mtop}{b}{fn.tot}{fn.dn}"
                  f"{fn.plot}", rt)
    else:
        safe_copy("fort.180",
                  f"{e_}{fn.mtop}{b}{fn.tot}"
                  f"{fn.plot}.180", rt)
        safe_move("fort.180",
                  f"{ph}/{e_}{fn.mtop}{b}{fn.tot}"
                  f"{fn.plot}", rt)


def _manage_loen_output(e_, b, fn, ph, rt):
    """Local environment output files."""
    # Move the local environment structural analysis files
    #   if created.
    if os.path.exists("fort.21"):
        safe_copy("fort.21",
                  f"{e_}{fn.loen}{b}{fn.plot}.21", rt)
        safe_move("fort.21",
                  f"{ph}/{e_}{fn.loen}{b}{fn.plot}", rt)


# ------------------------------------------------------------------ #
#                       PACS Update                                   #
# ------------------------------------------------------------------ #

# Hartree energy in eV (from structure_control.py constants).
HARTREE_EV = 27.21138386


def update_pacs(fin_scf_edge, update_scf_basis, fn,
                proj_home, runtime_fh):
    """Update the PACS input data in imago.dat after both SCF
    calculations (initial and final state) are complete.

    This subroutine determines the approximate location of the
    edge onset based on the total energy difference between
    the two states (initial/final). It then replaces any
    "UNKNOWN" (-1) values in the PACS_INPUT_DATA section of
    imago.dat with the computed total energy difference.

    The physics. The absorption edge begins at the energy it
    costs to take the crystal from its ground state to the state
    with a hole in the core orbital, which is the difference of
    the two total energies. Both must come from the same
    directory: the target atom's core orbitals are kept in the
    valence basis there, so the two totals stand on one footing
    and their difference means something.

    Where the totals come from. Each is the total-energy column
    of the last line of the state's iteration file
    (gs_iter-<basis>.dat and <edge>_iter-<basis>.dat), and that
    line must carry the engine's verdict that the cycle
    converged. An unconverged total would place the edge at an
    energy that means nothing, so it is refused.

    A value in imago.dat other than -1 is left alone: it is how a
    user places the edge at an energy of their own choosing. The
    runtime log says which of the two happened.

    The orbital line is written from values this function has
    converted and checked (integers for the quantum numbers and
    the state numbers, a formatted number for the energy); no
    field of the old line is passed through as text.

    Every path is formed from proj_home, and the working
    directory is not changed. A fault raises ImagoError, so that
    a program calling this module as a library receives it.

    Args:
        fin_scf_edge: The final state edge string (e.g. "1s").
        update_scf_basis: The SCF basis string (e.g. "fb").
        fn: FileNames instance.
        proj_home: Project home directory.
        runtime_fh: Open RUNTIME file handle.
    """
    basis = f"-{update_scf_basis}"

    # The two total energies (hartree), each from a converged cycle.
    ground_energy = converged_total(os.path.join(
        proj_home, f"gs_{fn.iteration}{basis}{fn.dat}"))
    core_hole_energy = converged_total(os.path.join(
        proj_home,
        f"{fin_scf_edge}_{fn.iteration}{basis}{fn.dat}"))

    # Compute the total energy difference (TEDiff), in eV.
    te_diff = abs(core_hole_energy - ground_energy) * HARTREE_EV

    if fin_scf_edge not in EDGE_MAP:
        raise ImagoError(f"unknown edge: {fin_scf_edge}")
    qn_n, qn_l = EDGE_MAP[fin_scf_edge]

    # Read the imago.dat file.
    imago_name = f"{fn.imago}{fn.dat}"
    imago_dat = os.path.join(proj_home, imago_name)
    if not os.path.exists(imago_dat):
        raise ImagoError(f"Cannot open {imago_dat} for reading.")
    with open(imago_dat, 'r') as f_in:
        lines = f_in.readlines()

    # Find the PACS block and the line of this edge in it.
    ## PACS_INPUT_DATA
    ## <excited atom number>
    ## <energy step> <broadening factor>
    ## <slack before the onset> <energy window>
    ## <number of core orbitals>
    ## <QN_n> <QN_l> <Init1> <Init2> <TEDiff>   one per orbital
    label_row = None
    for row, line in enumerate(lines):
        if "PACS_INPUT_DATA" in line:
            label_row = row
            break

    found = False
    try:
        if label_row is not None:
            num_core_orbitals = int(lines[label_row + 4].split()[0])
            first_row = label_row + 5
            for row in range(first_row,
                             first_row + num_core_orbitals):
                values = lines[row].split()
                if (int(values[0]) != qn_n
                        or int(values[1]) != qn_l):
                    continue
                found = True

                # A value given by hand is kept.
                if float(values[4]) != -1:
                    runtime_fh.write(
                        f"Edge energy of {fin_scf_edge} kept as "
                        f"given in {imago_name}: "
                        f"{float(values[4])!r} eV\n"
                    )
                    return

                lines[row] = (
                    f"{qn_n} {qn_l} "
                    f"{int(values[2])} {int(values[3])} "
                    f"{te_diff:.6f} "
                    "! QN_n QN_l Init1 Init2 TEDiff\n"
                )
    except (IndexError, ValueError) as error:
        raise ImagoError(
            f"{imago_dat}: the PACS_INPUT_DATA block could not "
            f"be read ({error})."
        )
    if not found:
        raise ImagoError(
            f"{imago_dat} has no PACS_INPUT_DATA line for the "
            f"edge {fin_scf_edge}."
        )

    # Write the new version beside the old and move it into place.
    pacs_temp = os.path.join(proj_home, "pacs_temp")
    with open(pacs_temp, 'w') as f_out:
        f_out.writelines(lines)
    safe_move(pacs_temp, imago_dat, runtime_fh)
    runtime_fh.write(
        f"{imago_name} Updated. Edge energy of {fin_scf_edge}: "
        f"{te_diff:.6f} eV\n"
    )


def converged_total(iteration_path):
    """Return the total energy (hartree) of a converged
    self-consistent cycle, read from its iteration file.

    The engine writes one line to the iteration file for each
    iteration of a cycle. Column 5 is the total energy and column
    14 is the engine's own verdict on convergence (1 when the
    cycle met its threshold). Only the last line is read: it is
    the state the cycle ended in.

    Raises ImagoError when the file is missing, or when its last
    line is not a converged iteration. The second case includes a
    file that holds only its heading, and a cycle that stopped at
    its iteration limit."""
    if not os.path.exists(iteration_path):
        raise ImagoError(
            f"Cannot open {iteration_path} for reading."
        )
    row = _last_data_row(iteration_path)
    try:
        converged = (row is not None and len(row) >= 14
                     and int(float(row[13])) == 1)
        total_energy = float(row[4]) if converged else None
    except ValueError:
        converged = False
    if not converged:
        raise ImagoError(
            f"{iteration_path}: the self-consistent cycle is not "
            "converged; the edge energy cannot be computed."
        )
    return total_energy


# ------------------------------------------------------------------ #
#                          Cleanup                                    #
# ------------------------------------------------------------------ #

def clean_up(temp, fn, runtime_fh):
    """Clean up the lock file and close the runtime log."""
    lock_path = os.path.join(temp, fn.imago_lock)
    if os.path.exists(lock_path):
        os.remove(lock_path)
    runtime_fh.write(COMPLETION_MARKER + "\n")
    runtime_fh.close()


# ------------------------------------------------------------------ #
#                  Callable API: Output Naming                        #
# ------------------------------------------------------------------ #

def project_home_outputs(settings):
    """Return {logical_key: filename} for the project-home
    output files this job produces (PSEUDOCODE 12.2). The
    filenames are relative to the run directory. This is the
    single source of truth for the result object's `outputs`
    map; it mirrors the names manage_output writes, and the two
    must stay in step.

    The SCF-always keys ("scfV", "energy", "iteration") are the
    ones the database producer harvests; the property key lets
    later clients reach their primary output through the same
    contract. Filenames here echo manage_output's tag logic
    (edge_, basis) and the FileNames tokens."""
    fn = FileNames()
    edge = settings.edge
    job_name = settings.job_name
    job_id = settings.job_id

    # The basis tag mirrors manage_output exactly.
    if job_id < 200:
        basis = f"-{settings.basis_scf}"
    elif job_id < 300:
        basis = f"-{settings.basis_pscf}"
    else:
        basis = "-fb"

    outputs = {}

    # SCF-always block: written whenever an SCF ran (an SCF
    #   job, or a post-SCF job whose SCF basis is not "no").
    if job_id < 200 or settings.basis_scf != "no":
        outputs["scfV"] = f"{edge}_{fn.init_pot}{basis}{fn.dat}"
        outputs["energy"] = f"{edge}_{fn.energy}{basis}{fn.dat}"
        outputs["iteration"] = (
            f"{edge}_{fn.iteration}{basis}{fn.dat}"
        )

    # All-tasks block: the main combined output ("imago.out").
    outputs["out"] = f"{edge}_{job_name}{basis}{fn.out}"

    # The sorted-dat <-> skeleton atom map makeinput writes into the
    #   run's inputs/ directory (carrying each site's element/species/
    #   type).  The initial-potential producer reads it at harvest to
    #   assemble the DESIGN 5.2.1 entry label, so it is exposed
    #   through the same logical-key outputs contract.  It lives under
    #   inputs/, not the project home; _harvest_result only records it
    #   when the file exists, so a prepared-directory run that bypassed
    #   makeinput simply omits the key (C87).
    outputs["datSkl_map"] = os.path.join("inputs", fn.dat_skl_map)

    # The expanded full-cell skeleton makeinput writes alongside it
    #   (imago.fract-mi: every atom explicit, space group 1, at the
    #   run's sorted numbering).  The reduce-fingerprint harvest reads
    #   it as the run's actual geometry -- the materialized source may
    #   be only an asymmetric unit -- and maps a manifest atom_site to
    #   a structure row through datSkl_map (DESIGN 5.7 / C60).  Like
    #   datSkl_map it lives under inputs/ and is recorded only when the
    #   file exists, so a prepared-directory or XANES run that does not
    #   write it simply omits the key.
    outputs["structure"] = os.path.join("inputs", fn.fract_mi)

    # Property-specific block: the primary "total" file each
    #   property helper writes to the project home, keyed by
    #   the property tag. Spin-polarized runs also emit
    #   ".up"/".dn" variants; the collector keeps whichever
    #   files exist on disk. Full per-property enumeration is
    #   deferred (PSEUDOCODE 12.2 property_outputs note).
    # Restrict the property lookup to the 100/200 bands: the
    #   300-series loen job (311) reduces to property code 11
    #   under "% 100" and would otherwise be mislabeled as an
    #   mtop "total" output it never writes (the same 311-vs-11
    #   collision guarded in manage_output).  loen records its
    #   own key below instead.
    prop_tag = None
    if job_id < 300:
        prop_tag = {
            1: fn.dos, 2: fn.bond, 3: fn.dimo, 4: fn.optc,
            5: fn.pacs, 6: fn.optc, 7: fn.sige, 8: fn.sybd,
            9: fn.force, 10: fn.field, 11: fn.mtop,
        }.get(job_id % 100)
    if prop_tag is not None:
        outputs["property"] = (
            f"{edge}_{prop_tag}{basis}{fn.tot}"
        )
    if job_id == 311:
        outputs["loen"] = f"{edge}_{fn.loen}{basis}{fn.plot}"

    return outputs


# ------------------------------------------------------------------ #
#                 Callable API: Result Harvesting                     #
# ------------------------------------------------------------------ #

# Integer gap_kind codes written in the iteration file's last
# column, mapped to the guidance schema's gap_kind strings
# (DESIGN 7.2): 0 = no gap (metal), 1 = direct, 2 = indirect.
GAP_KIND_BY_CODE = {0: "none", 1: "direct", 2: "indirect"}


def _read_scf_threshold(imago_dat_path):
    """Return the SCF convergence criterion: the value on the
    line immediately following the CONVERGENCE_TEST label in
    imago.dat (PSEUDOCODE 12.5), so the verdict uses the same
    criterion the run was held to. Reads imago.dat the same way
    xc_code_spin reads XC_CODE."""
    with open(imago_dat_path, 'r') as f:
        for line in f:
            if "CONVERGENCE_TEST" in line:
                return float(next(f).split()[0])
    raise ImagoError(
        f"CONVERGENCE_TEST not found in {imago_dat_path}"
    )


def _last_data_row(path):
    """Return the whitespace-split fields of the last non-empty
    line of a file, or None if the file has no data lines."""
    last_line = None
    with open(path, 'r') as f:
        for line in f:
            if line.strip():
                last_line = line
    return last_line.split() if last_line is not None else None


def _job_identity(settings):
    """Build the JobIdentity echo for a result."""
    return JobIdentity(
        settings.edge, settings.job_name,
        settings.basis_scf, settings.basis_pscf,
    )


def _build_result(status, run_dir, temp, settings, seconds,
                  reused=False, message=""):
    """Construct a minimal ImagoResult for the early-exit paths
    (SKIPPED, FAILED) that do not harvest output files."""
    return ImagoResult(
        status=status, run_dir=run_dir, temp_dir=temp,
        job=_job_identity(settings), runtime_seconds=seconds,
        reused_checkpoint=reused,
        message=message or status.value,
    )


def _harvest_result(run_dir, temp, settings, seconds, reused):
    """Build the ImagoResult of a completed run by reading the
    settled output files (PSEUDOCODE 12.5). The convergence
    verdict, total energy, and per-run iteration count all come
    from one read of the iteration file's last data row."""
    fn = FileNames()
    names = project_home_outputs(settings)
    outputs = {}
    for key, fname in names.items():
        full_path = os.path.join(run_dir, fname)
        if os.path.exists(full_path):
            outputs[key] = full_path

    iterations = None
    total_energy = None
    total_magnetization = None
    gap_ev = None
    gap_kind = None
    scf_threshold = None
    converged = False
    if "iteration" in outputs:
        # One read of the last data row yields everything (all
        #   1-based columns; the layout is the fixed 8-column
        #   form the iteration writer emits, DESIGN 6.1):
        #     1 iter      4 convergence   7 gap (Hartree)
        #     5 total_E   6 mag. moment   8 gap_kind code
        #     9-13 changes since the previous iteration (energy,
        #          density, site charge, cell and type moments)
        #     14 the engine's verdict: 1 converged, 0 not
        #   Columns 6-8 and 14 are length-gated so an older/shorter
        #   iteration file (before the gap columns landed, or a
        #   property pass) still parses cleanly.
        row = _last_data_row(outputs["iteration"])
        threshold = _read_scf_threshold(
            os.path.join(run_dir, f"{fn.imago}{fn.dat}")
        )
        # Surface the criterion on the result so the guidance
        #   harvest (C72) can record it as the entry's
        #   metric_threshold without re-reading imago.dat -- the
        #   per-run record is self-contained (DESIGN 7.8, Model 1).
        scf_threshold = threshold
        # Whether the run converged. The engine alone runs and ends
        #   the SCF cycle; this only labels the finished run. Column
        #   14 is the engine's own verdict on its last iteration and
        #   is taken when the row has it: the engine may have been
        #   asked to meet a limit on the energy, the density or the
        #   magnetic moments as well as on the potential, and then
        #   column 4 alone does not say whether the run met what was
        #   asked of it. A file written before that column existed
        #   is judged as it always was: column 4, the change of the
        #   potential, is below the imago.dat criterion.
        # Column 5 is the last iteration's total energy. Column 1
        #   is a per-run cycle counter that resets each SCF
        #   invocation, so it is THIS run's iteration count even
        #   though reruns append further rows.
        if len(row) >= 14:
            converged = int(float(row[13])) == 1
        else:
            converged = float(row[3]) < threshold
        total_energy = float(row[4])
        iterations = int(float(row[0]))
        if len(row) >= 6:
            total_magnetization = float(row[5])
        if len(row) >= 8:
            # gap is emitted in Hartree; the schema wants eV.
            gap_ev = float(row[6]) * HARTREE_EV
            gap_kind = GAP_KIND_BY_CODE[int(float(row[7]))]

    # Resolved mesh: two labeled records in the SCF output
    #   (PSEUDOCODE 4d.5).  Absent for an explicit-list run
    #   (style 0) or an older binary, in which case both stay
    #   None (DESIGN 6.1.2), leaving the k-density guard inert
    #   (the harvest's collapse_by_mesh, PSEUDOCODE 15.7).
    kpoint_mesh = None
    kpoint_count = None
    if "out" in outputs:
        kpoint_mesh = _read_labeled_ints(
            outputs["out"], "RESOLVED_KP_MESH", 3)
        kpoint_count = _read_labeled_int(
            outputs["out"], "RESOLVED_KP_COUNT")

    if iterations is None:
        # No SCF in this run (e.g. a -scf no property pass):
        #   nothing to converge, so a clean run is CONVERGED.
        status = RunStatus.CONVERGED
    elif converged:
        status = RunStatus.CONVERGED
    else:
        status = RunStatus.NOT_CONVERGED

    return ImagoResult(
        status=status, run_dir=run_dir, temp_dir=temp,
        job=_job_identity(settings), runtime_seconds=seconds,
        outputs=outputs, scf_iterations=iterations,
        converged=converged, reused_checkpoint=reused,
        total_energy=total_energy,
        total_magnetization=total_magnetization,
        gap_ev=gap_ev, gap_kind=gap_kind,
        scf_threshold=scf_threshold,
        kpoint_mesh=kpoint_mesh, kpoint_count=kpoint_count,
        message=status.value,
    )


def _read_labeled_ints(path, label, count):
    """Return the first ``count`` integers on the line AFTER the
    first line whose stripped text is exactly ``label``, or None
    when the label is absent (PSEUDOCODE 12.5).

    This follows imago's label/value convention: the all-caps
    tag sits alone on one line and its value is on the next
    (as ``KPOINT_STYLE_CODE`` is written and echoed). The exact
    whole-line match is robust to surrounding output and to the
    label appearing as a substring elsewhere in the file."""
    try:
        with open(path) as labeled_file:
            lines = labeled_file.readlines()
    except OSError:
        return None
    for index, line in enumerate(lines):
        if line.strip() == label and index + 1 < len(lines):
            tokens = lines[index + 1].split()
            if len(tokens) >= count:
                return [int(tokens[k]) for k in range(count)]
            return None
    return None


def _read_labeled_int(path, label):
    """The single integer following ``label`` (PSEUDOCODE 12.5),
    or None when the label is absent."""
    result = _read_labeled_ints(path, label, 1)
    return None if result is None else result[0]


# ------------------------------------------------------------------ #
#                  Callable API: The Run Core                         #
# ------------------------------------------------------------------ #

def _run_core(run_dir, settings):
    """Run one Imago calculation in run_dir and return an
    ImagoResult. This is the reentrant heart of the callable
    API: it performs the same sequence as the historical main()
    -- resolve dirs, lock, stage inputs, run the Fortran binary
    (plus immediate secondary jobs), collect outputs -- but it
    RETURNS a result instead of exiting, and it restores the
    working directory on the way out so a long-lived caller can
    drive many runs (DESIGN 6.1.4).

    Contract faults (unconfigured environment, missing inputs,
    a held lock) raise ImagoError. Run-level failures come back
    as a FAILED ImagoResult: helpers that signal trouble with
    sys.exit are intercepted here and converted, so a deep
    failure never kills the caller's process (DESIGN 6.1.2;
    VISION Principle 10)."""
    start_clock = datetime.now()
    original_cwd = os.getcwd()
    fn = FileNames()

    # Contract checks (raise): the environment must be
    #   configured and the run directory must exist.
    if not os.environ.get('IMAGO_TEMP'):
        raise ImagoError("$IMAGO_TEMP is not set.")
    if not os.environ.get('IMAGO_BIN'):
        raise ImagoError("$IMAGO_BIN is not set.")
    if not os.path.isdir(run_dir):
        raise ImagoError(
            f"run directory does not exist: {run_dir}"
        )

    # The force jobs are refused before anything is staged or
    #   locked. The engine cannot compute forces: asked for them
    #   after an SCF calculation it runs to a normal end and
    #   writes none, which would look like a successful run with
    #   an empty result. A plain refusal is the honest answer. The
    #   job definitions and the force output names stay in this
    #   script, so that only this check has to be removed on the
    #   day the engine computes forces.
    if settings.job_id % 100 == FORCE_JOB_KIND:
        raise ImagoError(
            f"the force calculation ({settings.job_name}) is not "
            "available: this version of Imago cannot compute "
            "forces. No calculation was started."
        )

    # The near-edge job inside the SCF call is refused in the same
    #   way. A near-edge spectrum takes its initial states from the
    #   ground state and its final states from the state with a core
    #   hole; one call that runs one self-consistent cycle has only
    #   one of the two, so it has nothing correct to compute.
    if settings.job_id == NEAR_EDGE_SCF_JOB_ID:
        raise ImagoError(
            "-scfpacs is not available: the near-edge spectrum "
            "needs the ground state and the core-hole state, "
            "which -pacs computes. No calculation was started."
        )

    # Work from the run directory so init_directories treats it
    #   as the project home; the original cwd is restored in the
    #   finally below, no matter how the run ends.
    os.chdir(run_dir)
    temp = None
    runtime_fh = None
    lock_path = None
    try:
        proj_home, inputs, temp = init_directories(fn)

        # The run directory (or its inputs/ dir) must hold the
        #   primary imago.dat; otherwise there is nothing to run
        #   -- a contract fault.
        imago_dat = f"{fn.imago}{fn.dat}"
        if not (os.path.exists(
                    os.path.join(proj_home, imago_dat))
                or os.path.exists(
                    os.path.join(inputs, imago_dat))):
            raise ImagoError(
                f"run directory holds no {imago_dat}: {run_dir}"
            )

        # Per-run-dir lock. Because temp mirrors run_dir, two
        #   different run dirs take two different locks, so a
        #   flight of parallel runs never collides. A lock
        #   already held means another process owns this run
        #   directory -- a contract fault (DESIGN 6.1.5).
        lock_path = os.path.join(temp, fn.imago_lock)
        if os.path.exists(lock_path):
            raise ImagoError(
                f"lock already held in {temp}; another run "
                f"may own this directory."
            )
        with open(lock_path, 'w'):
            pass

        runtime_fh = init_io(proj_home, fn)
        executable, exe_mechanism, sub_mechanism = init_exes(
            settings, fn, inputs
        )
        bin_dir = os.environ.get('IMAGO_BIN', '')
        spin_pol = xc_code_spin(proj_home, inputs, fn)

        # Run from the intermediate directory, where the Fortran
        #   binary expects to find its fort.* files.
        os.chdir(temp)

        output_label = (
            f"{settings.edge}_{settings.job_name}"
            f"-{settings.basis_scf}-{settings.basis_pscf}"
        )
        runtime_fh.write(
            f"{output_label}----spin={spin_pol}"
            f"-----------------------------\n"
        )
        runtime_fh.write(f"Start:  {datetime.now()}\n")
        with open(lock_path, 'w') as lock_file:
            lock_file.write(f"{output_label}\n")

        # Stage inputs, build the job command line, run.
        manage_input(
            settings, fn, proj_home, inputs, temp, runtime_fh
        )
        serial_flag = 1 if settings.serialxyz else 0
        job_clp = (
            f"{settings.basis_code_scf} "
            f"{settings.basis_code_pscf} "
            f"{settings.qn_n} {settings.qn_l} "
            f"{settings.job_id} {serial_flag}"
        )
        execute_program(
            job_clp, settings, fn, bin_dir,
            executable, exe_mechanism, sub_mechanism,
            spin_pol, runtime_fh,
        )
        manage_output(
            settings, fn, proj_home, spin_pol, runtime_fh
        )
        runtime_fh.write(f"End:  {datetime.now()}\n")

        seconds = (datetime.now()
                   - start_clock).total_seconds()
        # Within-run-dir checkpointing is unchanged (the Fortran
        #   still skips completed work on restart); surfacing it
        #   as reused_checkpoint / SKIPPED awaits a Python-visible
        #   marker, so it stays False here for now (DESIGN
        #   6.1.5).
        return _harvest_result(
            proj_home, temp, settings, seconds, reused=False
        )

    except ImagoError:
        # Contract faults propagate unchanged.
        raise
    except EngineTimeLimit as limit:
        # The engine was stopped at the run's time limit.  That is
        #   an outcome of its own, not a failure: it says what the
        #   calculation would have cost at least, which is exactly
        #   what a survey of costly cases wants recorded.
        seconds = (datetime.now()
                   - start_clock).total_seconds()
        return _build_result(
            RunStatus.TIMED_OUT, run_dir,
            temp or get_temp_dir(), settings, seconds,
            message=(f"engine stopped at the time limit of "
                     f"{limit.seconds:.0f} s"),
        )
    except SystemExit as exit_signal:
        # A helper used sys.exit() as its error path (e.g. a
        #   missing fort.2 success file via imago_exit, or a
        #   failed file copy). In API mode that must not kill
        #   the caller; convert it to a FAILED result.
        seconds = (datetime.now()
                   - start_clock).total_seconds()
        return _build_result(
            RunStatus.FAILED, run_dir,
            temp or get_temp_dir(), settings, seconds,
            message=str(exit_signal.code),
        )
    except Exception as err:
        seconds = (datetime.now()
                   - start_clock).total_seconds()
        return _build_result(
            RunStatus.FAILED, run_dir,
            temp or get_temp_dir(), settings, seconds,
            message=f"unexpected error: {err}",
        )
    finally:
        # Always release the lock, close the runtime log, and
        #   restore the working directory -- even on failure.
        #   The cwd restore is the key reentrancy guarantee: a
        #   long-lived kaleidoscope worker must not be left
        #   stranded in a stale temp directory (DESIGN 6.1.4).
        if lock_path and os.path.exists(lock_path):
            try:
                os.remove(lock_path)
            except OSError:
                pass
        if runtime_fh is not None and not runtime_fh.closed:
            runtime_fh.write(COMPLETION_MARKER + "\n")
            runtime_fh.close()
        os.chdir(original_cwd)


# ------------------------------------------------------------------ #
#                  Callable API: Entry Points                         #
# ------------------------------------------------------------------ #

def run_prepared(run_dir, settings=None):
    """Run a prepared run directory (DESIGN 6.1.3,
    prepared-directory mode). run_dir already holds the staged
    Imago inputs (imago.dat, structure.dat, scfV.dat, kp
    files). When settings is None the resource-control defaults
    apply, exactly as for a bare CLI `imago` invocation (a
    plain SCF). Returns an ImagoResult."""
    if settings is None:
        settings = ScriptSettings.from_options({})
    run_dir = os.path.abspath(run_dir)
    if not os.path.isdir(run_dir):
        raise ImagoError(
            f"run directory does not exist: {run_dir}"
        )

    # Every job is one call of the engine, but for the near-edge
    #   spectrum, which is four.
    if settings.job_id == NEAR_EDGE_JOB_ID:
        return run_near_edge(run_dir, settings)
    return _run_core(run_dir, settings)


def step_settings(settings, edge, job, scf, pscf):
    """Return the settings of one step of a near-edge request: a
    copy of the user's settings in which the electronic state
    (edge), the job and the two bases are replaced.

    Everything else (the time limit, the verboseness, valgrind,
    the serial flag) is carried over unchanged, so each step runs
    under the conditions the user asked for.

    Args:
        settings: The user's ScriptSettings, left untouched.
        edge: "gs" for the ground state, or the core edge
            ("1s", "2p", ...) for the state with a core hole.
        job: (job number, job name).
        scf: The SCF basis ("mb", "fb", "eb"), or "no" for a
            step that runs no self-consistent cycle.
        pscf: The post-SCF basis, or "no" for a step that makes
            no post-SCF pass.
    """
    step = copy.copy(settings)
    step.edge = edge
    step.qn_n, step.qn_l = EDGE_MAP[edge]
    step.job_id, step.job_name = job
    step.basis_scf = scf
    step.basis_code_scf = BASIS_CODE_MAP.get(scf, 0)
    step.basis_pscf = pscf
    step.basis_code_pscf = BASIS_CODE_MAP.get(pscf, 0)
    return step


def cycle_is_done(run_dir, step):
    """Return True when the self-consistent cycle that `step`
    would run has already converged in run_dir.

    Two files say so together: the converged potential of that
    state and basis (<edge>_scfV-<basis>.dat), and the iteration
    file (<edge>_iter-<basis>.dat) whose last line carries the
    engine's verdict of convergence in column 14. A cycle that
    stopped at its iteration limit leaves both files and a
    verdict of 0, and is run again (it continues from the
    potential it left)."""
    fn = FileNames()
    tag = f"{step.edge}_"
    basis = f"-{step.basis_scf}"
    potential = os.path.join(
        run_dir, f"{tag}{fn.init_pot}{basis}{fn.dat}")
    iteration = os.path.join(
        run_dir, f"{tag}{fn.iteration}{basis}{fn.dat}")
    if not (os.path.exists(potential)
            and os.path.exists(iteration)):
        return False
    row = _last_data_row(iteration)
    try:
        return (row is not None and len(row) >= 14
                and int(float(row[13])) == 1)
    except ValueError:
        return False


def run_near_edge(run_dir, settings):
    """Compute a near-edge (XANES/ELNES) spectrum: one request,
    four calls of the engine.

    The physics. The spectrum is made of transitions of one
    electron from a core orbital of the target atom to the empty
    states of the crystal. The initial state of each transition
    is the core orbital as it is in the GROUND state. The final
    states are the empty states of the crystal WITH A HOLE in
    that core orbital, because the hole is there while the
    electron is being excited and it pulls the empty states on
    and near the target atom down and inward. So two electronic
    states of the same cell are needed, and the edge begins at
    the difference of their total energies.

    Both states are computed here, in the near-edge directory
    that makeinput made for the target atom. In that directory
    the target atom's core orbitals are kept in the valence
    basis, so the two calculations have the same basis and
    their total energies stand on one footing.

    The steps, each one call of the engine:

    ## 1  ground state   self-consistent cycle     SCF basis
    ## 2  core hole      self-consistent cycle     SCF basis
    ##    (update_pacs writes the edge energy into imago.dat)
    ## 3  ground state   wave functions            post-SCF basis
    ## 4  core hole      wave functions, momentum  post-SCF basis
    ##                   matrix and transitions

    Why four calls. The engine reads the edge energy from
    imago.dat when a call starts, and the number does not exist
    until both cycles have finished; so the transitions cannot
    be in the same call as a cycle. The post-SCF passes are
    apart from the cycles as for every post-SCF job: the cycle
    runs in the smaller basis, and the empty states well above
    the edge need the larger one.

    What is not repeated. Step 1 or 2 is skipped when its cycle
    has already converged in this directory (cycle_is_done).
    Steps 3 and 4 are always started; the engine itself skips a
    k-point whose wave functions are already stored. A second
    edge of the same atom therefore reuses the ground state.

    What the caller receives. The result of the last step that
    ran: step 4 when all went well, or the first step that did
    not end as converged (or skipped), after which nothing
    further is started. Each step takes the lock of the run
    directory for itself, and a time limit in the settings
    applies to each step separately.

    Args:
        run_dir: The near-edge directory (an absolute path).
        settings: The user's ScriptSettings: the near-edge job
            with a core edge such as "1s".

    Returns:
        ImagoResult of the last step that ran.
    """
    if settings.edge == "gs":
        raise ImagoError(
            "-pacs needs a core edge (1s, 2p, ...), not gs."
        )
    scf_basis = settings.basis_scf
    pscf_basis = settings.basis_pscf
    if scf_basis == "no" or pscf_basis == "no":
        raise ImagoError(
            "-pacs needs both an SCF basis and a post-SCF basis."
        )

    # One settings object for each of the four steps.
    steps = [
        step_settings(settings, "gs", (0, "scf"),
                      scf_basis, "no"),
        step_settings(settings, settings.edge, (0, "scf"),
                      scf_basis, "no"),
        step_settings(settings, "gs", WAVE_FUNCTION_JOB,
                      "no", pscf_basis),
        step_settings(settings, settings.edge,
                      (NEAR_EDGE_JOB_ID, settings.job_name),
                      "no", pscf_basis),
    ]

    result = None
    for number, step in enumerate(steps, start=1):

        # A cycle that has already converged here is not run again.
        if number <= 2 and cycle_is_done(run_dir, step):
            continue

        # Both cycles are now done, whether in this request or an
        #   earlier one, so the edge energy can be written. It
        #   must be in imago.dat before step 4 starts, and it is
        #   written before step 3 so that a fault in it (a cycle
        #   not converged, no line for this edge) is reported
        #   before any post-SCF time is spent. No runtime log is
        #   open between two calls of the engine, so one is
        #   opened here for the message.
        if number == 3:
            fn = FileNames()
            runtime_fh = init_io(run_dir, fn)
            try:
                update_pacs(settings.edge, scf_basis, fn,
                            run_dir, runtime_fh)
            finally:
                runtime_fh.close()

        result = _run_core(run_dir, step)
        if result.status not in (RunStatus.CONVERGED,
                                 RunStatus.SKIPPED):
            return result
    return result


def run_structure(structure, options, run_dir, settings=None):
    """Build a run directory from a structure plus makeinput
    options, then run it (DESIGN 6.1.3 + 6.3.6,
    structure-and-options mode). `structure` is a path to an
    imago.skl; `options` are the makeinput options (keyed by
    makeinput's argparse dest names) used to build the run
    directory. Input preparation lives in makeinput's callable
    build API (DESIGN 6.3); this entry point drives it, then
    defers to run_prepared.

    makeinput is imported lazily, so imago.py keeps importing
    without makeinput's environment loaded -- the same courtesy
    ImagoRunner extends to imago (DESIGN 6.2.2). The run
    `settings` (job type, edge, bases) default from `options`
    via from_options, which reads the keys it recognizes (job,
    edge, ...) and ignores the rest; a caller that already holds
    a reconciled settings object may pass it.

    A makeinput contract fault (a missing structure file, an
    unsupported build) raises MakeinputError, which propagates
    to the flight as a failed unit (VISION Principle 10), just
    as an ImagoError from the run does."""
    import makeinput
    if settings is None:
        settings = ScriptSettings.from_options(options)
    makeinput.build_run_dir(structure, options, run_dir)
    return run_prepared(run_dir, settings=settings)


# ------------------------------------------------------------------ #
#                         Main Program                                #
# ------------------------------------------------------------------ #

def main():
    """Thin CLI wrapper over the callable API (DESIGN 6.1.3).
    This is the only layer that touches sys.argv or exits the
    process. It parses the command line, runs the current
    working directory as a prepared run directory (today's sole
    CLI behavior), and translates the returned ImagoResult into
    a process exit code.

    The actual orchestration -- staging inputs, locking, running
    the Fortran binary, collecting outputs -- now lives in the
    callable API (_run_core, run_prepared) so that the cluster
    jobs, the ASE adapter, and the kaleidoscope flight runner
    can reach it without a command line.

    Note: with the convergence verdict now available (PSEUDOCODE
    12.5), the CLI exits non-zero on SCF non-convergence, where
    the historical driver -- which checked only the fort.2
    success file -- exited zero. A FAILED run still exits
    non-zero as before."""

    # Contract faults (e.g. an unconfigured environment) raise
    #   ImagoError; surface the message and exit non-zero, the
    #   same outward behavior as the historical sys.exit paths.
    try:
        settings = ScriptSettings.from_command_line()
        result = run_prepared(os.getcwd(), settings)
    except ImagoError as err:
        sys.stderr.write(f"imago: {err}\n")
        sys.exit(1)

    if result.status in (RunStatus.CONVERGED,
                         RunStatus.SKIPPED):
        sys.exit(0)

    # NOT_CONVERGED, FAILED or TIMED_OUT: report the reason and
    #   exit non-zero.
    sys.stderr.write(f"imago: {result.message}\n")
    sys.exit(1)


if __name__ == '__main__':
    # Everything before this point was a subroutine definition
    #   or a request to import information from external
    #   modules. Only now do we actually start running the
    #   program. The purpose of this is to allow another
    #   python program to import *this* script and call its
    #   functions internally.
    main()
