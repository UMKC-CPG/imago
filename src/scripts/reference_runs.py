## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""reference_runs.py -- turn a declared reference system's run
settings into a calculation kaleidoscope can dispatch (DESIGN 6.2.5
and 6.2.10; PSEUDOCODE 11.4 and 48.3).

Why this module exists
----------------------
A curation manifest states how each reference system is to be run in
words a person reads: ``functional = "wigner"``, ``basis = "fb"``,
``kpoint_integration = "linear-tetrahedral"``.  Two steps stand
between those words and a running calculation, and every client of
kaleidoscope that works from a manifest needs both:

1. **Translate** the words into the coded options that ``makeinput``
   and ``imago`` take (:func:`make_run_options`).
2. **Prepare** each unit's input files in the driver before anything
   is dispatched (:func:`prepare_units`), because kaleidoscope decides
   whether a finished run can be reused by comparing those files byte
   for byte.

Both were written inside the producer of the initial-potential
database (``build_initial_potentials.py``).  The basis test runner
(``basis_tests.py``) needs the same two steps, so by the rule of
ARCHITECTURE 9.7 -- what two clients share moves into a library when
the second one needs it, and no client imports another -- they live
here.  This library imports neither client.

The companion library ``reference_structures.py`` holds the step
before these two: getting the structure file itself.
"""

import os
import subprocess
from typing import Any

from curation_manifest import ReferenceSolid
from kaleidoscope import Flight


# ============================================================
#  The build identity recorded with every run
# ============================================================

def git_sha() -> str:
    """The current HEAD commit, or ``"unknown"`` when git is
    unavailable.  A client records it on every unit it dispatches as
    ``imago_commit`` (``CalcUnit.record``, DESIGN 6.2.4), so that each
    stored result names the build the *client* believed it ran.  It
    is recorded and never compared: it is not part of kaleidoscope's
    run-reuse identity (DESIGN 6.2.5).  This records the client's
    belief, which can drift from the binary actually executed; C84
    hardens it by having Imago stamp its own build commit."""

    try:
        completed = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True, text=True, check=True)
        return completed.stdout.strip() or "unknown"
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


# ============================================================
#  From the manifest's words to the tools' coded options
# ============================================================

# Translation from the manifest's human-readable physics names to
#   the coded option values each tool's argparse dest expects
#   (DESIGN 6.2.10, decision 2).  The client owns this translation
#   because it is where the physics intent is known; the wingbeat
#   downstream only routes keys by namespace and never value-codes.

# Exchange-correlation functional name -> makeinput ``xccode``
#   integer (the codes in ``share/xc_code.dat``).  v1 covers the
#   non-relativistic, spin-restricted functionals a reference-solid
#   manifest selects; extend this map as that vocabulary grows.
_FUNCTIONAL_TO_XCCODE = {
    "wigner": 100,
    "ceperley-alder": 101,
    "hedin-lundqvist": 102,
    "pbe": 200,
}

# k-point integration method name -> makeinput ``scfkpint`` integer
#   (0 = Gaussian broadening / histogram, 1 = the linear analytic
#   tetrahedron).
_KPOINT_INTEGRATION_TO_SCFKPINT = {
    "gaussian": 0,
    "linear-tetrahedral": 1,
}


def _scfkpint_for(token: str) -> int:
    """Map a k-point integration token to makeinput's ``scfkpint``
    code.  ``linear-tetrahedral`` -> 1; ``gaussian`` -> 0.  A
    smeared Gaussian may name its smearing width in the token
    (e.g. ``gaussian-0.1``); the integration *code* is still 0 --
    the width is a separate concern read by :func:`_thermsmear_for`
    and forwarded as makeinput's thermal smearing sigma, so the two
    travel as distinct options.  An unknown token raises at the
    manifest boundary rather than reaching makeinput as a mystery
    value."""
    if token in _KPOINT_INTEGRATION_TO_SCFKPINT:
        return _KPOINT_INTEGRATION_TO_SCFKPINT[token]
    if token.startswith("gaussian-"):
        return 0
    raise ValueError(
        f"unknown kpoint_integration {token!r}; the producer "
        f"understands {sorted(_KPOINT_INTEGRATION_TO_SCFKPINT)} "
        f"(or 'gaussian-<smearing>')")


def _thermsmear_for(token: str) -> float | None:
    """Extract the thermal (electronic) smearing sigma named in a
    smeared Gaussian integration token, or ``None`` when none is
    named.

    A bare ``gaussian`` (or ``linear-tetrahedral``) names no width,
    so the client leaves the smearing unset and makeinput keeps
    its rc-sourced ``therm_smear_main`` default.  A
    ``gaussian-<sigma>`` token (e.g. ``gaussian-0.1``) pins that
    sigma for the run; the client forwards it as makeinput's
    ``thermsmear`` option, which becomes the THERMAL_SMEARING_SIGMA
    field of the SCF input.  The width is an electron-volt
    broadening applied at the Fermi level, matching the engine's
    smearing field.  A malformed width -- a ``gaussian-`` with no
    number, or a non-numeric tail -- raises at the manifest
    boundary rather than reaching makeinput as a mystery value."""
    if not token.startswith("gaussian-"):
        return None
    width_text = token[len("gaussian-"):]
    try:
        return float(width_text)
    except ValueError:
        raise ValueError(
            f"malformed kpoint_integration {token!r}; the smearing "
            f"width after 'gaussian-' must be a number in eV "
            f"(e.g. 'gaussian-0.1')")


def make_run_options(ref: ReferenceSolid) -> dict[str, Any]:
    """The fixed (non-swept) run settings of a reference solid, in
    each tool's own coded vocabulary (DESIGN 6.2.10 / PSEUDOCODE
    11.4).  ``ref`` must be a RESOLVED solid
    (``curation_manifest.resolve_settings``), so that every setting
    read here has a value.

    The manifest records physics in human-readable form
    (``functional = "wigner"``, ``kpoint_integration =
    "linear-tetrahedral"``, ``basis = "fb"``); this function
    translates that into the dest-keyed, coded options the tools'
    ``from_options`` APIs require, so the wingbeat (DESIGN 6.2.2 /
    13.2) can route each key purely by namespace without
    value-coding:

      - ``functional``         -> ``xccode``   (wigner = 100, ...)
      - ``kpoint_integration`` -> ``scfkpint`` (LAT = 1, ...)
      - ``basis``              -> ``scf_basis`` (an imago run-time
                                  selection; imago codes ``fb -> 2``)
      - ``scf_threshold``      -> ``converg``  (the makeinput SCF
                                  convergence limit)
      - ``gaussian-<sigma>``   -> ``thermsmear`` (the makeinput
                                  THERMAL_SMEARING_SIGMA, in eV;
                                  emitted only when the integration
                                  token names a smearing width)
      - ``kpoint_spec.shift``  -> ``kpshift``

    EVERY key here is a real tool input, and that is the property to
    preserve: it is what keeps makeinput's strict unknown-key check a
    pure typo backstop rather than a rule with exceptions (DESIGN
    6.2.10).  The engine build identity is therefore absent -- it
    reaches neither tool and is not part of the cache key, so it
    travels on ``CalcUnit.record`` instead (see :func:`git_sha`).

    This dict carries NO physics-name keys.  The human sub-model
    (basis / functional / kpoint_integration) travels to the
    producer's builder in its own ``submodel`` dict (DESIGN 6.2.8 /
    6.2.10), never mixed in here, so makeinput never sees a name it
    would reject.  The k-point density is also absent, because the
    two clients treat it differently: the producer sweeps it, and its
    builder adds it per grid point (the ``kpd`` option), so a fixed
    value here would collide with the sweep; the basis test runner
    runs at one stated density and adds ``kpd`` itself."""

    try:
        xccode = _FUNCTIONAL_TO_XCCODE[ref.functional]
    except KeyError:
        raise ValueError(
            f"unknown functional {ref.functional!r}; the producer "
            f"understands {sorted(_FUNCTIONAL_TO_XCCODE)}")

    options: dict[str, Any] = {
        "scf_basis": ref.basis,
        "xccode": xccode,
        "scfkpint": _scfkpint_for(ref.kpoint_integration),
        "converg": ref.scf_threshold,
    }
    shift = ref.kpoint_spec.get("shift")
    if shift is not None:
        options["kpshift"] = shift
    # A smeared Gaussian token (``gaussian-<sigma>``) pins the
    #   thermal smearing for the run; a bare token names no width,
    #   so the key is omitted and makeinput keeps its rc default.
    smearing_sigma = _thermsmear_for(ref.kpoint_integration)
    if smearing_sigma is not None:
        options["thermsmear"] = smearing_sigma
    return options


# ============================================================
#  Preparing each unit's inputs before dispatch
# ============================================================

def prepare_units(flight: Flight, workspace: str, units=None) -> None:
    """Build each unit's staged inputs in the DRIVER, before
    dispatch (DESIGN 6.2.5 "Prepare before the hit-test";
    PSEUDOCODE 11.4 Phase 1b).

    ``units`` selects which of the flight's units to prepare; it
    defaults to every unit (a one-shot flight) but the producer's
    climb passes just the rungs it has newly decided (PSEUDOCODE
    4e.7), so an accreting flight re-prepares nothing it already
    staged.

    makeinput's resolved outputs are the cache key files (each
    client declares which in its units' ``key_fields``), so they
    must exist before kaleidoscope's hit-test can read them.  Each
    unit is built into its own per-unit staging directory under
    ``<workspace>/prepare/<id>/<calc...>`` -- deliberately SEPARATE
    from the run directory, so a prior run's staged files are not
    clobbered before the byte-compare (the "must not clobber" rule).
    The unit's ``prepared_dir`` records the staging directory (the
    wingbeat commits it into the run directory on a cache miss), and
    every KeyFile's ``source`` is re-pointed at the freshly built
    copy so the hit-test compares the right file.

    Running makeinput here, in the driver, is also what lets a cache
    hit be decided from local files: a hit never reaches the
    scheduler, so the surviving misses are the only units that cost
    a calculation.
    """

    # The wingbeat's option split is the single source of truth for
    #   which keys build the inputs (makeinput) versus ride as imago
    #   run-time settings; the prepare pass, which replaces the
    #   wingbeat's own build, reuses it so the two cannot drift.
    from kaleidoscope.wingbeats import _partition_options
    import makeinput

    targets = flight.units if units is None else units
    for unit in targets:
        staging = os.path.join(
            workspace, "prepare", unit.id, *unit.calc)
        makeinput_options, _ = _partition_options(unit.options)
        makeinput.build_run_dir(
            unit.structure, makeinput_options, staging)
        unit.prepared_dir = staging
        # Re-point EVERY KeyFile source at the freshly built copy
        #   (the client left them provisional).  Every key file is a
        #   makeinput output and so lands in the same place, which is
        #   why this needs no per-name special casing -- and why
        #   adding a further key file costs nothing here.
        #
        # The join is the unit's directory plus the declared path,
        #   and it is exactly the join the hit-test makes on the
        #   run directory.  That symmetry is the point: the
        #   declared path already carries the `inputs/` level
        #   makeinput writes into, so this pass adds nothing to it
        #   and has no layout of its own to keep in step (DESIGN
        #   6.2.5).
        for key_file in unit.key_fields.files:
            key_file.source = os.path.join(
                staging, key_file.path)
