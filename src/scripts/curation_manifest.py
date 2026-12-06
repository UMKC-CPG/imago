## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Curation-manifest schema library (DESIGN 5.7).

The curation manifest is the hand-authored file that drives the
initial-potential database build: it declares the database-wide
fingerprint recipe (the ``[characterization]`` block), names each
reference solid (its structure source and SCF run settings), and
carries optional per-environment customizations.  The build itself
auto-discovers one representative per distinct environment in every
converged calculation; an entry exists only to override what that
harvest would otherwise produce.  This module is the single, neutral
home for that schema -- the dataclasses a parsed manifest becomes and
the readers that parse and validate the file.

Keeping the schema here, rather than inside any one tool, lets every
side of the pipeline share one definition without depending on the
others.  The producer (``build_initial_potentials``) imports these to
run a manifest; the authoring tool (``expand_manifest``) imports them
to write one.  This library itself depends only on the lower-level
databases it validates against (``initial_potential_db`` for canonical
sub-spec equality, ``guidance_db`` for the valid system-type set), so
nothing in the tool layer is pulled in here.

Two readers are provided.  :func:`load_manifest_v2` is the strict,
complete read the producer uses: every run and harvest field must be
present and every validation rule must hold.  :func:`load_structure_
sources` is the relaxed read behind the ``--materialize-only``
pre-flight: it enforces just enough to materialize each structure, so
a half-written manifest can still be fetched and converted before its
SCF and harvest details are filled in.
"""

import os
import re
import tomllib
from dataclasses import dataclass, field, replace
from typing import Any

import initial_potential_db as ipdb
from guidance_db import VALID_SYSTEM_TYPES


# ============================================================
#  Manifest dataclasses (DESIGN 5.7)
# ============================================================

@dataclass
class ManifestFingerprint:
    """One fingerprint declaration -- a ``method`` plus its
    ``sub_spec`` (DESIGN 5.7).

    The same shape serves both kinds of declaration a manifest
    carries, and the *kind* is fixed by which block holds it, not
    by an authored field:

    - In the database-wide ``[characterization]`` block it is the
      family's **preferred** record -- the one ``sub_spec`` per
      method the consumer queries for a file-dictated structure
      (DESIGN 5.6.5 step 2).  Lifting the recipe into one block
      makes manifest rule 11 (a uniform preferred ``sub_spec`` per
      family) hold *structurally*: a single declaration per method
      cannot diverge between elements.
    - In a ``[[reference_solid.entry.fingerprint]]`` block it is a
      rare **non-preferred** override: an extra ``sub_spec`` to
      harvest for one environment alongside the preferred recipe.

    ``method`` names a matcher (ARCHITECTURE 8.9) and ``sub_spec``
    is its method-specific parameter table.  Unlike a
    :class:`initial_potential_db.FingerprintRecord`, a declaration
    carries *no* payload: the payload is the SCF/loen output the
    producer will harvest, not something the curator writes.

    ``preferred`` is **derived by the reader from the containing
    block**, never read from the file: ``True`` for a
    ``[characterization]`` declaration, ``False`` for a per-entry
    override (manifest rule 10 forbids authoring ``preferred`` on a
    per-entry declaration).  The producer carries the flag onto
    each produced :class:`initial_potential_db.FingerprintRecord`,
    and the writer never serializes it -- a round-trip recovers it
    from the block the declaration lands in.
    """

    method: str
    sub_spec: dict[str, Any]
    preferred: bool = False


@dataclass
class ReferenceEntry:
    """One ``[[reference_solid.entry]]`` customization (DESIGN 5.7).

    An entry is an *optional customization* on an auto-discovered
    environment, not a harvest instruction: the harvest finds one
    representative per distinct environment on its own, and an
    environment no entry mentions is harvested all the same (5.2.2,
    5.2.3).  An entry exists only to override what the harvest would
    otherwise produce, so **every field is optional**:

    - ``atom_site`` -- the representative-atom handle that addresses
      the target environment (1-based site index).  The species
      number cannot be the handle because it is unknown until the
      run's grouping pass; a representative atom is known up front.
      When given it also *pins* that atom as the environment's
      representative.
    - ``element`` -- the element symbol the customization targets,
      cross-checked against the species at ``atom_site`` once Imago
      loads the structure.
    - ``default`` -- marks this environment the element's default
      (per-element-database rule 7).  When no customization
      designates one, the producer falls back to the element's
      ``"isolated"`` baseline, so each file still gets its single
      default entry.  Absent reads as ``False``.
    - ``description`` -- one-sentence prose for the database entry.
      When omitted the producer auto-composes one from the solid's
      ``source_description``, qualified by the species and site.
    - ``label`` -- the label this environment is written under
      (DESIGN 5.2.1).  When omitted the producer derives it at
      harvest from the run's site identity
      (``<reference_id>-<element><species>-t<type>-a<site>``); a
      present ``label`` overrides that derived default.
    """

    element: str | None = None
    atom_site: int | None = None
    default: bool = False
    description: str | None = None
    label: str | None = None
    fingerprints: list[ManifestFingerprint] = field(
        default_factory=list)


@dataclass
class BasisDevelopment:
    """One ``[reference_solid.basis_development]`` table -- the tags
    that make a reference solid a reference system for developing the
    basis set of an element (DESIGN 5.7 rule 12; ARCHITECTURE 16.7).

    A candidate basis is judged by calculations on real systems, and
    the systems are chosen once so that two candidates are always
    compared on the same ground.  These four tags are how a program
    picks "the quick calibration systems for silicon" out of a
    manifest without a list kept by hand.

    - ``role`` -- ``"calibration"`` (the system may influence how a
      basis is made) or ``"validation"`` (it is held back, and only
      checks a finished basis).
    - ``cost_tier`` -- how costly the system is to run, and so when
      it is run: 1 (minutes; small cells; run on every candidate),
      2 (hours; run on the candidates that survive tier 1) or 3
      (the validation set).  A calibration system is tier 1 or 2
      and a validation system is tier 3.
    - ``tests_basis_of`` -- the symbols of the elements whose basis
      this system is evidence for, as the curator wrote them
      (``"Si"``).  It may be fewer than the structure contains:
      alpha-quartz may test silicon and merely contain oxygen.
    - ``chemical_setting`` -- one or more words from
      :data:`VALID_CHEMICAL_SETTINGS` saying what kind of
      surroundings the system puts an atom in (``"oxide"``,
      ``"metal"``, ``"molecule"``, ...), so that the systems of an
      element can be seen to cover different situations.

    The tags only SELECT.  They describe no calculation: no value
    here reaches a run's options or its cache identity, and the
    producer of the initial-potential database does not read them.
    """

    role: str
    cost_tier: int
    tests_basis_of: list[str]
    chemical_setting: list[str]


@dataclass
class ReferenceSolid:
    """One ``[[reference_solid]]`` -- a curated reference system.

    Carries everything the SCF run needs (the structure source,
    ``kpoint_spec``, ``scf_threshold``) plus the list of
    per-site harvest declarations.  Exactly one of ``cod_id`` (with
    ``cod_revision``) or ``structure_path`` is set (rule 4); the
    unused alternative is ``None``.

    ``system_type`` is one of the four guidance system types
    (``"crystalline"`` / ``"amorphous"`` / ``"nanostructure"`` /
    ``"molecular"``); it drives which guidance sub-model the
    predictor consults (DESIGN 7) and is recorded on the produced
    entry for forensics.  ``basis`` / ``functional`` /
    ``kpoint_integration`` are the (basis, functional, integration)
    sub-model the reference run uses; together they select the
    predictor sub-model (DESIGN 7.6) and are recorded on every
    produced entry's context.  These five run settings -- the
    sub-model triple plus ``kpoint_spec`` and ``scf_threshold`` --
    are *optional* per solid: an omitted one (``None`` here)
    inherits the manifest's top-level ``[defaults]`` block (DESIGN
    5.7).  The loader requires each to be *resolvable* -- present
    here or in ``[defaults]`` -- and the producer resolves them
    after load (:func:`resolve_settings`), so nothing it emits
    depends on an implicit default (VISION Principles 5 and 11).

    ``source_description`` is an optional one-line, structure-level
    description of the solid (the hint cod_fish reads from the CIF).
    The harvest composes each environment's auto-description from
    it, qualified by the species and site it discovers (5.2.1); a
    per-entry ``description`` customization can still replace any
    one by hand.  ``None`` when the curator authored no hint.

    ``kpoint_convergence_threshold`` is the one *harvest* setting a
    solid may carry (DESIGN 5.7): the per-atom energy-flatness
    tolerance (eV/atom) its k-point ladder must reach before the
    converged rung is harvested (DESIGN 7.8).  Unlike the run
    settings it is not fed into any calculation and it carries a
    built-in default (:data:`DEFAULT_KPOINT_CONVERGENCE_THRESHOLD`),
    so it resolves solid -> ``[harvest]`` -> built-in and the
    manifest may omit it entirely.  ``None`` here until resolved.

    A solid sets this when its own ladder is noisier than the
    default assumes, or quieter and worth judging more tightly.  The
    value is bounded from below by the ladder's own rung-to-rung
    scatter, not chosen freely -- see the constant for why.

    ``basis_development`` is the optional table of tags that makes
    this solid a reference system for developing a basis set
    (:class:`BasisDevelopment`; DESIGN 5.7 rule 12).  ``None`` for a
    solid that serves the initial-potential database only.
    """

    reference_id: str
    system_type: str
    basis: str | None = None
    functional: str | None = None
    kpoint_integration: str | None = None
    kpoint_spec: dict[str, Any] | None = None
    scf_threshold: float | None = None
    cell: str | None = None
    cod_id: int | None = None
    cod_revision: str | None = None
    structure_path: str | None = None
    source_description: str | None = None
    kpoint_convergence_threshold: float | None = None
    basis_development: BasisDevelopment | None = None
    entries: list[ReferenceEntry] = field(default_factory=list)


@dataclass
class CurationManifest:
    """The whole curation manifest, parsed and validated.

    ``manifest_path`` is retained so later pipeline steps can
    resolve ``structure_path`` entries relative to the manifest's
    directory and report errors against the source file.

    ``characterization`` is the database-wide fingerprint recipe
    lifted out of the ``[characterization]`` block (DESIGN 5.7): at
    most one declaration per method, each marked ``preferred`` by
    the reader.  It is the one ``sub_spec`` per family the consumer
    queries (5.6.5 step 2) and the producer harvests for every
    environment.  :func:`load_manifest_v2` requires at least one
    declaration here (manifest rule 2), so a loaded manifest always
    carries a recipe; the field defaults to an empty list only for
    a manifest assembled in memory before its recipe is set.

    ``defaults`` is the optional top-level ``[defaults]`` block:
    the shared run settings (``basis``, ``functional``,
    ``kpoint_integration``, ``kpoint_spec``, ``scf_threshold``) a
    solid inherits when it omits them (DESIGN 5.7).  Empty when the
    manifest names every setting on every solid.

    ``harvest`` is the optional top-level ``[harvest]`` block: the
    shared harvest settings (v1: ``kpoint_convergence_threshold``) a
    solid inherits when it omits its own (DESIGN 5.7).  Unlike the
    run settings these govern how finished runs are read back, not
    how they run, and carry built-in defaults, so the block may be
    omitted entirely (each solid then takes the built-in).
    """

    schema_version: int
    manifest_path: str
    characterization: list[ManifestFingerprint] = field(
        default_factory=list)
    defaults: dict[str, Any] = field(default_factory=dict)
    harvest: dict[str, Any] = field(default_factory=dict)
    reference_solids: list[ReferenceSolid] = field(
        default_factory=list)


# ============================================================
#  Shared defaults + run-setting resolution (DESIGN 5.7)
#
#  cod_fish and expand_manifest source the default recipe and
#  [defaults] run settings from here, so the values live in one
#  place and cannot drift between the two authoring tools.
# ============================================================

DEFAULT_BASIS = "fb"
DEFAULT_FUNCTIONAL = "wigner"

# Linear tetrahedral Brillouin-zone integration, with the Bloechl
#   correction (DESIGN 5.7, DESIGN 1.6).  This is the default
#   because the producer has to pick an integration scheme BEFORE
#   it can know whether the solid is a metal -- that is what the
#   k-point ladder discovers, often only several rungs up -- so the
#   choice must be safe under both answers.
#
# In a metal it is the one that behaves.  Unsmeared Gaussian
#   integration sorts each state into the occupied or the empty set
#   by which side of the Fermi level its eigenvalue falls on, so a
#   small refinement of the mesh can carry a state across and move
#   the total energy by a whole state's worth.  Refining then
#   rattles the energy instead of settling it, by amounts that do
#   not shrink with the mesh spacing -- the noise floor the k-point
#   flatness tolerance below has to sit above.  The tetrahedron
#   method interpolates the bands between mesh points and
#   integrates over the occupied volume, so a tetrahedron straddling
#   the Fermi level changes its occupied fraction continuously.
#
# In an insulator it costs nothing.  Where a real gap sits at the
#   Fermi level every tetrahedron is wholly occupied or wholly
#   empty, the Bloechl weights reduce to a quarter per corner, and
#   summing over the tetrahedra sharing a k-point gives back the
#   uniform mesh weight -- so the scheme returns the Gaussian answer
#   exactly.  Measured, not argued: si_fd-3m_227_2001 at mesh 6-6-6
#   gives the same total energy either way.
#
# The default belongs to the GROUND STATE.  A core-level
#   spectroscopy run (XANES/ELNES) names "gaussian" and gets it:
#   the core-hole correction is written against the flat sorted
#   occupation array and its band arithmetic does not carry over to
#   the tetrahedral (band, kpoint, spin) array unexamined.
DEFAULT_KPOINT_INTEGRATION = "linear-tetrahedral"

# The SCF self-consistency threshold: how far a SINGLE run must
#   iterate toward its own fixed point.  Distinct from the k-point
#   flatness tolerance below, which compares FINISHED runs to each
#   other; this one is part of the cache key, and that one is not.
DEFAULT_SCF_THRESHOLD = 1.0e-6

# The cell a reference run computes in (DESIGN 5.7): ``"prim"``
#   is the primitive reduction of the structure's space group,
#   ``"full"`` its conventional cell.  This is a COST setting,
#   not a physics one -- the harvested potential and every
#   fingerprint are cell-invariant -- so it selects no predictor
#   sub-model.
#
# The primitive cell is the default because it is measurably
#   cheaper: a primitive cell of an n-fold centred lattice holds n
#   times fewer atoms and takes n times more k-points at a fixed
#   density, which nets out to about HALF the cost of a converged
#   calculation (measured 1.9x on both diamond silicon and Si III
#   BC8, and expected to improve for larger cells).  Correctness
#   is unaffected: converged energies agree to 0.002 meV/atom, and
#   the axis classes the mesh climb depends on agree with imago's
#   own runtime computation for every centring tested.
VALID_CELLS = ("full", "prim")
DEFAULT_CELL = "prim"

# The schema versions the two readers accept, and the one the
#   authoring tools write (DESIGN 5.7 rule 1).  Version 3 adds one
#   thing to version 2 -- the optional basis_development table below
#   -- and changes the meaning of nothing else, which is why a
#   version 2 file still loads without being edited.
SUPPORTED_SCHEMA_VERSIONS = (2, 3)
CURRENT_SCHEMA_VERSION = 3

# The [reference_solid.basis_development] table (DESIGN 5.7 rule 12;
#   the reasons for these names are DESIGN 22.3).  The table is
#   optional, but when present it holds exactly these four keys.
BASIS_DEVELOPMENT_TABLE = "basis_development"
BASIS_DEVELOPMENT_KEYS = ("role", "cost_tier", "tests_basis_of",
                          "chemical_setting")
VALID_ROLES = ("calibration", "validation")

## The cost tiers each role may carry (the "levels" of ARCHITECTURE
##   16.7):
##   tier 1   calibration, run in minutes on cells of ~20 atoms
##   tier 2   calibration, run in hours
##   tier 3   the validation set
VALID_COST_TIERS = {"calibration": (1, 2),
                    "validation": (3,)}

# The closed list of words a system's `chemical_setting` tag may
#   use: what kind of surroundings the system puts an atom in.  A
#   closed list so that a misspelling is refused at load, where
#   "oxide" and "oxides" would otherwise be two different tags in
#   silence.  A new kind of system is added by adding its word here.
VALID_CHEMICAL_SETTINGS = (
    "elemental", "oxide", "nitride", "carbide", "silicide",
    "hydride", "metal", "magnetic", "molecule", "layer", "slab",
    "tube", "molecular_solid", "high_coordination")

# A chemical-setting word that repeats what `system_type` already
#   says must agree with it, so that the two fields of one
#   declaration can never contradict each other.
SETTING_NEEDS_SYSTEM_TYPE = {"molecule": "molecular"}

## The element symbols, lower case, in order of atomic number (the
##   103 elements of the program's element table).  Held here as
##   plain text so that this leaf library can check a
##   `tests_basis_of` tag without loading the element database from
##   $IMAGO_DATA.
ELEMENT_SYMBOLS = (
    "h", "he", "li", "be", "b", "c", "n", "o", "f", "ne", "na",
    "mg", "al", "si", "p", "s", "cl", "ar", "k", "ca", "sc", "ti",
    "v", "cr", "mn", "fe", "co", "ni", "cu", "zn", "ga", "ge", "as",
    "se", "br", "kr", "rb", "sr", "y", "zr", "nb", "mo", "tc", "ru",
    "rh", "pd", "ag", "cd", "in", "sn", "sb", "te", "i", "xe", "cs",
    "ba", "la", "ce", "pr", "nd", "pm", "sm", "eu", "gd", "tb", "dy",
    "ho", "er", "tm", "yb", "lu", "hf", "ta", "w", "re", "os", "ir",
    "pt", "au", "hg", "tl", "pb", "bi", "po", "at", "rn", "fr", "ra",
    "ac", "th", "pa", "u", "np", "pu", "am", "cm", "bk", "cf", "es",
    "fm", "md", "no", "lr")

DEFAULT_REDUCE_SUB_SPEC = {
    "level": 2, "thick": 0.5, "cutoff": 5.0, "tolerance": 0.05}
DEFAULT_BISPECTRUM_SUB_SPEC = {
    "twoj1": 8, "twoj2": 8, "cutoff": 9.0}

# The producer's built-in k-point flatness tolerance, used when a
#   solid names neither its own kpoint_convergence_threshold nor a
#   [harvest] block (DESIGN 5.7 / 7.8).  Per atom, in eV
#   (1e-3 = 1 meV/atom).  Unlike the run settings this has a
#   resolve-time fallback, so the [harvest] block -- and the key --
#   may be omitted entirely.
#
# This number is a FLOOR set by the ladder rather than a taste
#   (DESIGN 3.12.3).  It must sit ABOVE the rung-to-rung scatter of
#   the energies it judges: a bar beneath the noise cannot be
#   cleared by convergence, only by two coincidences in a row, so a
#   search that demands persistence will reject correct answers and
#   occasionally accept lucky ones.  The earlier 5.0e-4 sat beneath
#   all measured scatter and converged two of thirteen seed solids.
#
# The scatter that argued for a 2e-3 bar -- 0.0008 to 0.0047
#   eV/atom across the seed solids -- was measured on METALS, whose
#   energies oscillate as the mesh crosses the Fermi surface.  That
#   is not incidental: the oscillation is why their ladders are
#   noisy AND why they cannot converge in k-points at all.  Those
#   ladders no longer reach this test, because the gap test stops a
#   metal on every search shape before any convergence work is done.
#   What is left for this threshold to judge is insulators, whose
#   ladders settle rather than oscillate, and for the six ordinary
#   si_fd-3m seeds 1e-3 and 2e-3 pick the IDENTICAL mesh,
#   [10,10,10].
#
# What the tightening buys is GAP quality, not energy.  ``gap_ev``
#   is read off whichever rung the climb stopped on and is a
#   predictor key that nothing downstream re-converges -- unlike the
#   potential, which the consuming SCF re-converges by
#   construction.  A looser bar stops earlier and so records a
#   coarser-mesh gap.
#
# Before moving this again, re-measure the scatter of the ladders
#   it will actually judge -- and note that a looser value also
#   loosens the bracket phase, which reads this multiplied by
#   `stride_flatness_multiple`, so two climbs at different
#   thresholds are not one ladder scored twice.
DEFAULT_KPOINT_CONVERGENCE_THRESHOLD = 1.0e-3

# The six run settings that may live in the top-level [defaults]
#   block and be inherited per solid (DESIGN 5.7).  system_type is
#   NOT among them: it is structure metadata, named per solid.
RUN_SETTING_KEYS = ("basis", "functional", "kpoint_integration",
                    "kpoint_spec", "scf_threshold", "cell")

# The run settings exempt from rule 2's resolvability requirement
#   (DESIGN 5.7).  The rule exists so that nothing the producer
#   EMITS rides on an implicit default (VISION Principle 11); the
#   other five settings are each recorded on the entries a run
#   produces, but ``cell`` is recorded nowhere -- it selects no
#   sub-model and no harvested value depends on it -- so a
#   manifest that never names a cell leaves no provenance gap,
#   only accepts the conventional cell.  The exemption ends the
#   moment ``cell`` is recorded on an entry: it becomes emitted
#   knowledge and rejoins the rule.
EXEMPT_RUN_SETTING_KEYS = ("cell",)

# The harvest settings that may live in the top-level [harvest]
#   block (DESIGN 5.7).  Unlike the run settings these govern how
#   finished runs are READ BACK, not how they run:
#   ``kpoint_convergence_threshold`` (a scalar, per-solid
#   overridable) and the optional ``kpoint_climb`` sub-table
#   (database-wide policy tuning for the adaptive mesh climb,
#   DESIGN 3.12.6).
HARVEST_SETTING_KEYS = ("kpoint_convergence_threshold",
                        "kpoint_climb")

# The tuning knobs the ``[harvest.kpoint_climb]`` sub-table may
#   carry (DESIGN 5.7 / 3.12.6).  Eleven name mesh_climb's
#   ``PolicyThresholds`` fields (the confidence-to-shape knobs, the
#   bracket phase's ``max_stride`` cap, the curator's ``climb_shape``
#   choice, the ``stride_flatness_multiple`` that loosens the bracket
#   test, the ``metal_gap_threshold`` gap below which a rung is judged
#   a metal, and the ``crystalline_floor_axis_count`` per-axis
#   cap that opens a crystalline climb above the coarse regime);
#   ``max_count`` is the per-axis climb ceiling.  Each carries a
#   provisional built-in default (mesh_climb), so the sub-table -- and
#   any knob -- may be omitted; the loader validates the keys so a
#   mistyped knob fails loudly rather than silently defaulting.
#   Database-wide: no per-solid override (unlike the threshold).  A
#   test asserts this list stays in step with mesh_climb.
KPOINT_CLIMB_KEYS = ("confidence_high", "grid_width",
                     "start_offset_moderate", "start_offset_cold",
                     "flat_needed_confident", "flat_needed_cold",
                     "max_stride", "climb_shape",
                     "stride_flatness_multiple",
                     "metal_gap_threshold",
                     "crystalline_floor_axis_count",
                     "max_count")


def default_run_settings() -> dict[str, Any]:
    """The shared ``[defaults]`` run settings the authoring tools
    emit (DESIGN 5.7): the full basis, the Wigner functional,
    linear tetrahedral k-point integration, no fixed k-point
    density (the producer predicts and verifies it), the 1e-6 SCF
    threshold, and the primitive cell.

    These are what a NEWLY AUTHORED manifest says, not fallbacks.
    The loader requires every run setting to resolve from the solid
    or from ``[defaults]`` (rule 2), so a manifest that names
    something else is honoured exactly as written.

    ``cell`` is emitted here even though it is exempt from the
    resolvability rule: a manifest need not name it, but an
    authoring tool writing a fresh one should say what it chose
    rather than leave the reader to know the built-in default."""

    return {
        "basis": DEFAULT_BASIS,
        "functional": DEFAULT_FUNCTIONAL,
        "kpoint_integration": DEFAULT_KPOINT_INTEGRATION,
        "kpoint_spec": {},
        "scf_threshold": DEFAULT_SCF_THRESHOLD,
        "cell": DEFAULT_CELL,
    }


def default_characterization() -> list[ManifestFingerprint]:
    """The canonical database-wide preferred recipe (DESIGN 5.7):
    the settled reduce and bispectrum sub-specs, each its family's
    single preferred record.  The authoring tools stamp this into
    the ``[characterization]`` block so the file loads (the block is
    required, manifest rule 2) and the consumer has one preferred
    descriptor per family to match against (5.6.5 step 2).  A curator
    who wants a different recipe edits the emitted block."""

    return [
        ManifestFingerprint(
            method="reduce",
            sub_spec=dict(DEFAULT_REDUCE_SUB_SPEC), preferred=True),
        ManifestFingerprint(
            method="bispectrum",
            sub_spec=dict(DEFAULT_BISPECTRUM_SUB_SPEC),
            preferred=True)]


def resolve_settings(solid: ReferenceSolid,
                     defaults: dict[str, Any],
                     harvest: dict[str, Any]) -> ReferenceSolid:
    """Return a copy of ``solid`` with its settings filled from the
    shared blocks (DESIGN 5.7).  A run setting the solid left
    ``None`` inherits the matching ``[defaults]`` value; the one
    harvest setting, ``kpoint_convergence_threshold``, resolves the
    solid's own value, else the ``[harvest]`` block, else the
    built-in :data:`DEFAULT_KPOINT_CONVERGENCE_THRESHOLD`.

    The producer resolves each solid once after load so the rest of
    the pipeline reads fully-populated settings, while the library
    keeps solids sparse so the writer can emit the compact
    ``[defaults]``-plus-overrides form.  Every run setting is assumed
    resolvable, which :func:`load_manifest_v2` guarantees (rule 2);
    the harvest setting always resolves via its built-in fallback."""

    def pick(key: str) -> Any:
        own = getattr(solid, key)
        return own if own is not None else defaults.get(key)

    threshold = solid.kpoint_convergence_threshold
    if threshold is None:
        threshold = harvest.get(
            "kpoint_convergence_threshold",
            DEFAULT_KPOINT_CONVERGENCE_THRESHOLD)

    return replace(
        solid,
        basis=pick("basis"),
        functional=pick("functional"),
        kpoint_integration=pick("kpoint_integration"),
        kpoint_spec=pick("kpoint_spec"),
        scf_threshold=pick("scf_threshold"),
        # `cell` alone among the run settings may be absent from
        #   BOTH the solid and [defaults] (it is exempt from rule
        #   2), so it falls back to the built-in default here --
        #   the same solid -> defaults -> built-in shape the
        #   harvest setting above uses.
        cell=pick("cell") or DEFAULT_CELL,
        kpoint_convergence_threshold=threshold)


# ============================================================
#  Manifest reader (DESIGN 5.7; PSEUDOCODE 11.4 load_manifest_v2)
# ============================================================

def _require(condition: bool, path: str, message: str) -> None:
    """Strict-refusal guard: raise ``ValueError`` if false.

    Mirrors the validation style of ``initial_potential_db``: every
    failure names the manifest file path and the specific rule and
    offending entry, so the curator can fix the source directly.
    There is no warning-and-continue path anywhere in the loader.
    """

    if not condition:
        raise ValueError(f"{path}: {message}")


def _is_list_of_distinct_strings(value: Any) -> bool:
    """True when ``value`` is a non-empty list of strings in which
    no string occurs twice -- the shape both list-valued tags of a
    ``basis_development`` table (``tests_basis_of`` and
    ``chemical_setting``) must have."""

    return (isinstance(value, list)
            and len(value) > 0
            and all(isinstance(item, str) for item in value)
            and len(set(value)) == len(value))


def parse_basis_development(ref: dict[str, Any], schema_version: Any,
                            path: str) -> BasisDevelopment | None:
    """Read and check the ``basis_development`` table of one raw
    ``[[reference_solid]]`` (DESIGN 5.7 rule 12; PSEUDOCODE 48.2).

    Returns ``None`` when the solid has no such table, which is the
    case for every reference solid that serves the initial-potential
    database only.  When the table is present it must be complete
    and hold nothing else: the four keys of
    :data:`BASIS_DEVELOPMENT_KEYS`, each with a value from its closed
    set.  A table that is half written or misspelt is refused here,
    at load, because a tag that silently failed to register would
    drop its system out of every selection without a word.

    Both readers call this one function, so the strict and the
    relaxed view of a manifest cannot come to disagree about what a
    valid table is.

    Parameters
    ----------
    ref : dict
        The raw mapping of one ``[[reference_solid]]``, straight from
        ``tomllib``.
    schema_version : Any
        The manifest's ``schema_version``.  The table is allowed only
        at version 3.
    path : str
        The manifest's path, for the error message.
    """

    if BASIS_DEVELOPMENT_TABLE not in ref:
        return None

    rid = ref.get("reference_id", "?")
    where = f"manifest rule 12: [[reference_solid {rid}]]"

    _require(schema_version == 3, path,
             f"{where} carries a {BASIS_DEVELOPMENT_TABLE} table, "
             f"which needs schema_version = 3 (found "
             f"{schema_version!r})")

    table = ref[BASIS_DEVELOPMENT_TABLE]
    _require(isinstance(table, dict), path,
             f"{where} {BASIS_DEVELOPMENT_TABLE} must be a table")

    # Exactly the four keys: name whatever is missing and whatever
    #   is not one of them, so one reading of the message is enough
    #   to mend the file.
    missing_keys = [key for key in BASIS_DEVELOPMENT_KEYS
                    if key not in table]
    unlisted_keys = sorted(key for key in table
                           if key not in BASIS_DEVELOPMENT_KEYS)
    _require(not missing_keys and not unlisted_keys, path,
             f"{where} {BASIS_DEVELOPMENT_TABLE} must hold exactly "
             f"the keys {BASIS_DEVELOPMENT_KEYS}; missing: "
             f"{missing_keys}, not allowed: {unlisted_keys}")

    role = table["role"]
    _require(role in VALID_ROLES, path,
             f"{where} role {role!r} is not one of {VALID_ROLES}")

    # The cost tier must suit the role.  A bool is refused
    #   explicitly: Python counts True as the integer 1.
    cost_tier = table["cost_tier"]
    allowed_tiers = VALID_COST_TIERS[role]
    _require(isinstance(cost_tier, int)
             and not isinstance(cost_tier, bool)
             and cost_tier in allowed_tiers, path,
             f"{where} cost_tier {cost_tier!r} is not allowed for "
             f"the {role} role (allowed: {allowed_tiers})")

    for name in ("tests_basis_of", "chemical_setting"):
        _require(_is_list_of_distinct_strings(table[name]), path,
                 f"{where} {name} must be a non-empty list of "
                 f"strings with no repeats (found {table[name]!r})")

    # Whether each element is really IN the structure cannot be
    #   checked here: the structure may not have been fetched yet.
    #   The program that uses the tags checks that once it has the
    #   structure.  What can be checked is that each is an element.
    for symbol in table["tests_basis_of"]:
        _require(symbol.lower() in ELEMENT_SYMBOLS, path,
                 f"{where} tests_basis_of holds {symbol!r}, which "
                 f"is not an element symbol")

    for word in table["chemical_setting"]:
        _require(word in VALID_CHEMICAL_SETTINGS, path,
                 f"{where} chemical_setting word {word!r} is not "
                 f"one of {VALID_CHEMICAL_SETTINGS}")
        # The relaxed reader allows system_type to be absent; only
        #   then is this agreement test passed over.
        if word in SETTING_NEEDS_SYSTEM_TYPE and "system_type" in ref:
            needed_type = SETTING_NEEDS_SYSTEM_TYPE[word]
            _require(ref["system_type"] == needed_type, path,
                     f"{where} chemical_setting word {word!r} needs "
                     f"system_type = {needed_type!r} (found "
                     f"{ref['system_type']!r})")

    return BasisDevelopment(
        role=role, cost_tier=cost_tier,
        tests_basis_of=list(table["tests_basis_of"]),
        chemical_setting=list(table["chemical_setting"]))


def load_manifest_v2(path: str,
                     known_methods: set[str] | None = None
                     ) -> CurationManifest:
    """Read and validate the curation manifest (schema v2 or v3).

    The name dates from schema version 2 and is kept because the
    function is called from many places; it reads version 2 and
    every later version listed in :data:`SUPPORTED_SCHEMA_VERSIONS`.

    Implements ``load_manifest_v2`` of PSEUDOCODE 11.4 and the
    validation rules of DESIGN 5.7.  Strict refusal throughout: any
    rule violation raises ``ValueError`` naming the rule, the file,
    and the offending reference solid or entry.

    The manifest file must exist (a deliberate choice -- a missing
    manifest is a hard error, not an empty curation set), so an
    absent ``path`` raises ``FileNotFoundError``.

    ``known_methods`` is the optional set of registered matcher
    names used to enforce rule 9 (a fingerprint ``method`` must be a
    registered matcher).  Callers without a registry pass ``None``
    and rule 9 is skipped -- the matcher registry lives in
    ``makeinput.py`` (ARCHITECTURE 8.9) and is not wired in until
    C54.  When supplied it is checked against every method, both in
    the ``[characterization]`` block and in per-entry overrides.
    Rule 8 (per-entry ``(method, sub_spec)`` uniqueness) is enforced
    regardless, using the same canonical sub-spec equality as the
    per-element-database reader.

    The validation rules (DESIGN 5.7):

    1. ``schema_version`` must be 2 or 3.  Version 3 adds only the
       optional ``basis_development`` table of rule 12.
    2. Every ``[[reference_solid]]`` carries ``reference_id``,
       ``system_type``, ``basis``, ``functional``,
       ``kpoint_integration``, ``kpoint_spec``, and
       ``scf_threshold``; ``system_type`` must be one of the four
       guidance system types (``crystalline`` / ``amorphous`` /
       ``nanostructure`` / ``molecular``).  A top-level
       ``[characterization]`` block declaring at least one
       fingerprint is also required: it sets the database-wide
       preferred recipe, so a manifest without one is refused.
    3. ``[[reference_solid.entry]]`` blocks are *optional*
       customizations (DESIGN 5.2.2): a solid may carry none, and
       every customization field (``element``, ``atom_site``,
       ``default``, ``description``, ``label``) is optional.  An
       entry only overrides what the harvest would otherwise
       produce; an unmentioned environment is harvested all the
       same.
    4. Exactly one of ``cod_id`` / ``structure_path`` per solid;
       ``cod_id`` must be a positive integer with a non-empty
       ``cod_revision``; ``structure_path`` must resolve to an
       existing file under the manifest's directory.
    5. ``reference_id`` is unique across the manifest and is
       label-safe (lowercase letters, digits, ``-``, ``_``),
       because it is embedded verbatim in every derived entry
       label and typed into ``-pot`` (DESIGN 5.2.1).
    6. For customizations with an explicit ``label`` (and
       ``element``), ``(element, label)`` is unique across the
       manifest.  Derived labels are unique by construction (each
       auto-discovered environment mints its own from the run
       identity, DESIGN 5.2.1), so they need no cross-manifest
       check.
    7. At most one ``default = true`` customization per element at
       load time (the "exactly one per harvested element" half is
       checked at harvest, once the run reveals which elements
       exist).  An element with no default customization falls back
       to its ``"isolated"`` baseline at harvest (DESIGN 5.7).
    8. Within one entry's fingerprint declarations,
       ``(method, sub_spec)`` is unique.
    9. Every fingerprint ``method`` is a registered matcher
       (checked only when ``known_methods`` is supplied).
    10. The ``[characterization]`` block declares *at most one*
       fingerprint per ``method``; that single declaration is the
       family's database-wide preferred record.  A method named
       twice there, or a per-entry declaration marked
       ``preferred = true``, is a hard error: the preferred recipe
       has exactly one home (DESIGN 5.6.5).
    11. Holds *structurally* (no runtime check): because the
       preferred recipe is the single ``[characterization]``
       declaration per method, the preferred ``sub_spec`` for a
       family cannot diverge between elements.  Non-preferred
       per-entry overrides may use any ``sub_spec``.
    """

    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"curation manifest not found: {path} (a manifest "
            f"is required; create it or pass --manifest)")

    with open(path, "rb") as handle:
        raw = tomllib.load(handle)

    # ----- Rule 1: schema_version must be one this reader knows.
    _require(raw.get("schema_version") in SUPPORTED_SCHEMA_VERSIONS,
             path,
             f"manifest rule 1: schema_version must be one of "
             f"{SUPPORTED_SCHEMA_VERSIONS} "
             f"(found {raw.get('schema_version')!r})")

    manifest_dir = os.path.dirname(os.path.abspath(path))

    # ----- Rules 9, 10: the [characterization] block is the
    # database-wide preferred recipe.  At most one fingerprint per
    # method (rule 10) and each method a registered matcher (rule
    # 9, gated on known_methods).  That single declaration per
    # method IS the family's preferred record, so the reader stamps
    # preferred=True on it; per-entry overrides (parsed below) may
    # never be preferred.  Rule 11 then holds by construction: one
    # declaration per method cannot diverge between elements.
    characterization: list[ManifestFingerprint] = []
    char_methods: set[str] = set()
    char_block = raw.get("characterization", {})
    for fp in char_block.get("fingerprint", []):
        _require("method" in fp and "sub_spec" in fp, path,
                 "manifest rule 10: [characterization] fingerprint "
                 "must carry both method and sub_spec")
        method = fp["method"]
        if known_methods is not None:
            _require(method in known_methods, path,
                     f"manifest rule 9: unknown matcher method "
                     f"{method!r} in [characterization]")
        _require(method not in char_methods, path,
                 f"manifest rule 10: method {method!r} declared "
                 f"twice in [characterization] (the preferred "
                 f"recipe has exactly one home)")
        char_methods.add(method)
        characterization.append(ManifestFingerprint(
            method=method, sub_spec=dict(fp["sub_spec"]),
            preferred=True))

    # ----- Rule 2: the recipe is required.  A manifest must declare
    # a [characterization] block with at least one fingerprint, so
    # the build cannot silently produce a database with no preferred
    # descriptors for the consumer to match against (DESIGN 5.7,
    # VISION Principles 5 and 11).  The relaxed --materialize-only reader
    # (load_structure_sources) does not apply this -- it only
    # materializes structures and never harvests.
    _require(len(characterization) > 0, path,
             "manifest rule 2: a [characterization] block declaring "
             "at least one fingerprint is required (it sets the "
             "database-wide preferred recipe the consumer matches "
             "against)")

    # ----- The optional [defaults] block: the shared run settings
    # a solid inherits when it omits them (DESIGN 5.7).  Only the
    # five run-setting keys are meaningful here; any other key is
    # ignored.  Solids stay sparse (a missing setting is None); the
    # producer resolves each one against these defaults after load
    # (resolve_settings).
    raw_defaults = {key: raw["defaults"][key]
                    for key in RUN_SETTING_KEYS
                    if key in raw.get("defaults", {})}

    # ----- The optional [harvest] block: the shared harvest
    # settings a solid inherits when it omits its own (DESIGN 5.7).
    # v1 holds one key.  It is EXEMPT from the resolvability rule
    # below -- unlike a run setting it carries a built-in default,
    # so a manifest that names neither it nor a [harvest] block is
    # accepted and resolve_settings supplies the built-in.
    raw_harvest = {key: raw["harvest"][key]
                   for key in HARVEST_SETTING_KEYS
                   if key in raw.get("harvest", {})}
    # Validate the climb sub-table's knobs so a mistyped one fails
    #   at load rather than silently taking its default (a curator
    #   who wrote a knob down meant it; DESIGN 3.12.6 / 5.7).
    for knob in raw_harvest.get("kpoint_climb", {}):
        _require(knob in KPOINT_CLIMB_KEYS, path,
                 "unknown [harvest.kpoint_climb] knob: " + repr(knob))

    seen_ref_ids: set[str] = set()
    seen_element_label: set[tuple[str, str]] = set()
    # elem -> count of default=true customizations (rule 7 load
    # half: at most one per element; the exactly-one-per-harvested-
    # element half is checked at harvest, DESIGN 5.7).
    default_per_element: dict[str, int] = {}

    reference_solids: list[ReferenceSolid] = []

    for ref in raw.get("reference_solid", []):
        # ----- Rule 2: required per-solid fields.  reference_id and
        # system_type are always named per solid.  The five run
        # settings may be named here or inherited from [defaults]
        # (DESIGN 5.7), but each must be RESOLVABLE one way or the
        # other -- they select the guidance sub-model and land on
        # every produced entry, so nothing emitted rides on an
        # implicit default (VISION Principles 5 and 11).
        for field_name in ("reference_id", "system_type"):
            _require(field_name in ref, path,
                     f"manifest rule 2: [[reference_solid]] "
                     f"missing field: {field_name}")
        for field_name in RUN_SETTING_KEYS:
            # An exempt setting carries a built-in default and is
            #   recorded nowhere, so omitting it leaves no
            #   provenance gap (DESIGN 5.7).
            if field_name in EXEMPT_RUN_SETTING_KEYS:
                continue
            _require(field_name in ref or field_name in raw_defaults,
                     path,
                     f"manifest rule 2: [[reference_solid "
                     f"{ref.get('reference_id', '?')}]] run setting "
                     f"{field_name} is not resolvable (absent here "
                     f"and from [defaults])")

        rid = ref["reference_id"]

        # ----- Rule 2 (domain): a named cell must be one of the two
        # valid values, wherever it is named.  A typo would
        # otherwise reach structure_control, which refuses any token
        # that is neither "full" nor "prim" -- but only after the
        # COD fetch, so catching it at load is both earlier and
        # clearer about where the bad value came from.
        for source in (ref, raw_defaults):
            if "cell" in source:
                _require(source["cell"] in VALID_CELLS, path,
                         f"manifest rule 2: cell {source['cell']!r} "
                         f"is not one of {VALID_CELLS}")

        # ----- Rule 5 (charset): reference_id is embedded verbatim
        # in every derived entry label and typed into -pot, so it
        # must be label-safe -- lowercase letters, digits, hyphen,
        # underscore (DESIGN 5.2.1).  Checked before the uniqueness
        # tally so a malformed id fails with the clearer message.
        _require(re.fullmatch(r"[a-z0-9_-]+", rid) is not None, path,
                 f"manifest rule 5: reference_id {rid!r} is not "
                 f"label-safe (use lowercase letters, digits, '-', "
                 f"'_'); it is embedded verbatim in derived labels")

        # ----- Rule 2 (domain): system_type must be one of the four
        # guidance system types -- the predictor switches its
        # sub-model on it (DESIGN 7), so an unknown value is a hard
        # error rather than a silently mis-signed entry.
        _require(ref["system_type"] in VALID_SYSTEM_TYPES, path,
                 f"manifest rule 2: [[reference_solid {rid}]] "
                 f"system_type {ref['system_type']!r} is not one "
                 f"of {VALID_SYSTEM_TYPES}")

        # ----- Rule 4: exactly one structure source.
        has_cod = "cod_id" in ref
        has_path = "structure_path" in ref
        _require(has_cod != has_path, path,
                 f"manifest rule 4: [[reference_solid {rid}]] "
                 f"must set exactly one of cod_id or "
                 f"structure_path")
        if has_cod:
            # cod_id must be a positive integer and cod_revision
            # must be present and non-empty (so the build pins
            # against a specific upstream COD revision).
            cod_id = ref["cod_id"]
            _require(isinstance(cod_id, int)
                     and not isinstance(cod_id, bool)
                     and cod_id > 0, path,
                     f"manifest rule 4: cod_id must be a positive "
                     f"integer ({rid}), got {cod_id!r}")
            _require("cod_revision" in ref
                     and isinstance(ref["cod_revision"], str)
                     and len(ref["cod_revision"]) > 0, path,
                     f"manifest rule 4: cod_revision required "
                     f"(non-empty string) when cod_id is set "
                     f"({rid})")
        else:
            sp = os.path.join(manifest_dir, ref["structure_path"])
            _require(os.path.isfile(sp), path,
                     f"manifest rule 4: structure_path resolves "
                     f"to a missing file: {sp} ({rid})")

        # ----- Rule 5: reference_id uniqueness.
        _require(rid not in seen_ref_ids, path,
                 f"manifest rule 5: duplicate reference_id: {rid}")
        seen_ref_ids.add(rid)

        entries: list[ReferenceEntry] = []
        for entry in ref.get("entry", []):
            # ----- Rule 3: entries are OPTIONAL customizations and
            # every field is optional (DESIGN 5.2.2).  An absent
            # element / atom_site / description / label is filled by
            # the harvest; an absent default reads as False.
            elem = entry.get("element")
            label = entry.get("label")

            # ----- Rule 6: only an EXPLICIT label (with an element
            # to key it on) needs the cross-manifest (element,
            # label) uniqueness check -- two solids cannot both
            # produce, e.g., ("Au", "default_solid").  Derived
            # labels are unique by construction (each environment
            # mints its own from the run identity, DESIGN 5.2.1), so
            # they need no check here.
            if label is not None and elem is not None:
                key = (elem, label)
                _require(key not in seen_element_label, path,
                         f"manifest rule 6: duplicate "
                         f"(element, label): {key}")
                seen_element_label.add(key)

            # ----- Rule 7 (load half): count default=true
            # customizations per element; "at most one" is checked
            # after the full walk.  Only countable when the
            # customization names its element.
            if entry.get("default", False) and elem is not None:
                default_per_element[elem] = (
                    default_per_element.get(elem, 0) + 1)

            # ----- Per-entry fingerprint declarations are RARE
            # overrides: extra NON-preferred sub_specs harvested for
            # this environment alongside the [characterization]
            # recipe.  Rules 8 (uniqueness), 9 (known method), and
            # 10 (may-not-be-preferred) apply.
            fingerprints: list[ManifestFingerprint] = []
            seen_method_subspec: set = set()
            for fp in entry.get("fingerprint", []):
                _require("method" in fp and "sub_spec" in fp, path,
                         f"manifest rule 8: fingerprint "
                         f"declaration must carry both method and "
                         f"sub_spec ({rid}, label={label})")
                method = fp["method"]
                sub_spec = fp["sub_spec"]

                # Rule 10: a per-entry declaration may not be
                # preferred -- the preferred record of each family
                # is fixed database-wide by [characterization].
                _require(not fp.get("preferred", False), path,
                         f"manifest rule 10: per-entry fingerprint "
                         f"may not be preferred ({rid}, "
                         f"label={label}); set it in "
                         f"[characterization]")

                # Rule 9: method must be a registered matcher.
                # Skipped when the caller passed no registry.
                if known_methods is not None:
                    _require(method in known_methods, path,
                             f"manifest rule 9: unknown matcher "
                             f"method {method!r} ({rid}, "
                             f"label={label})")

                # Rule 8: (method, sub_spec) unique within this
                # entry, using the per-element-database reader's
                # canonical sub-spec equality (so key order and
                # int-vs-float spelling do not matter).
                canon = ipdb.canonicalize_sub_spec(sub_spec)
                fp_key = (method, canon)
                _require(fp_key not in seen_method_subspec, path,
                         f"manifest rule 8: duplicate "
                         f"(method, sub_spec) in entry {label} "
                         f"of {rid}")
                seen_method_subspec.add(fp_key)

                fingerprints.append(ManifestFingerprint(
                    method=method, sub_spec=dict(sub_spec),
                    preferred=False))

            entries.append(ReferenceEntry(
                element=elem,
                atom_site=entry.get("atom_site"),
                label=label,
                default=bool(entry.get("default", False)),
                description=entry.get("description"),
                fingerprints=fingerprints))

        # Solids stay SPARSE: a setting the solid omits is left None
        #   here and inherited (run settings from [defaults], the
        #   harvest setting from [harvest] or its built-in) when the
        #   producer resolves the solid (resolve_settings).
        reference_solids.append(ReferenceSolid(
            reference_id=rid,
            system_type=ref["system_type"],
            basis=ref.get("basis"),
            functional=ref.get("functional"),
            kpoint_integration=ref.get("kpoint_integration"),
            kpoint_spec=(dict(ref["kpoint_spec"])
                         if "kpoint_spec" in ref else None),
            scf_threshold=ref.get("scf_threshold"),
            cell=ref.get("cell"),
            cod_id=ref.get("cod_id"),
            cod_revision=ref.get("cod_revision"),
            structure_path=ref.get("structure_path"),
            source_description=ref.get("source_description"),
            kpoint_convergence_threshold=ref.get(
                "kpoint_convergence_threshold"),
            # ----- Rule 12: the optional basis_development tags.
            basis_development=parse_basis_development(
                ref, raw["schema_version"], path),
            entries=entries))

    # ----- Rule 7 post-loop (load half): at most one default=true
    # customization per element.  Zero is allowed -- an element may
    # take its default at harvest, or fall back to its isolated
    # baseline (DESIGN 5.7); the "exactly one per HARVESTED element"
    # half is checked once the run reveals which elements exist.
    # Sorting keeps the message deterministic.
    for elem in sorted(default_per_element):
        count = default_per_element[elem]
        _require(count <= 1, path,
                 f"manifest rule 7: element {elem} has {count} "
                 f"default=true customizations across the manifest "
                 f"(at most one)")

    return CurationManifest(
        schema_version=raw["schema_version"],
        manifest_path=os.path.abspath(path),
        characterization=characterization,
        defaults=raw_defaults,
        harvest=raw_harvest,
        reference_solids=reference_solids)


# ============================================================
#  Structure-source reader (DESIGN 5.7): the relaxed pre-flight
#  read behind --materialize-only
# ============================================================

def load_structure_sources(path: str) -> list[ReferenceSolid]:
    """Parse ONLY the structure sources from a curation manifest --
    the relaxed read behind ``--materialize-only`` (DESIGN 5.7).

    The full ``load_manifest_v2`` requires every run and harvest
    field (``kpoint_spec``, ``scf_threshold``, the basis / functional
    / integration sub-model, the per-site entries and their
    fingerprint declarations).  A curator who has just pinned a fresh
    structure set does not have those yet: the natural order of work
    is to get every structure fetching and converting cleanly FIRST,
    eyeball the skeletons, and only then fill in the SCF and harvest
    details.  This reader enforces just enough to materialize each
    solid -- schema version (rule 1), a label-safe and unique
    ``reference_id`` (rule 5), and exactly one valid structure source
    (rule 4).  ``system_type`` is captured when present (it is an
    intrinsic structure property a sketch already carries) but is not
    domain-checked here; the run and harvest fields are left at
    harmless placeholders, because this relaxed view is never
    dispatched, only materialized.  That lets a half-written manifest
    still be pre-flighted, and lets the authoring tool
    (``expand_manifest``) read the same sketch back to complete it.

    ``cell`` is the one exception among the run settings, because it
    is the one this relaxed view actually consumes: it names the
    cached skeleton the conversion writes (DESIGN 5.7).  Leaving it
    at a placeholder would have the pre-flight write a file the real
    run then fails to recognise, quietly re-fetching and re-
    converting every structure the pre-flight had already prepared.
    So it resolves here exactly as the full loader resolves it --
    solid, then ``[defaults]``, then the built-in default."""

    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"curation manifest not found: {path} (a manifest "
            f"is required; create it or pass --manifest)")

    with open(path, "rb") as handle:
        raw = tomllib.load(handle)

    # ----- Rule 1: schema_version must be one this reader knows
    # (same gate the full loader applies, so a v1 file fails
    # identically here).
    _require(raw.get("schema_version") in SUPPORTED_SCHEMA_VERSIONS,
             path,
             f"manifest rule 1: schema_version must be one of "
             f"{SUPPORTED_SCHEMA_VERSIONS} "
             f"(found {raw.get('schema_version')!r})")

    # Only `cell` is read from [defaults] here -- the one run
    #   setting this relaxed view consumes (see the docstring).
    raw_defaults = raw.get("defaults", {})

    seen_ref_ids: set[str] = set()
    sources: list[ReferenceSolid] = []

    for ref in raw.get("reference_solid", []):
        # reference_id is the one per-solid field the pre-flight
        #   genuinely needs: it names the cached CIF and skeleton.
        _require("reference_id" in ref, path,
                 "manifest rule 2: [[reference_solid]] missing "
                 "field: reference_id")
        rid = ref["reference_id"]

        # ----- Rule 5 (charset + uniqueness): the id is embedded in
        # the cached filenames and, later, in derived labels, so it
        # must be label-safe and appear at most once.
        _require(re.fullmatch(r"[a-z0-9_-]+", rid) is not None, path,
                 f"manifest rule 5: reference_id {rid!r} is not "
                 f"label-safe (use lowercase letters, digits, '-', "
                 f"'_'); it is embedded verbatim in derived labels")
        _require(rid not in seen_ref_ids, path,
                 f"manifest rule 5: duplicate reference_id: {rid}")
        seen_ref_ids.add(rid)

        # ----- Rule 4: exactly one structure source, validated the
        # same way the full loader validates it.
        has_cod = "cod_id" in ref
        has_path = "structure_path" in ref
        _require(has_cod != has_path, path,
                 f"manifest rule 4: [[reference_solid {rid}]] "
                 f"must set exactly one of cod_id or "
                 f"structure_path")
        cod_id = None
        cod_revision = None
        structure_path = None
        if has_cod:
            cod_id = ref["cod_id"]
            _require(isinstance(cod_id, int)
                     and not isinstance(cod_id, bool)
                     and cod_id > 0, path,
                     f"manifest rule 4: cod_id must be a positive "
                     f"integer ({rid}), got {cod_id!r}")
            _require("cod_revision" in ref
                     and isinstance(ref["cod_revision"], str)
                     and len(ref["cod_revision"]) > 0, path,
                     f"manifest rule 4: cod_revision required "
                     f"(non-empty string) when cod_id is set "
                     f"({rid})")
            cod_revision = ref["cod_revision"]
        else:
            # File existence is verified at materialize time, which
            #   resolves it against the manifest directory and reports
            #   the resolved path -- no need to duplicate that here.
            structure_path = ref["structure_path"]

        # `cell` resolves for real (solid -> [defaults] -> built-in):
        #   it names the cached skeleton, so a placeholder here would
        #   desync the pre-flight from the run that follows it.
        cell = ref.get("cell", raw_defaults.get("cell", DEFAULT_CELL))
        _require(cell in VALID_CELLS, path,
                 f"manifest rule 2: cell {cell!r} is not one of "
                 f"{VALID_CELLS}")

        sources.append(ReferenceSolid(
            reference_id=rid,
            system_type=ref.get("system_type", ""), basis="",
            functional="", kpoint_integration="", kpoint_spec={},
            scf_threshold=0.0, cell=cell, cod_id=cod_id,
            cod_revision=cod_revision,
            structure_path=structure_path,
            source_description=ref.get("source_description"),
            # The tags are read and checked here as well (rule 12):
            #   expand_manifest completes a sketch from this view,
            #   and a view without them would have the completed
            #   manifest written back with its tags gone.
            basis_development=parse_basis_development(
                ref, raw["schema_version"], path)))

    return sources


# ============================================================
#  Manifest writer (DESIGN 5.7): serialize a CurationManifest
# ============================================================
#
# The hand-rolled emitter mirrors initial_potential_db.save in
# spirit -- the project writes its own TOML so the exact layout
# stays under our control -- but its goals differ.  The database
# writer's payload floats use a 17-digit form to round-trip
# binary64 exactly; a manifest is human-authored configuration
# instead, so floats use Python's shortest round-trippable repr
# (0.05, 5.0, 1e-06) and inline-table keys keep the order they
# were given, both so the file reads naturally to a curator.  The
# output round-trips through load_manifest_v2: writing a manifest
# and reading it back yields the same reference solids.


## TOML 1.0 basic-string escape table.  Backslash and double
## quote get their literal escapes; the named control characters
## get their short sequences.  Any other control character (below
## 0x20 or 0x7F) is emitted as "\uXXXX" by _quote.
_TOML_ESCAPES = {
    "\\": "\\\\",
    "\"": "\\\"",
    "\b": "\\b",
    "\t": "\\t",
    "\n": "\\n",
    "\f": "\\f",
    "\r": "\\r",
}


def _quote(text: str) -> str:
    """Quote a string as a TOML 1.0 basic string.

    Backslash, double quote, and the named control characters get
    the standard escape sequences; any other control character
    (code point below 0x20 or equal to 0x7F) gets a ``\\uXXXX``
    escape.  Every other character passes through unchanged.  This
    matters mainly for a free-text ``description``; the other
    string fields (reference_id, element symbols, method names) are
    already restricted to safe characters.
    """

    out = ["\""]
    for ch in text:
        if ch in _TOML_ESCAPES:
            out.append(_TOML_ESCAPES[ch])
        elif ord(ch) < 0x20 or ord(ch) == 0x7F:
            out.append(f"\\u{ord(ch):04X}")
        else:
            out.append(ch)
    out.append("\"")
    return "".join(out)


def _scalar(value: Any) -> str:
    """Render a scalar in TOML form for a manifest.

    ``bool`` is tested before ``int`` because Python's ``bool`` is
    a subclass of ``int``.  Integers print as bare digits; floats
    use ``repr``, which gives the shortest decimal string that
    reads back as the same float (so ``0.05`` stays ``0.05`` and
    ``1e-06`` stays ``1e-06``) rather than a padded scientific
    form; strings are quoted as TOML basic strings.
    """

    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, str):
        return _quote(value)
    raise TypeError(
        f"curation_manifest writer: unsupported value type "
        f"{type(value).__name__} (value: {value!r})")


def _value(value: Any) -> str:
    """Render any manifest value: a nested dict becomes an inline
    table, a list becomes an inline array, and anything else a
    scalar (:func:`_scalar`).  Inline tables and arrays are used
    for ``kpoint_spec``, a fingerprint ``sub_spec``, and a
    ``shift`` triple -- the only non-scalar manifest values."""

    if isinstance(value, dict):
        return _inline_table(value)
    if isinstance(value, list):
        return "[" + ", ".join(_value(item) for item in value) + "]"
    return _scalar(value)


def _inline_table(table: dict[str, Any]) -> str:
    """Render a dict as a TOML inline table, keeping key order.

    Unlike the database writer's alphabetical-sort emitter, key
    order is preserved here so a curator-authored ``sub_spec`` such
    as ``{ level = 2, thick = 0.5, cutoff = 5.0, tolerance = 0.05 }``
    reads in its natural order rather than alphabetised.  An empty
    table renders as ``{}``.
    """

    if not table:
        return "{}"
    pairs = [f"{key} = {_value(val)}" for key, val in table.items()]
    return "{ " + ", ".join(pairs) + " }"


def _field(key: str, value: Any) -> str:
    """Render one top-level ``key = value`` manifest line, quoting
    or formatting the value per its type (:func:`_value`)."""

    return f"{key} = {_value(value)}"


def format_manifest(manifest: CurationManifest) -> str:
    """Serialize a :class:`CurationManifest` to TOML text, at the
    schema version the manifest carries.

    A solid's ``basis_development`` tags are emitted as a
    ``[reference_solid.basis_development]`` sub-table directly after
    the solid's own fields.  They need schema version 3 (rule 12), so
    a manifest that carries tags at a lower version raises
    ``ValueError``; the version is never raised quietly on the
    curator's behalf.

    The emitted file round-trips through :func:`load_manifest_v2`:
    the manifest it yields equals the one written here.  Every
    top-level block the reader parses therefore has a counterpart
    here, or a curator's setting would vanish on the next
    authoring pass.  The database-wide ``[characterization]``
    recipe is emitted first (after ``schema_version``), then the
    optional ``[defaults]`` run settings and the optional
    ``[harvest]`` harvest settings -- each written only when
    non-empty -- then each ``[[reference_solid]]`` emits its
    scalar fields and any run settings it overrides, then its
    ``[[reference_solid.entry]]`` sub-tables, each followed by its
    ``[[reference_solid.entry.fingerprint]]`` sub-tables -- the
    order TOML requires (a table's own keys before any of its
    sub-tables).  Blank lines separate blocks for readability.

    Customization fields are emitted only when set, since every one
    is optional (DESIGN 5.2.2): ``element`` / ``atom_site`` /
    ``description`` / ``label`` are emitted only when not ``None``,
    and ``default`` only when true (an absent flag reads as false).
    A per-solid ``source_description`` is emitted only when present.
    The ``preferred`` flag is never serialized: it is recovered
    from the block a declaration lands in (``True`` for a
    ``[characterization]`` record, ``False`` for a per-entry one),
    so the writer emits no ``preferred`` key anywhere.
    """

    lines = [_field("schema_version", manifest.schema_version)]

    # The database-wide preferred recipe (DESIGN 5.7).  Each method
    #   is its own [[characterization.fingerprint]] sub-table; the
    #   preferred flag is structural, so it is never written.
    if manifest.characterization:
        lines.append("")
        lines.append("[characterization]")
        for fingerprint in manifest.characterization:
            lines.append("[[characterization.fingerprint]]")
            lines.append(_field("method", fingerprint.method))
            lines.append(_field("sub_spec", fingerprint.sub_spec))

    # The shared run settings (DESIGN 5.7), emitted as a top-level
    #   [defaults] table after the recipe.  Each solid below names
    #   only the settings it overrides; the rest inherit from here.
    if manifest.defaults:
        lines.append("")
        lines.append("[defaults]")
        for key in RUN_SETTING_KEYS:
            if key in manifest.defaults:
                lines.append(_field(key, manifest.defaults[key]))

    # The shared harvest settings (DESIGN 5.7): how finished runs
    #   are read BACK, as opposed to how they are run.  Emitted on
    #   the same when-non-empty rule as [defaults] above -- silent
    #   when the manifest leans on the built-in default, faithful
    #   when a curator wrote a tolerance down.  Omitting it would
    #   drop an authored kpoint_convergence_threshold on rewrite.
    if manifest.harvest:
        lines.append("")
        lines.append("[harvest]")
        # The scalar settings first; the kpoint_climb sub-table is a
        #   dict, emitted as its own [harvest.kpoint_climb] block.
        for key in HARVEST_SETTING_KEYS:
            if key == "kpoint_climb":
                continue
            if key in manifest.harvest:
                lines.append(_field(key, manifest.harvest[key]))
        climb = manifest.harvest.get("kpoint_climb")
        if climb:
            lines.append("")
            lines.append("[harvest.kpoint_climb]")
            for knob in KPOINT_CLIMB_KEYS:
                if knob in climb:
                    lines.append(_field(knob, climb[knob]))

    for solid in manifest.reference_solids:
        lines.append("")
        lines.append("[[reference_solid]]")
        lines.append(_field("reference_id", solid.reference_id))
        lines.append(_field("system_type", solid.system_type))
        # Exactly one structure source is set (rule 4); emit
        #   whichever this solid carries.
        if solid.cod_id is not None:
            lines.append(_field("cod_id", solid.cod_id))
            lines.append(_field("cod_revision", solid.cod_revision))
        else:
            lines.append(
                _field("structure_path", solid.structure_path))
        # Run settings are emitted only when this solid overrides
        #   them; an omitted (None) one inherits from [defaults].
        if solid.basis is not None:
            lines.append(_field("basis", solid.basis))
        if solid.functional is not None:
            lines.append(_field("functional", solid.functional))
        if solid.kpoint_integration is not None:
            lines.append(_field("kpoint_integration",
                                solid.kpoint_integration))
        if solid.kpoint_spec is not None:
            lines.append(_field("kpoint_spec", solid.kpoint_spec))
        if solid.scf_threshold is not None:
            lines.append(
                _field("scf_threshold", solid.scf_threshold))
        if solid.cell is not None:
            lines.append(_field("cell", solid.cell))
        if solid.source_description is not None:
            lines.append(_field("source_description",
                                solid.source_description))

        # The basis-development tags (rule 12): a sub-table, so it
        #   follows every key of the solid itself, as TOML requires.
        tags = solid.basis_development
        if tags is not None:
            if manifest.schema_version < 3:
                raise ValueError(
                    f"reference solid {solid.reference_id!r} carries "
                    f"{BASIS_DEVELOPMENT_TABLE} tags, which need "
                    f"schema_version 3; this manifest is version "
                    f"{manifest.schema_version}")
            lines.append("")
            lines.append(
                f"[reference_solid.{BASIS_DEVELOPMENT_TABLE}]")
            lines.append(_field("role", tags.role))
            lines.append(_field("cost_tier", tags.cost_tier))
            lines.append(
                _field("tests_basis_of", tags.tests_basis_of))
            lines.append(
                _field("chemical_setting", tags.chemical_setting))

        for entry in solid.entries:
            lines.append("")
            lines.append("[[reference_solid.entry]]")
            # Every customization field is optional (DESIGN 5.2.2),
            #   so each is emitted only when the entry sets it.
            if entry.element is not None:
                lines.append(_field("element", entry.element))
            if entry.atom_site is not None:
                lines.append(_field("atom_site", entry.atom_site))
            if entry.default:
                lines.append(_field("default", entry.default))
            if entry.description is not None:
                lines.append(
                    _field("description", entry.description))
            if entry.label is not None:
                lines.append(_field("label", entry.label))

            for fingerprint in entry.fingerprints:
                lines.append("")
                lines.append(
                    "[[reference_solid.entry.fingerprint]]")
                lines.append(_field("method", fingerprint.method))
                lines.append(
                    _field("sub_spec", fingerprint.sub_spec))

    return "\n".join(lines) + "\n"


def write_manifest(manifest: CurationManifest, path: str) -> None:
    """Write :func:`format_manifest` output to ``path`` (overwriting
    any existing file), the file-producing counterpart of the
    pure-text formatter."""

    with open(path, "w") as handle:
        handle.write(format_manifest(manifest))
