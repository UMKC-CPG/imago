## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""mesh_climb.py -- the producer-side k-point mesh primitives and
the adaptive-climb search over them (DESIGN 3.12; PSEUDOCODE 4c /
4e).

Why this module exists
----------------------
The historical-guidance producer (``build_initial_potentials.py``)
converges each reference solid's k-point sampling before it
harvests a potential.  DESIGN 3.12 replaces the old fixed grid of
requested *densities* with an adaptive climb through symmetry-
compatible *meshes*: the density is the transferable currency the
guidance database is keyed on, but the mesh is the natural unit
for *searching*, because for a high-symmetry cell only a handful of
distinct meshes exist and each is a genuinely different
calculation.

imago (the Fortran engine) already knows how to turn a density
into a mesh and reduce it to the irreducible wedge -- but at
runtime, one cell at a time.  The producer reasons about meshes
for many materials *before* it dispatches anything (to seed and
step the climb), so it needs the same mesh arithmetic in Python.
This module is that arithmetic, re-expressed on plain count
vectors:

- **Axis classes** (4c.1 / 4c.7): which reciprocal axes the point
  group couples, so they must share a count.  Sourced from the
  space-group operations and the loaded cell, mirroring imago's
  ``computeRealPointOps -> computeRecipPointOps ->
  computeAxisClasses`` (DESIGN 2.7).
- **Axial count selection** (4c.2): the most isotropic integer
  mesh, per class, that meets a density floor.
- **Rung mechanics** (4e.1): the one-step-up / one-step-down
  moves the climb takes through the distinct meshes.

The climb's control loop (``converge_by_climb``) and the two
dispatch modes live in this module too, but they take the actual
run-a-round action as an injected callback, so nothing here
imports the dispatch layer -- these functions stay pure and
unit-testable (VISION Principle 9/12).

Conventions
-----------
Count vectors, reciprocal magnitudes, and axis-class labels are
plain 0-indexed length-3 Python lists ``[a, b, c]`` -- NOT the
1-indexed sentinel-slot layout the Fortran uses.  A 3x3 matrix is
a list of three rows, each a list of three floats.  Lattices are
passed with their vectors as ROWS (the ``StructureControl``
layout).
"""

from collections import namedtuple


# ==================================================================
#  Small 3x3 linear algebra
#
#  Hand-rolled to keep this module free of a numpy dependency, in
#  the same spirit as ``structure_control.make_inv_or_recip_lattice``
#  (which inverts 3x3 lattices by cofactor expansion).  The guidance
#  producer chain is deliberately import-light so the test suite
#  starts fast on the networked venv.
# ==================================================================

def _transpose(matrix):
    """Return the transpose of a 3x3 matrix (rows <-> columns)."""
    return [[matrix[column][row] for column in range(3)]
            for row in range(3)]


def _mat_mul(left, right):
    """Return the 3x3 matrix product ``left * right``."""
    return [[sum(left[row][k] * right[k][column] for k in range(3))
             for column in range(3)]
            for row in range(3)]


def _determinant3x3(matrix):
    """Return the determinant of a 3x3 matrix by cofactor
    expansion along the first row."""
    return (
        matrix[0][0] * (matrix[1][1] * matrix[2][2]
                        - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2]
                          - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1]
                          - matrix[1][1] * matrix[2][0]))


def _inverse3x3(matrix):
    """Return the inverse of a 3x3 matrix via the adjugate divided
    by the determinant.  Raises ``ValueError`` on a singular
    matrix -- for the lattices and point operations this module
    handles, that signals a degenerate cell or a corrupt space
    group rather than a recoverable condition."""
    determinant = _determinant3x3(matrix)
    if abs(determinant) < 1.0e-12:
        raise ValueError(
            "cannot invert a (near-)singular 3x3 matrix; the cell "
            "or space-group operation is degenerate")
    # Cofactor matrix, then transpose (the adjugate), then scale.
    cofactor = [
        [(matrix[(row + 1) % 3][(col + 1) % 3]
          * matrix[(row + 2) % 3][(col + 2) % 3]
          - matrix[(row + 1) % 3][(col + 2) % 3]
          * matrix[(row + 2) % 3][(col + 1) % 3])
         for col in range(3)]
        for row in range(3)]
    adjugate = _transpose(cofactor)
    return [[adjugate[row][col] / determinant for col in range(3)]
            for row in range(3)]


def _round_to_integer_matrix(matrix, tolerance=1.0e-6):
    """Round a 3x3 matrix to the nearest integer entries, but only
    when every entry is already within ``tolerance`` of an integer.

    A valid lattice automorphism (a point-group operation expressed
    in a lattice basis) is an integer matrix of determinant +/-1
    (DESIGN 2.7).  The conjugation ``T^-1 * R * T`` therefore lands
    on integers up to floating-point round-off, which this cleans.
    An entry that is NOT near an integer after conjugation means the
    inputs do not describe a genuine lattice automorphism -- a
    corrupt cell or space group -- so we raise rather than silently
    round a bogus operation into the axis-class union-find."""
    cleaned = [[0] * 3 for _ in range(3)]
    for row in range(3):
        for col in range(3):
            nearest = round(matrix[row][col])
            if abs(matrix[row][col] - nearest) > tolerance:
                raise ValueError(
                    "point-group operation is not integer in the "
                    "lattice basis after conjugation "
                    f"(entry {matrix[row][col]!r}); the cell or "
                    "space group is inconsistent")
            cleaned[row][col] = int(nearest)
    return cleaned


# How far an entry of a rotation, written in the basis of the loaded
#   lattice, may lie from a whole number and the operation still count
#   as one the loaded lattice has.  imago's computeRealPointOps uses
#   the same number (PSEUDOCODE 4b.3), and the two must agree, because
#   the producer's axis classes are checked against imago's.
WHOLE_NUMBER_TOLERANCE = 1.0e-6


def _whole_number_matrix_or_none(matrix):
    """Return ``matrix`` with every entry replaced by the whole number
    it lies beside, or ``None`` when some entry is not beside one.

    This is the test of whether a point-group operation belongs to
    the loaded lattice (DESIGN 2.7).  An operation maps a lattice
    onto itself exactly when its rotation, written in that lattice's
    basis, is a matrix of whole numbers.  A supercell with unequal
    repeat counts fails this for some operations of the crystal: a
    cubic cell doubled along ``a`` alone turns the four-fold rotation
    about ``c`` into a matrix that holds a one-half.  ``None`` is the
    answer for such an operation, and the caller leaves it out; it is
    not an error.
    """
    whole = [[0] * 3 for _ in range(3)]
    for row in range(3):
        for col in range(3):
            nearest = round(matrix[row][col])
            if abs(matrix[row][col] - nearest) > WHOLE_NUMBER_TOLERANCE:
                return None
            whole[row][col] = int(nearest)
    return whole


# ==================================================================
#  Axis classes (DESIGN 3.8; PSEUDOCODE 4c.1, 4c.7)
# ==================================================================

def _union_find_root(parent, node):
    """Return the representative root of ``node`` with path
    compression, over a 0-indexed ``parent`` array."""
    while parent[node] != node:
        parent[node] = parent[parent[node]]
        node = parent[node]
    return node


def compute_axis_classes(recip_point_ops):
    """Return the axis-class label of each reciprocal axis
    (PSEUDOCODE 4c.1; DESIGN 3.8).

    Two reciprocal axes are *coupled* when some operation connects
    them off the diagonal; the transitive closure of coupling gives
    the classes that must share a k-point count.  The reciprocal-
    space operations are used because the k-point mesh transforms
    under them.  The returned list has three entries, each the
    union-find root of its axis; axes with equal labels are one
    class.  (The labels themselves are arbitrary; only their
    equality pattern is meaningful.)

    ``recip_point_ops`` is a sequence of 3x3 integer matrices.
    """
    parent = [0, 1, 2]
    for operation in recip_point_ops:
        for row in range(3):
            for column in range(3):
                if row != column and operation[row][column] != 0:
                    root_row = _union_find_root(parent, row)
                    root_column = _union_find_root(parent, column)
                    if root_row != root_column:
                        parent[root_column] = root_row
    return [_union_find_root(parent, axis) for axis in range(3)]


def axis_classes_for_cell(conv_abc_point_ops, loaded_lattice,
                          conv_lattice):
    """Return a cell's axis classes, sourced the way the producer
    must (PSEUDOCODE 4c.7; DESIGN 2.7).

    This is the Python mirror of imago's runtime chain
    ``computeRealPointOps -> computeRecipPointOps ->
    computeAxisClasses``.  The producer needs a cell's axis classes
    *before* it dispatches any run (to seed and step the climb), so
    it cannot read them back from a run; it recomputes them from the
    same two ingredients imago uses.

    Parameters
    ----------
    conv_abc_point_ops
        The space-group rotation matrices as stored on disk in
        ``share/spaceDB/<sg>`` -- conventional-cell-abc fractional
        form, each acting as ``r' = R*r`` (the producer already
        reads these to write the kp file).  A sequence of 3x3
        matrices.
    loaded_lattice, conv_lattice
        The loaded and conventional cells, 3x3, with their lattice
        vectors as ROWS (the ``StructureControl`` layout), in a
        common length unit.  Only their ratio enters, so the unit
        cancels.  ``loaded_lattice`` is the cell imago will load:
        the conventional cell or its primitive reduction, repeated
        by any supercell the skeleton asked for
        (``StructureControl.real_lattice``).  ``conv_lattice`` is
        the one conventional cell
        (``StructureControl.full_cell_real_lattice``).

    The change of basis is formed from the two lattices in the same
    way for every cell, as in imago: it comes out as the identity
    when the loaded cell is the conventional cell, as the centering
    matrix for a primitive reduction, and with the repeat counts in
    it for a supercell.

    An operation is used only if the loaded lattice has it, which is
    so exactly when its rotation in the loaded basis is a matrix of
    whole numbers (see ``_whole_number_matrix_or_none``).  imago
    leaves out the same operations by the same test, so the classes
    returned here are computed from the operations imago folds its
    mesh under.  For a single cell none is left out.  A cell that
    lacks the symmetry its space group claims is not detected here;
    imago's orthogonality check stops such a run when it starts.

    Returns
    -------
    list of int
        The three axis-class labels (see ``compute_axis_classes``).
    """
    # Vectors-as-columns are the transpose of the row-major storage.
    #   T = Lc^-1 * L carries loaded-fractional to
    #   conventional-fractional coordinates (DESIGN 2.7).
    conv_columns = _transpose(conv_lattice)
    loaded_columns = _transpose(loaded_lattice)
    change_of_basis = _mat_mul(
        _inverse3x3(conv_columns), loaded_columns)
    inverse_change = _inverse3x3(change_of_basis)

    recip_point_ops = []
    for conventional_op in conv_abc_point_ops:
        # Direct-space op in the loaded basis: an ordinary
        #   similarity, because direct fractional coordinates are
        #   covariant (DESIGN 2.7).
        loaded_op = _whole_number_matrix_or_none(_mat_mul(
            inverse_change, _mat_mul(conventional_op,
                                     change_of_basis)))
        # Leave out an operation that the loaded lattice does not
        #   have (a supercell with unequal repeat counts).
        if loaded_op is None:
            continue
        # Reciprocal-space twin: the inverse transpose, because
        #   k-point fractional coordinates are contravariant.  This
        #   is the operation the mesh actually folds under.  The
        #   inverse of a whole-number matrix of determinant +/-1 is
        #   another, so the rounding here only cleans the division.
        recip_op = _transpose(_inverse3x3(loaded_op))
        recip_point_ops.append(_round_to_integer_matrix(recip_op))

    return compute_axis_classes(recip_point_ops)


def _identity3x3():
    """Return a fresh 3x3 identity matrix."""
    return [[1 if row == column else 0 for column in range(3)]
            for row in range(3)]


# ==================================================================
#  Axial count selection (DESIGN 3.7; PSEUDOCODE 4c.2)
# ==================================================================

def distinct_classes(classes):
    """Return the distinct axis-class labels in first-seen order.

    Order-stable so callers that iterate classes (the density-floor
    loop, the climb's rung choice) behave deterministically."""
    seen = []
    for label in classes:
        if label not in seen:
            seen.append(label)
    return seen


def _class_members(classes, label):
    """Return the axis indices belonging to class ``label``."""
    return [axis for axis in range(3) if classes[axis] == label]


def spacing_spread(counts, recip_mag):
    """Return how uneven the three inter-point spacings are for a
    mesh (PSEUDOCODE 4c.2).

    The spacing along reciprocal axis ``i`` is ``|b_i| / n_i``; the
    spread is ``max - min`` over the three.  A smaller spread is a
    more isotropic mesh, which is what the count selection and the
    climb both drive toward when they choose which class to bump."""
    spacings = [recip_mag[axis] / counts[axis] for axis in range(3)]
    return max(spacings) - min(spacings)


def select_axial_counts(density, recip_mag, recip_cell_volume,
                        classes):
    """Return the most isotropic symmetry-compatible integer mesh
    that meets a density floor (PSEUDOCODE 4c.2; DESIGN 3.7).

    ``density`` is the target volume density D (full-mesh points per
    unit reciprocal volume).  Axes in one class share a count by
    construction, so the result never breaks symmetry compatibility
    (DESIGN 3.8).  A non-positive density is the Gamma sentinel
    (DESIGN 3.6) and resolves to a single point.

    Parameters
    ----------
    density
        The target volume density D.
    recip_mag
        The three reciprocal-axis magnitudes ``|b_i|``.
    recip_cell_volume
        The reciprocal cell volume, in units consistent with
        ``recip_mag`` (so ``product(|b_i|) / recip_cell_volume`` is
        dimensionless-ish and the density floor is comparable).
    classes
        The axis-class labels (from ``axis_classes_for_cell`` /
        ``compute_axis_classes``).
    """
    if density <= 0:
        return [1, 1, 1]

    # Continuous isotropic counts at a common spacing h derived from
    #   the target density: h = (prod|b_i| / (recipCellVolume * D))
    #   ^(1/3).  counts_at_spacing then distributes and rounds it.
    spacing = (recip_mag[0] * recip_mag[1] * recip_mag[2]
               / (recip_cell_volume * density)) ** (1.0 / 3.0)
    counts = counts_at_spacing(spacing, recip_mag, classes)

    # Raise WHOLE classes until the full-mesh product meets the
    #   floor.  Never raise a single axis inside a multi-axis class
    #   -- that would break symmetry compatibility.
    floor = density * recip_cell_volume
    while (counts[0] * counts[1] * counts[2]) < floor:
        best_label = min(
            distinct_classes(classes),
            key=lambda label: spacing_spread(
                bump(counts, classes, label, +1), recip_mag))
        counts = bump(counts, classes, best_label, +1)

    return counts


def counts_at_spacing(spacing, recip_mag, classes):
    """Return the isotropic integer mesh at reciprocal k-spacing
    ``spacing`` -- one count per ``|b_i| / spacing`` on each axis,
    shared per symmetry class and rounded to a positive integer
    (PSEUDOCODE 4c.2, ``countsAtSpacing``).

    This is the spacing-to-mesh core shared by two callers that
    differ only in the spacing they choose and what follows it:
    :func:`select_axial_counts` derives ``spacing`` from a target
    volume density and then raises whole classes until the density
    floor is met, while :func:`crystalline_floor_mesh` passes a
    fixed floor spacing and takes the result as-is.  Single-sourcing
    the distribution here keeps both paths rounding a spacing the
    same way (DESIGN 3.7).

    Parameters
    ----------
    spacing
        The target reciprocal-space spacing ``h`` between adjacent
        k-points along an axis; a smaller value yields a denser mesh.
    recip_mag
        The three reciprocal-axis magnitudes ``|b_i|``.
    classes
        The axis-class labels (from ``axis_classes_for_cell`` /
        ``compute_axis_classes``); axes in one class share a count.
    """
    # Continuous per-axis count x_i = |b_i| / h.
    continuous = [recip_mag[axis] / spacing for axis in range(3)]

    # Force one shared real count per class.  Coupled axes already
    #   have equal |b_i| (hence equal x); the mean guards against
    #   round-off before rounding.
    for label in distinct_classes(classes):
        members = _class_members(classes, label)
        shared = sum(continuous[axis] for axis in members) \
            / len(members)
        for axis in members:
            continuous[axis] = shared

    # Nearest positive integer, per class (already equal within a
    #   class, so the class stays uniform).
    return [max(1, round(continuous[axis])) for axis in range(3)]


def crystalline_floor_mesh(recip_mag, classes, floor_axis_count):
    """Return the crystalline mesh climb's opening-floor rung
    (PSEUDOCODE 4c.2, ``crystallineFloorMesh``; DESIGN 3.12.4).

    The floor is a per-axis CAP.  Set the k-spacing so the densest
    reciprocal axis (the largest ``|b_i|``) gets exactly
    ``floor_axis_count`` points, then sample every other axis to
    that same spacing.  A coarser axis (smaller ``|b_i|``) therefore
    gets fewer points -- never more -- down to a single point.  So a
    cubic cell floors at ``[4,4,4]`` and an anisotropic one at
    ``[4,4,2]``, ``[4,3,2]``, ``[4,1,1]``, and the like, never
    exceeding the cap on any axis.  No density-floor raise follows
    (unlike :func:`select_axial_counts`): the cap is the whole point.

    No crystalline material reaches the k-point accuracy the harvest
    demands on a mesh this coarse, so flooring a cold climb here only
    lifts it out of the unreliable coarse regime the near-metal bail
    (DESIGN 3.12.3) would otherwise have to guard against -- it never
    skips a mesh a real search would have converged on.

    Parameters
    ----------
    recip_mag
        The three reciprocal-axis magnitudes ``|b_i|``.
    classes
        The axis-class labels; axes in one class share a count.
    floor_axis_count
        The per-axis cap -- the count the densest axis receives, and
        the most any axis may carry (the ``crystalline_floor_axis_
        count`` knob, default 4).
    """
    # The spacing that puts exactly floor_axis_count points on the
    #   densest axis; counts_at_spacing scales the others down from
    #   there and never above the cap.
    spacing = max(recip_mag) / floor_axis_count
    return counts_at_spacing(spacing, recip_mag, classes)


# ==================================================================
#  Rung mechanics (DESIGN 3.12.2; PSEUDOCODE 4e.1)
# ==================================================================

def bump(counts, classes, label, step):
    """Return ``counts`` with ``step`` added to every axis in class
    ``label`` (PSEUDOCODE 4e.1).

    Moving a whole class at once keeps its axes equal, so the mesh
    stays symmetry-compatible (DESIGN 3.8).  Does not mutate the
    input."""
    return [count + step if classes[axis] == label else count
            for axis, count in enumerate(counts)]


def climb_one_rung(counts, classes, recip_mag):
    """Return the next distinct mesh up the climb (PSEUDOCODE 4e.1;
    DESIGN 3.12.2).

    One step of the count-selection floor loop: increment the axis
    class whose bump most evens the three inter-point spacings
    (smallest ``spacing_spread``).  Because the class structure
    comes from the point group, this single rule produces the right
    sequence for every crystal system -- cubic in lockstep, a
    hexagonal cell's in-plane pair several steps per c-axis bump, an
    orthorhombic cell one axis at a time -- with no per-material
    table."""
    best_label = min(
        distinct_classes(classes),
        key=lambda label: spacing_spread(
            bump(counts, classes, label, +1), recip_mag))
    return bump(counts, classes, best_label, +1)


def climb_n_rungs(counts, n_rungs, classes, recip_mag):
    """Return the mesh ``n_rungs`` steps up the climb from ``counts``
    (PSEUDOCODE 4e.1; DESIGN 3.12.2, the stride).

    The rung rule applied ``n_rungs`` times: ``n_rungs == 1`` is a
    single ``climb_one_rung`` (the fine climb), and a larger count is
    a *stride* that crosses that many ladder positions for the cost
    of a single calculation at its endpoint.  The bracket phase of
    the mesh climb grows the stride geometrically (1, 2, 4, 8, ...),
    so an unknown convergence distance is bracketed in a logarithmic
    number of computed points rather than one calculation per rung.
    Every intermediate mesh is still a genuine, symmetry-compatible
    rung; a stride merely leaves the ones between its endpoints
    uncomputed until the refine phase asks for one."""
    mesh = counts
    for _ in range(n_rungs):
        mesh = climb_one_rung(mesh, classes, recip_mag)
    return mesh


def descend_one_rung(counts, classes, recip_mag):
    """Return a mesh one rung below ``counts`` on the climb
    (PSEUDOCODE 4e.1; DESIGN 3.12.4).

    A lower mesh that ``climb_one_rung`` steps back up to ``counts``
    from.  A mesh can have more than one such lower neighbour -- a
    hexagonal [4,4,2] is reached both from [4,4,1] (bumping the c
    axis) and from [3,3,2] (bumping the in-plane pair) -- so this
    returns the first in class order.  That guarantees
    ``climb_one_rung(descend_one_rung(counts)) == counts``, but it
    does not promise to undo any particular climb path.  Used to
    seed the climb a rung or more below the predicted mesh (so it
    acquires a lower neighbour) and to lay out the confident mode's
    grid.  Returns ``counts`` unchanged when it is already the
    minimal mesh the cell admits."""
    for label in distinct_classes(classes):
        members = _class_members(classes, label)
        # Cannot take any axis of this class below one point.
        if any(counts[axis] == 1 for axis in members):
            continue
        trial = bump(counts, classes, label, -1)
        if climb_one_rung(trial, classes, recip_mag) == counts:
            return trial
    return counts


# ==================================================================
#  Stopping, seeding, and the dispatch-mode policy
#  (DESIGN 3.12.3-3.12.6; PSEUDOCODE 4e.2 / 4e.4)
#
#  These decide the SHAPE of the climb: when a mesh is high enough
#  that the search must stop (the ceiling), what to run in the very
#  first round, and how the predictor's confidence chooses between
#  a single climbing rung and a small parallel grid.  The energy-
#  based stop test itself (``pick_converged_climb``) lives beside
#  ``per_atom_ev`` in ``guidance_harvest``, single-sourced against
#  the harvest's own convergence rule so the two cannot drift; the
#  round loop that reads those energies and calls ``climb_one_rung``
#  lives in the producer (ARCHITECTURE 9.7).  What stays here is the
#  pure mesh-and-confidence arithmetic those two callers lean on.
# ==================================================================

# The three search shapes (DESIGN 3.12.5).  A confident prediction
#   lays a small fixed grid around the seed and judges it in one
#   round; a cold or moderate one climbs serially -- by default the
#   bracket-refine climb, which strides to bracket the convergence
#   then fills the small bracket, or, when a curator pins the fine
#   shape, the unit-step climb that walks every rung.  All three
#   share the rung rule (4e.1) and the two-sided stop test (4e.2);
#   they differ only in how the ladder is sampled.
PARALLEL_GRID = "parallel_grid"
BRACKET_REFINE = "bracket_refine"
UNIT_STEP = "unit_step"

# The climb shapes a non-confident prediction may take -- the values
#   the curator's `climb_shape` knob (below) chooses between.
CLIMB_SHAPES = (BRACKET_REFINE, UNIT_STEP)


## The confidence-derived shape of one material's climb, produced by
##   resolve_climb_policy and read by initial_meshes (4e.4) and the
##   producer's per-material decision (climb_next, 4e.3):
##     mode          PARALLEL_GRID, BRACKET_REFINE, or UNIT_STEP --
##                   which first round to run and how to sample the
##                   ladder (a small grid, a bracketing stride, or a
##                   single climbing rung)
##     flat_needed   consecutive flat interior rungs the stop test
##                   must see before it accepts convergence (4e.2)
##     grid_width    rungs laid on EACH side of the seed in a
##                   parallel grid (ignored by both climb modes)
##     start_offset  rungs BELOW the seed a climb begins from, so the
##                   first rung gains a lower neighbour (ignored for
##                   a parallel grid)
##     max_stride    the largest geometric stride the bracket phase
##                   may take (ignored by the grid and the unit-step
##                   climb, which never stride, DESIGN 3.12.3)
ClimbPolicy = namedtuple(
    "ClimbPolicy",
    ["mode", "flat_needed", "grid_width", "start_offset",
     "max_stride"])


## The tunable knobs the confidence-to-policy map reads.  Their
##   numeric values are to be fixed by the seed experiment (DESIGN
##   3.12.6); DEFAULT_POLICY_THRESHOLDS carries documented
##   provisional values, and the manifest characterisation block
##   will override them (that config wiring is later work):
##     confidence_high        at or above this predictor confidence
##                            the search is confident (parallel grid)
##     grid_width             rungs each side of the seed when
##                            confident
##     start_offset_moderate  rungs below the seed for a low-but-
##                            trained prediction's climb
##     start_offset_cold      rungs below for an under-trained /
##                            bootstrap climb (starts lower, wider)
##     flat_needed_confident  persistence demanded when confident (1)
##     flat_needed_cold       persistence demanded when cold (2)
##     max_stride             largest geometric stride the bracket
##                            phase may take (caps the bracket a
##                            refine has to fill, DESIGN 3.12.3)
##     climb_shape            which serial shape a non-confident
##                            search takes -- BRACKET_REFINE (the
##                            default) or UNIT_STEP (the fine climb a
##                            curator pins for the most conservative
##                            reading, DESIGN 3.12.5)
##     stride_flatness_multiple
##                            how much looser the bracket phase's
##                            flatness test is than the convergence
##                            threshold (>= 1): the bracket reads a
##                            stride flat within this multiple of the
##                            strict threshold, bracketing a nearly-
##                            settled stride one geometric step sooner
##                            and shaving the top-end overshoot
##                            (DESIGN 3.12.3)
##     metal_gap_threshold
##                            the band gap (eV, > 0) at or below which
##                            a rung reads as gapless, so the climb
##                            calls the material a metal and settles on
##                            a rough floor-level mesh: an absolute gap
##                            read straight from the rung, low enough
##                            that no real insulator crosses it, high
##                            enough to catch a true metal's near-zero
##                            reading (DESIGN 3.12.3 / 3.12.6)
##     crystalline_floor_axis_count
##                            the per-axis CAP on a crystalline climb's
##                            opening mesh (>= 1): the densest
##                            reciprocal axis gets this many points and
##                            every other axis scales DOWN from there,
##                            so the climb never opens in the coarse
##                            regime that would make the metal test
##                            misread a gap.  [4,4,4] on a cubic cell
##                            by default (DESIGN 3.12.4)
PolicyThresholds = namedtuple(
    "PolicyThresholds",
    ["confidence_high", "grid_width", "start_offset_moderate",
     "start_offset_cold", "flat_needed_confident",
     "flat_needed_cold", "max_stride", "climb_shape",
     "stride_flatness_multiple", "metal_gap_threshold",
     "crystalline_floor_axis_count"])


# Provisional defaults (DESIGN 3.12.6): placeholders until the seed
#   experiment tunes them, and the fallback the manifest layer will
#   override.  A confident search lays a +/-1-rung grid and accepts a
#   single flat interior rung; a cold climb starts two rungs low and
#   demands two consecutive flat rungs.  The default non-confident
#   shape is the bracket-refine climb, whose geometric stride grows to
#   at most eight ladder positions (1, 2, 4, 8) so a long bracket is
#   crossed in a handful of computed points.  The bracket phase reads
#   a stride flat within five times the convergence threshold, so a
#   nearly-settled stride is bracketed a geometric step early (the
#   seed experiment found three too tight to catch the [4->8]
#   stride; it was run against a 5e-4 convergence threshold, so the
#   multiple is worth re-checking if that bar moves far).  A rung
#   whose band gap is
#   0.05 eV or less is judged a metal, and the climb settles at once
#   on a rough floor-level mesh rather than chasing a convergence a
#   metal never reaches; 0.05 eV sits above a true metal's near-zero
#   gap and well below any real insulator's.  A crystalline climb
#   opens no coarser than a four-point cap on its densest axis, so the
#   gap the metal test reads always comes from a mesh dense enough to
#   trust and needs no separate coarse-mesh guard (DESIGN 3.12.4).
DEFAULT_POLICY_THRESHOLDS = PolicyThresholds(
    confidence_high=0.75,
    grid_width=1,
    start_offset_moderate=1,
    start_offset_cold=2,
    flat_needed_confident=1,
    flat_needed_cold=2,
    max_stride=8,
    climb_shape=BRACKET_REFINE,
    stride_flatness_multiple=5.0,
    metal_gap_threshold=0.05,
    crystalline_floor_axis_count=4)


# The fixed per-axis backstop the climb never exceeds (DESIGN
#   3.12.3): a provisional ceiling pending the seed experiment, and
#   ahead of the resource-dataspace cost ceiling that will layer on
#   later.  The climb stops at whichever ceiling bites first.
DEFAULT_MAX_COUNT = 20


def at_ceiling(mesh, max_count):
    """Return whether a mesh has reached the per-axis backstop
    (PSEUDOCODE 4e.2; DESIGN 3.12.3).

    The climb stops -- non-converged -- once any single axis count
    reaches ``max_count``.  This fixed backstop guarantees the
    search terminates even for a cell whose energy never quite goes
    flat; the resource dataspace's cost ceiling layers on later, and
    the climb halts at whichever ceiling bites first."""
    return max(mesh) >= max_count


def ceiling_mesh(from_mesh, classes, recip_mag, max_count):
    """Return the first mesh at or above the per-axis ceiling,
    climbing from ``from_mesh`` (PSEUDOCODE 4e.3; DESIGN 3.12.3).

    This is the upper bound of an *up-to-the-ceiling* refine: when
    the bracket phase would step past the ceiling before any stride
    read flat, the search does not give up at the cap -- it fills and
    refines the final interval, from its highest computed endpoint up
    to this mesh, so a convergence a geometric stride jumped over
    just below the cap is still found.  Climbs one rung at a time
    (:func:`climb_one_rung`) until :func:`at_ceiling` first holds, so
    the returned mesh is the lowest ladder position that reaches the
    per-axis backstop."""
    mesh = from_mesh
    while not at_ceiling(mesh, max_count):
        mesh = climb_one_rung(mesh, classes, recip_mag)
    return mesh


def resolve_climb_policy(confidence, under_trained,
                         thresholds=DEFAULT_POLICY_THRESHOLDS):
    """Turn a prediction's confidence into the shape of its climb
    (PSEUDOCODE 4e.4; DESIGN 3.12.4-3.12.6).

    A confident prediction (``confidence`` at or above
    ``thresholds.confidence_high`` and not flagged under-trained)
    warrants a short, tight search: lay a small parallel grid around
    the seed and accept a single flat interior rung.  A weak or
    under-trained prediction warrants a wider one: climb serially,
    beginning below the seed and demanding the flatness persist, so
    one lucky flat step cannot end it early.  The serial shape is the
    curator's ``climb_shape`` choice -- the bracket-refine climb by
    default, or the fine unit-step climb when pinned (DESIGN 3.12.5).
    An under-trained prediction (the bootstrap regime, DESIGN 7.9)
    begins the climb lower still; the producer additionally seeds it
    from the wide-grid floor rather than a predicted density, but
    that choice of seed density is the producer's, not this
    policy's.  ``max_stride`` rides along in every policy so the
    producer's bracket phase reads one bound whatever the mode (the
    grid and the unit-step climb never stride, so they ignore it)."""
    confident = (not under_trained
                 and confidence >= thresholds.confidence_high)
    if confident:
        return ClimbPolicy(
            mode=PARALLEL_GRID,
            flat_needed=thresholds.flat_needed_confident,
            grid_width=thresholds.grid_width,
            start_offset=0,
            max_stride=thresholds.max_stride)

    start_offset = (thresholds.start_offset_cold if under_trained
                    else thresholds.start_offset_moderate)
    return ClimbPolicy(
        mode=thresholds.climb_shape,
        flat_needed=thresholds.flat_needed_cold,
        grid_width=0,
        start_offset=start_offset,
        max_stride=thresholds.max_stride)


def climb_policy_from_manifest(climb_settings):
    """Merge a manifest ``[harvest.kpoint_climb]`` sub-table over the
    provisional defaults (PSEUDOCODE 4e.4; DESIGN 5.7 / 3.12.6).

    Returns ``(thresholds, max_count)``: a ``PolicyThresholds`` the
    confidence-to-mode policy reads (``resolve_climb_policy``) and
    the per-axis ceiling ``at_ceiling`` reads.  Every knob is
    optional -- an omitted one keeps its provisional default
    (``DEFAULT_POLICY_THRESHOLDS`` / ``DEFAULT_MAX_COUNT``, whose
    values are still to be fixed by the seed experiment, 3.12.6) --
    so an empty ``climb_settings`` yields the built-in policy and a
    partial one overrides only the knobs it names.

    ``climb_settings`` is the plain dict the manifest reader parsed
    from ``[harvest.kpoint_climb]``; its keys were already validated
    against the known knob names at load
    (``curation_manifest.KPOINT_CLIMB_KEYS``), so only the merge
    remains here.  The one knob with a restricted value,
    ``climb_shape``, is checked here: a value that is not one of the
    known climb shapes (``CLIMB_SHAPES``) is rejected loudly, so a
    typo like ``"unit-step"`` fails rather than silently falling
    through to a default shape once the producer dispatches on it."""
    shape = climb_settings.get("climb_shape")
    if shape is not None and shape not in CLIMB_SHAPES:
        raise ValueError(
            "kpoint_climb.climb_shape must be one of {0}, got "
            "{1!r}".format(list(CLIMB_SHAPES), shape))
    # stride_flatness_multiple scales the convergence threshold UP, so
    #   it must be >= 1: below 1 would make the bracket test stricter
    #   than the refine, surely a mistake.
    flatness = climb_settings.get("stride_flatness_multiple")
    if flatness is not None and flatness < 1:
        raise ValueError(
            "kpoint_climb.stride_flatness_multiple must be >= 1 (it "
            "scales the convergence threshold up), got "
            "{0!r}".format(flatness))
    # metal_gap_threshold is deliberately NOT range-checked.  It is an
    #   absolute band gap in eV, and every real value is meaningful --
    #   including a negative one, which is the documented way to
    #   disable the metal test for a diagnostic ladder, since no band
    #   gap can be negative (DESIGN 3.12.3 / 3.12.6).  A "> 0" check
    #   here would reject exactly the setting the design tells a
    #   curator to use.
    # The crystalline floor's per-axis cap is a k-point count, so it
    #   too must be at least one point.
    floor_axis = climb_settings.get("crystalline_floor_axis_count")
    if floor_axis is not None and floor_axis < 1:
        raise ValueError(
            "kpoint_climb.crystalline_floor_axis_count must be >= 1 "
            "(a per-axis k-point count), got {0!r}".format(floor_axis))
    threshold_overrides = {
        field: climb_settings[field]
        for field in PolicyThresholds._fields
        if field in climb_settings}
    thresholds = DEFAULT_POLICY_THRESHOLDS._replace(
        **threshold_overrides)
    max_count = climb_settings.get("max_count", DEFAULT_MAX_COUNT)
    return thresholds, max_count


def _distinct_meshes(meshes):
    """Return ``meshes`` with exact duplicates removed and first-
    seen order preserved.  A parallel grid whose seed sits near the
    minimal mesh can descend onto the same floor mesh more than once
    (repeated [1,1,1], say); those collapse to a single rung so the
    grid does not carry a manufactured zero-energy-delta pair into
    the stop test."""
    unique = []
    for mesh in meshes:
        if mesh not in unique:
            unique.append(mesh)
    return unique


def initial_meshes(density, policy, classes, recip_mag,
                   recip_cell_volume, opening_floor=None):
    """Return the mesh or meshes to run in the climb's first round
    (PSEUDOCODE 4e.4; DESIGN 3.12.4-3.12.5).

    ``density`` is the seed density -- the guidance prediction, or
    the wide-grid floor for an under-trained bootstrap (DESIGN 7.9).
    It is converted to a starting mesh by ``select_axial_counts``
    (4c.2), and ``policy`` (from ``resolve_climb_policy``) sets the
    round's shape:

    - ``PARALLEL_GRID``: the seed plus ``policy.grid_width`` rungs on
      each side, laid down together and judged as one grid.  The grid
      is a genuine climb ladder -- ``climb_one_rung`` maps each lower
      rung to the next (4e.1) -- so the two-sided stop test reads
      straight across it.
    - ``BRACKET_REFINE`` or ``UNIT_STEP``: a single mesh
      ``policy.start_offset`` rungs below the seed, so the first rung
      already has room to climb upward and acquire the upper
      neighbour the stop test needs.  Both serial climbs open on this
      one rung; they differ only later, in how the producer chooses
      each next mesh (4e.3).

    ``opening_floor`` is the crystalline climb's floor rung (DESIGN
    3.12.4), or ``None`` for a non-crystalline solid.  When present,
    a serial climb opens no lower than it: the opening rung becomes
    the higher (by full-mesh point count) of the seed-derived rung
    and the floor, so a cold bootstrap that would open in the coarse
    regime is lifted up to the floor, while a warm seed already above
    it is untouched.  It never applies to the confident grid, which
    is seeded above the floor by any real prediction.

    Returns a list of axial-count meshes in ascending order, with any
    duplicate floor meshes collapsed (``_distinct_meshes``)."""
    seed = select_axial_counts(density, recip_mag,
                               recip_cell_volume, classes)

    if policy.mode == PARALLEL_GRID:
        meshes = [seed]
        lower = seed
        upper = seed
        for _ in range(policy.grid_width):
            lower = descend_one_rung(lower, classes, recip_mag)
            upper = climb_one_rung(upper, classes, recip_mag)
            meshes = [lower] + meshes + [upper]
        return _distinct_meshes(meshes)

    start = seed
    for _ in range(policy.start_offset):
        start = descend_one_rung(start, classes, recip_mag)
    # Crystalline floor (DESIGN 3.12.4): open no lower than the floor
    #   rung, comparing by full-mesh point count so a warm seed above
    #   it wins and a cold bootstrap below it is lifted up.
    if (opening_floor is not None
            and _floor_point_count(opening_floor)
            > _floor_point_count(start)):
        start = list(opening_floor)
    return [start]


def _floor_point_count(mesh):
    """The full-mesh k-point count of an axial-count mesh -- the
    product of its three counts.  Used to compare a seed-derived
    opening rung against the crystalline floor (DESIGN 3.12.4)."""
    return mesh[0] * mesh[1] * mesh[2]


# ==================================================================
#  Bracket-refine mesh helpers (DESIGN 3.12.3; PSEUDOCODE 4e.3 / 4e.6)
#
#  The bracket-refine climb strides to bracket the convergence, then
#  FILLS the small bracket and re-judges the now-consecutive block.
#  These three helpers are the mesh arithmetic that filling and
#  recording lean on; they operate on "rungs" -- a rung being any
#  object that exposes a ``.mesh`` axial-count vector (the producer's
#  ``Rung(mesh, energy, gap)``), so this module stays free of the Rung
#  type itself and dips into the ladder only through the one attribute
#  it needs.  The bracket-refine STATE MACHINE that calls them reads
#  energies (the stride and stop tests), so by the split this module
#  is built on -- pure mesh arithmetic here, the energy-reading loop
#  in the producer (ARCHITECTURE 9.7) -- it lives in the producer
#  (``build_initial_potentials.py``), beside ``climb_action``, not
#  here.
# ==================================================================

def rung_at(rungs, mesh):
    """Return the already-computed rung whose mesh equals ``mesh``
    (PSEUDOCODE 4e.3).

    A bracket endpoint is always already computed by the time its
    stride is tested for flatness, so the lookup is expected to
    succeed; a missing mesh signals a search-state bug (a stride
    tested before its endpoint landed) and is raised loudly rather
    than passed on as a silent ``None``.  ``rungs`` is the material's
    computed ladder; each entry exposes a ``.mesh`` count vector."""
    for rung in rungs:
        if rung.mesh == mesh:
            return rung
    raise ValueError(
        "no computed rung at mesh {0!r}; the bracket search asked "
        "for a stride endpoint that has not been run".format(mesh))


def next_fill_mesh(rungs, lo_mesh, hi_mesh, classes, recip_mag):
    """Return the lowest ladder position in ``[lo_mesh, hi_mesh]`` not
    yet computed, or ``None`` when the interval is fully filled
    (PSEUDOCODE 4e.3; DESIGN 3.12.3, the fill).

    The refine phase fills its bracket one ladder position at a time,
    lowest first, so the two-sided stop test can run over a
    consecutive block.  Walking ``climb_one_rung`` from ``lo_mesh``
    visits every rung of the bracket in order; the first one absent
    from ``rungs`` is the next mesh to run, and reaching ``hi_mesh``
    with nothing missing means the bracket is complete.  ``rungs``
    exposes ``.mesh`` count vectors; the comparison is on the vectors
    themselves, which are the exact meshes the climb lands on."""
    computed = [rung.mesh for rung in rungs]
    mesh = lo_mesh
    while True:
        if mesh not in computed:
            return mesh
        if mesh == hi_mesh:
            return None
        mesh = climb_one_rung(mesh, classes, recip_mag)


def consecutive_block(rungs, rung, classes, recip_mag):
    """Return the maximal run of ``rungs`` that are consecutive ladder
    positions and contains ``rung`` (PSEUDOCODE 4e.6; DESIGN 3.12.3).

    The flatness trace a converged material carries -- the ladder the
    harvest re-judges -- must be *consecutive* meshes, because the
    two-sided test compares immediate neighbours.  A bracket-refine
    climb's ladder also holds the SPARSE stride endpoints below the
    bracket (search scaffolding), so recording the whole ladder could
    let the two-sided test read a false early convergence across a
    gap.  This walks down and then up from ``rung`` while the
    immediate neighbour on the ladder is present, dropping the sparse
    endpoints and returning only the filled consecutive block.

    ``climb_one_rung(descend_one_rung(m)) == m`` makes
    :func:`descend_one_rung` the exact one-below step, so the downward
    walk lands on the same meshes an upward climb would.  For a
    unit-step climb or a parallel grid every rung is already
    consecutive, so the block is the whole ladder.  ``rungs`` and
    ``rung`` expose ``.mesh`` count vectors."""
    by_mesh = {tuple(one.mesh): one for one in rungs}
    block = [rung]

    # Walk DOWN from `rung` while each one-below neighbour is present.
    #   descend_one_rung returns its input unchanged at the minimal
    #   mesh, which the equality guard treats as the bottom.
    mesh = rung.mesh
    while True:
        below = descend_one_rung(mesh, classes, recip_mag)
        if below == mesh or tuple(below) not in by_mesh:
            break
        block.insert(0, by_mesh[tuple(below)])
        mesh = below

    # Walk UP from `rung` while each one-above neighbour is present.
    mesh = rung.mesh
    while True:
        above = climb_one_rung(mesh, classes, recip_mag)
        if tuple(above) not in by_mesh:
            break
        block.append(by_mesh[tuple(above)])
        mesh = above

    return block
