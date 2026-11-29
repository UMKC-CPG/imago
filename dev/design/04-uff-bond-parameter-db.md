## 4. UFF Bond Parameter Database

### 4.1 Motivation

The current `bonds.dat` enumerates specific element pairs
with hand-tuned force constants and rest bond lengths.  It
covers only six elements (H, B, C, N, O, Si) across 14 bond
types.  Every force constant is a uniform 5000.0 kcal/mol/A^2
-- roughly 15 times stiffer than physically realistic values
for typical covalent bonds.  Expanding coverage to 36 or more
elements in the pair-listing format is impractical: 36
elements yield up to 666 unique pairs, and 54 elements
yield 1,485.

A scalable alternative stores per-element parameters and
computes the equilibrium bond length and harmonic force
constant for any pair on the fly, using the Universal Force
Field (UFF) formulas (Rappe et al. 1992).  The new file is
named `bond_parameters.dat` to distinguish it from the legacy
`bonds.dat` format.

### 4.2 UFF Bond Stretching Model

The UFF describes bond stretching with a harmonic potential:

  E = K_ij * (r - r_ij)^2

where K_ij is the force constant (kcal/mol/A^2) and r_ij
is the equilibrium bond length (Angstroms).  The LAMMPS
`bond_style harmonic` uses this same convention: the K
parameter absorbs the factor of 1/2 that appears in the
physics textbook form E = (1/2) k x^2.

For any element pair (i, j), UFF defines:

**Equilibrium bond length:**

  r_ij = r_i + r_j - r_EN

  r_EN = r_i * r_j * (sqrt(chi_i) - sqrt(chi_j))^2
         / (chi_i * r_i + chi_j * r_j)

where r_i and r_j are single-bond covalent radii
(Angstroms) and r_EN is an electronegativity correction
that shortens bonds between elements of unequal
electronegativity.  For homonuclear bonds (same element),
chi_i = chi_j so r_EN = 0 and the equilibrium length
reduces to r_ij = 2 * r_i.

**Force constant (LAMMPS harmonic convention):**

  K_ij = 332.06 * Zstar_i * Zstar_j / r_ij^3

The prefactor 332.06 = 664.12 / 2 absorbs the 1/2 that
converts from the UFF convention E = (1/2) k (r-r0)^2 to
the LAMMPS convention E = K (r-r0)^2.  Zstar_i and Zstar_j
are the UFF effective charges (dimensionless).  The 664.12
constant carries units of kcal*A/mol and encodes the
fundamental relationship between bond stiffness, effective
nuclear charges, and bond length.

Each element requires only three tabulated parameters:

  Parameter  Meaning                       Units
  --------------------------------------------------
  r_i        Single-bond covalent radius   Angstroms
  Zstar_i    Effective charge              (none)
  chi_i      GMP electronegativity         eV

The formula is symmetric in i and j, so the computed values
are independent of element ordering.  However, the calling
code continues to enforce the Z_1 <= Z_2 convention used
throughout the codebase (bond analysis output, tag
construction, pair matching).  The `get_bond_params` method
accepts Z arguments in any order but the callers in
`create_lammps_files` canonicalize to Z_1 <= Z_2 before
constructing bond tags, exactly as the current code does.

**Validation against established force fields.**  UFF-derived
values agree with AMBER within 10-20 %, which is typical
inter-force-field variation for single bonds:

  Bond   UFF K       UFF r0   AMBER K     AMBER r0
         (kcal/      (A)      (kcal/      (A)
         mol/A^2)             mol/A^2)
  ----------------------------------------------------
  C-H    ~331        1.11     ~340        1.09
  C-C    ~350        1.51     ~310        1.53
  C-N    ~360        1.44     ~337        1.47
  O-H    ~540        0.98     ~553        0.96
  Si-O   ~285        1.63     --          1.61

### 4.3 Element Coverage

The UFF provides parameters for every element from Z = 1
through Z = 103.  The initial database covers Z = 1 through
Z = 54 (hydrogen through xenon), spanning:

- All main-group elements through the 5th period
- All 3d transition metals (Sc through Zn)
- All 4d transition metals (Y through Cd)
- Halogens, chalcogens, and pnictogens
- Noble gases (He, Ne, Ar, Kr, Xe)

Noble gases are included for table completeness.  Their very
small effective charges yield negligible force constants, so
they will not produce meaningful bonds in practice.

**Contiguity requirement.**  The table must contain every
element from Z = 1 through `NUM_UFF_ELEMENTS` with no gaps.
The validation check in `get_bond_params` tests
`z > num_uff_elements`, so a gap would leave an uninitialized
slot that could silently produce wrong results.  Extension
beyond Z = 54 requires appending rows for every Z up to the
new maximum -- no code changes are needed.

### 4.4 New bond_parameters.dat File Format

The new file `bond_parameters.dat` replaces `bonds.dat`.  Its
format changes from pair-enumeration to a per-element parameter
table.  Comment lines (beginning with `#`) are permitted and
skipped by the reader.  The tagged-section structure is
preserved for consistency with other Imago data files:

```
# UFF bond stretching parameters.
#
# Source: Rappe, A. K.; Casewit, C. J.; Colwell, K. S.;
#   Goddard, W. A., III; Skiff, W. M.
#   J. Am. Chem. Soc. 1992, 114, 10024-10035.
#   DOI: 10.1021/ja00051a040
#
# For any element pair (i, j):
#   r_ij = r_i + r_j - r_EN
#   r_EN = r_i r_j (sqrt(chi_i) - sqrt(chi_j))^2
#          / (chi_i r_i + chi_j r_j)
#   K_ij = 332.06 Zstar_i Zstar_j / r_ij^3
#          (kcal/mol/A^2, LAMMPS harmonic convention)
NUM_UFF_ELEMENTS
54
UFF_BOND_PARAMS
#  Z    r_i     Zstar_i  chi_i    Element
   1   0.3540  0.7120   4.5280  # H
   2   0.8490  0.0980   9.6600  # He
   3   1.3360  1.0260   3.0060  # Li
  ...
  54   ...                       # Xe
```

Each data line provides: the atomic number Z, the covalent
radius r_i (Angstroms), the effective charge Zstar_i, and the
GMP electronegativity chi_i (eV).  The element comment at the
end of each line is optional but aids readability.

**Reader semantics.**  The Z column on each row is used as
the array index: the reader stores the parameters at
position Z in the arrays, not at the sequential row number.
This makes the file order-independent and robust against
accidental reordering.  If a Z value appears that is outside
the range 1..`NUM_UFF_ELEMENTS`, the reader exits with an
error.

### 4.5 Bond Scale Factor

A new parameter `bond_parameter_scale` provides a global
multiplier for all bond force constants.  The default value
(1.0) is hardcoded in `Condense.__init__` and can be
overridden by a `bond_parameter_scale` keyword in the
condense.in input file (read by `parse_input_file()`):

  bond_parameter_scale 0.9

Force-field parameters are deliberately kept out of
`condenserc.py` and `ScriptSettings` to avoid cluttering
the CLI with rarely-touched calibration knobs.  See 4.8.8
item 5 for the broader rationale and for the parallel
treatment of the angle parameters.

The value is dimensionless and multiplies every computed K_ij
before writing the LAMMPS Bond Coeffs section.  Values below
1.0 loosen all bonds; values above 1.0 stiffen them.

Only K_ij is scaled -- the equilibrium bond length r_ij is
left unchanged.  This lets the user tune overall bond rigidity
while preserving the equilibrium geometry of the system.  The
motivation is that UFF force constants are approximate by
nature (10-20 % inter-force-field variation is typical), so a
global rescaling provides a simple empirical knob for tuning
the dynamic behavior of the condensation simulation without
modifying the underlying database.

### 4.6 Impact on condense.py

The `BondData` class is restructured:

1. **Reading.**  `init_bond_data()` reads the per-element
   parameter table (r_i, Zstar_i, chi_i) and stores it in
   arrays indexed by atomic number Z.  This replaces the
   pair-enumerated `hooke_bond_coeffs` list.

2. **Querying.**  A new method `get_bond_params(z1, z2)`
   computes and returns (K_ij, r_ij) for any element pair
   using the UFF formulas from section 4.2.  Argument order
   does not matter (the formula is symmetric).

3. **Bond lookup in create_lammps_files.**  The existing
   linear scan over `hooke_bond_coeffs` is replaced by a
   single call to `get_bond_params(z1, z2)` -- O(1) per
   lookup instead of O(n).

4. **Bond lookup in normalize_types.**  The same linear
   scan appears a second time in `normalize_types()`,
   where unique bond types are matched to coefficients
   for rewriting LAMMPS files with unified type indices.
   This scan is replaced by `get_bond_params(z1, z2)` in
   exactly the same way as item 3.

5. **Scale factor plumbing.**  The default value of
   `bond_parameter_scale` (1.0) is defined in
   `condenserc.py` and loaded by `assign_rc_defaults()`.
   It can then be overridden by the `bond_parameter_scale`
   keyword in condense.in (read by `parse_input_file()`).
   The multiplier is applied to K_ij in **both** output
   paths: `create_lammps_files` (initial LAMMPS data file)
   and `normalize_types` (rewritten LAMMPS data file with
   unified type indices).  Both paths must produce the
   same scaled force constants.

6. **Error handling.**  If either Z exceeds the range of
   the parameter table, print the element symbol and Z
   number and exit with a clear message directing the user
   to extend the bond_parameters.dat table.

### 4.7 Backward Compatibility

The new `bond_parameters.dat` is not readable by the Perl
`BondData.pm` module, which expects the old `bonds.dat`
pair-listing format.  Since `condense.py` is the active
development path and `BondData.pm` belongs to the deprecated
Perl toolchain, this is accepted.  Users who still need the
Perl `condense` script can retain a local copy of the old
`bonds.dat` file.

**Build system.**  `src/data/CMakeLists.txt` must be updated
to install `bond_parameters.dat` instead of `bonds.dat` in
the DATABASES list.  The old `bonds.dat` is removed from the
install set.

### 4.8 Geometry-Derived Angle Parameters

#### 4.8.1 Motivation

The old `angles.dat` file listed 56 explicit triplet entries
covering only seven elements (H, B, C, N, O, Si).  Every
entry used a uniform spring constant k = 500.0 kcal/mol/rad^2
regardless of the element triplet.  Adding a new element
required manually enumerating every triplet and rest angle
it participates in -- an unsustainable maintenance burden and
a frequent source of "Cannot find angle in the database"
failures when the system contains elements outside the seven.

Section 4.8 of the previous design (preserved below in
section 4.8.2) analyzed why the per-element UFF strategy
that worked for bonds does not transfer directly to angles:
the same element triplet can have multiple physically
distinct rest angles (e.g., C-C-C at 60, 109.5, 120, and
180 degrees), and the UFF angle potential is a cosine
Fourier series rather than a simple harmonic.

The key insight is that the Imago bond analysis already
computes the actual bond angles for every atom in every
molecule.  These observed angles encode the real electronic
structure -- hybridization, strain, ring membership, and
neighbor effects -- for the specific system at hand.  They
are more accurate than any generic lookup table, and they
are already available at runtime.  The design below uses
these angles directly as equilibrium values, eliminating
the need for an external angle database entirely.

#### 4.8.2 Prior Analysis (retained for reference)

**Why per-element UFF does not transfer directly to angles.**

1. **Multiple rest angles per triplet.**  The same element
   triplet (e.g., C-C-C) appears in angles.dat with several
   distinct equilibrium angles (60 deg for cyclopropane,
   108 deg for cyclopentane, 180 deg for linear chains).
   A per-element UFF lookup gives one natural angle per
   vertex atom type (e.g., C_3 = 109.47 deg), which cannot
   distinguish these chemical environments.

2. **UFF angle potential form mismatch.**  The UFF angle
   bending potential is a cosine Fourier series (Rappe
   eq. 8), not a simple harmonic.  LAMMPS `angle_style
   harmonic` uses E = K (theta - theta_0)^2.  Adopting
   UFF angle parameters would require either approximating
   the cosine form as harmonic near theta_0 or switching
   to a different LAMMPS angle style -- both are significant
   changes beyond the data file.

3. **Complex force constant formula.**  The UFF angle force
   constant K_IJK (Rappe eq. 13) depends on the bond lengths
   of both arms (r_IJ and r_JK), all three effective charges,
   and the vertex atom's natural angle.  This is considerably
   more involved than the clean two-element bond formula
   K_ij = 332.06 * Zstar_i * Zstar_j / r_ij^3.

The geometry-derived approach (sections 4.8.3-4.8.9) resolves
all three issues: it uses observed angles (solving 1), feeds
them into a LAMMPS harmonic potential (avoiding 2), and uses
a simplified force constant formula based on bond stiffnesses
already computed by `get_bond_params()` (simplifying 3).

#### 4.8.3 Approach: Cluster Observed Angles by Triplet

For each molecule in the system, the Imago bond analysis
(via `bond_analysis.py`) already computes every bond angle.
The `create_lammps_files` method already iterates over these
angles and constructs triplet tags of the form
(Z_end1, Z_vertex, Z_end2).  Currently it searches
`angles.dat` for a matching entry.  The new approach replaces
that database lookup with the following procedure:

1. **Collect.**  For each angle instance, extract the
   full triplet (Z1, Zv, Z2) with Z1 <= Z2, and the
   observed angle theta_obs.

2. **Cluster by triplet.**  Group all angle instances
   that share the same (Z1, Zv, Z2) triplet.  Within
   each triplet group, sort the observed angles and
   greedy-merge values into a cluster while two
   conditions hold: (a) the candidate is within +/-
   `angle_cluster_tolerance` degrees of the running
   mean, and (b) the resulting cluster span (max - min)
   remains within `2 * angle_cluster_tolerance`.  The
   spread cap prevents a long chain of closely-spaced
   observations from silently sweeping values from
   opposite ends of a wide distribution into a single
   cluster.  When either condition fails, the current
   cluster is finalized and a new one begins at the
   candidate.  The cluster's rest angle theta_0 is the
   mean of its members.  The same spread cap is applied
   when `normalize_types()` re-clusters across sources
   (see 4.8.8 item 4a), so local and cross-source
   clustering use consistent semantics.

3. **Assign types.**  Each cluster becomes one LAMMPS
   angle type.  Every angle instance is assigned to the
   cluster whose mean it contributed to.

**Example.**  Suppose carbon vertex atoms yield observed
angles of 108.3, 109.1, 109.8, 120.2, 119.7, and 60.1
degrees, all for the C-C-C triplet, with
`angle_cluster_tolerance = 5.0`:

- Cluster 1: {60.1} -> theta_0 = 60.1 (ring)
- Cluster 2: {108.3, 109.1, 109.8} -> theta_0 = 109.1 (sp3)
- Cluster 3: {119.7, 120.2} -> theta_0 = 120.0 (sp2)

This produces three angle types instead of six individual
entries.

#### 4.8.4 Force Constant Formula

The angular spring constant K is computed from the UFF
per-element parameters already stored in
`bond_parameters.dat` (section 4.4).  The formula uses
the bond stiffnesses of the two arms:

  K_angle = C_angle * sqrt(K_bond_IJ * K_bond_JK)

where K_bond_IJ is the UFF harmonic bond force constant
for the (Z1, Zv) pair and K_bond_JK is for the (Zv, Z2)
pair, both obtained from `get_bond_params()`.  The
geometric mean captures the essential physics: stiffer
bonds produce stiffer angles.  The calibration constant
C_angle is dimensionless and converts bond stiffness
(kcal/mol/A^2) into an angular stiffness scale
(kcal/mol/rad^2).

Unlike the UFF bond constant (332.06, well-established
from the Rappe paper), C_angle is a project-specific
heuristic with no published source (see Provenance below).
It is therefore exposed as a user-tunable keyword in
condense.in:

  angle_stiffness_coeff 0.15

The default value (0.15) is defined in `condenserc.py`.
Together with `angle_parameter_scale` (section 4.8.5),
the user has two complementary controls:
`angle_stiffness_coeff` sets the base conversion from
bond stiffness to angle stiffness, while
`angle_parameter_scale` applies a uniform global
multiplier on top.  The final force constant written to
LAMMPS is:

  K_final = angle_stiffness_coeff
            * sqrt(K_bond_IJ * K_bond_JK)
            * angle_parameter_scale

**Provenance.**  This formula is a project-specific
heuristic, not drawn from a published force field.  The
full UFF angle bending force constant K_IJK (Rappe et al.
eq. 13) depends on the bond lengths of both arms, all
three effective charges, the equilibrium angle, and uses
a cosine Fourier expansion rather than a harmonic
potential.  Adopting the full UFF angle treatment would
require either switching LAMMPS to a cosine angle style
or performing a non-trivial harmonic approximation of the
Fourier series near each equilibrium angle.  The geometric
mean heuristic sidesteps both issues by staying within
the LAMMPS `angle_style harmonic` framework (Thompson et
al. 2022; E = K (theta - theta_0)^2) while still
producing element-dependent K values that track the
underlying bond stiffnesses.

**Calibration.**  Published harmonic angle force constants
for small organic molecules typically fall in the range
30-100 kcal/mol/rad^2.  For reference, the AMBER ff94
force field (Cornell et al. 1995) assigns C-C-C angles
K ~ 40 kcal/mol/rad^2 and H-C-H angles K ~ 35
kcal/mol/rad^2; the OPLS-AA force field (Jorgensen et al.
1996) gives similar values.  These are considerably softer
than the uniform k = 500 used in the old `angles.dat`.

Typical UFF bond force constants from `get_bond_params()`
are 200-700 kcal/mol/A^2.  For a C-C-C angle, both arms
give K_bond ~ 470 kcal/mol/A^2, so sqrt(470 * 470) = 470.
The default `angle_stiffness_coeff` of 0.15 yields
K_angle ~ 70 kcal/mol/rad^2, which is within the range
of published values.  Users should calibrate this value
against a known system (e.g., a small organic molecule
with published force field parameters).

**Note on the uniform k = 500 in the old database.**  The
old `angles.dat` used k = 500 for every entry.  This is
extremely stiff -- roughly 5-10x typical literature values.
It is not physically motivated; it appears to have been
chosen as a "rigid enough" default.  The computed K values
from the formula above will be significantly softer and
more physically realistic.  If the user needs the old
stiff behavior, `angle_parameter_scale` can be set to a
large value (e.g., 5.0-7.0).

#### 4.8.5 Angle Scale Factor

A new parameter `angle_parameter_scale` provides a global
multiplier for all computed angle force constants, following
the same pattern as `bond_parameter_scale` (section 4.5).
The default value (1.0) is hardcoded in `Condense.__init__`
and can be overridden by a keyword in condense.in (read by
`parse_input_file()`):

  angle_parameter_scale 0.8

The value is dimensionless and multiplies every computed
K_angle before writing the LAMMPS Angle Coeffs section.
Values below 1.0 loosen all angular springs; values above
1.0 stiffen them.  Only K_angle is scaled -- the rest angle
theta_0 is left unchanged.

#### 4.8.6 Angle Cluster Tolerance

A new parameter `angle_cluster_tolerance` controls how
aggressively observed angles are merged into shared types.
The default value (5.0 degrees) is hardcoded in
`Condense.__init__` and can be overridden in condense.in
(read by `parse_input_file()`):

  angle_cluster_tolerance 3.0

**Scope.**  This parameter and the clustering algorithm
described below apply only to condense.py's two call
sites -- local clustering in `create_lammps_files()` and
cross-source re-clustering in `normalize_types()`.  The
template producer `make_reactions.py` uses a fixed
tolerance of 0.0 (identity-only merge) regardless of
this parameter's value, which is what makes reaction
templates reusable across any condense.py simulation;
see section 4.8.10 for the full rationale.

**Clustering algorithm.**  Within each (Z1, Zv, Z2)
triplet group, the observed angles are sorted in
ascending order and then merged greedily: the first angle
starts a new cluster; each subsequent angle is added to
the current cluster if it falls within
`angle_cluster_tolerance` of the cluster's running mean,
otherwise it starts a new cluster.  This greedy approach
is simple, deterministic, and keeps the type count low.

Note that a chain of angles spaced just under the
tolerance apart (e.g., 105, 108, 111, 114 with a 5-degree
tolerance) will merge into one cluster because each new
member is compared to the running mean, not to the first
member.  This is the intended behavior: it favors fewer,
broader clusters, which reduces the angle type count and
lowers the risk of bond/react type-mismatch failures.

**Interaction with bond/react type count.**  LAMMPS
bond/react requires that the atom, bond, and angle types
in the pre- and post-reaction templates match the types
in the main data file.  Every distinct angle type in the
system increases the combinatorial space that must be
consistent across all files.  A larger tolerance produces
fewer, coarser angle types, which reduces the risk of
type-mismatch failures in bond/react.  A smaller tolerance
preserves finer geometric detail but creates more types.

The default of 5.0 degrees is a practical compromise.
For systems with many distinct molecular species or
complex reaction networks, increasing the tolerance to
8-10 degrees may be necessary to keep the type count
manageable.

#### 4.8.7 Look-Ahead Angles for Bond/React Products (deferred)

**The problem.**  The clustering procedure in section 4.8.3
discovers angle types from the initial molecular geometries.
But LAMMPS bond/react creates new bonds between molecules,
and those new bonds produce new angles that did not exist
in any isolated molecule.

Consider B12H12 and CH4.  In the isolated molecules, no
C-B bond exists, so no C-B-H or C-B-B angle is ever
observed.  After bond/react fires and creates a C-B bond,
the post-reaction template would need angle types for
every triplet that includes the new bond.  If those types
are not present in the LAMMPS data file's Angle Coeffs
section, bond/react would fail.

**Current state of the code.**  The Perl `makeReactions`
script (and its Python port `make_reactions.py`) adds one
new *bond* between the trigger atoms in the post-reaction
template but does **not** add any new *angles*.  The Perl
source (lines 2508-2513) states this explicitly:

  "In the future it might be necessary to *add* bond
   angles through the bonding atoms (after the S are
   removed), but presently we do not do that.  (Hence
   the bonded molecules may be too floppy.)"

A commented-out `addBondAngle` subroutine (Perl lines
2990-3141) shows that an attempt was started: it computes
angles via the law of cosines from post-reaction
coordinates, builds angle tags, and registers new angle
types.  But the subroutine was never activated.

Because the post-reaction templates do not currently
contain any new angles, there are no novel angle types
for condense.py to "look ahead" to.  The look-ahead
mechanism in condense.py and the angle-creation logic
in makeReactions are two halves of the same problem.

**Empirical confirmation (2026-04-25, 60-mol B12H12 run).**
Inspection of a representative `make_reactions.py`-generated
postRxn template (`postRxn.b12h12_1_b-1_b12h12_1_b-1.data`)
makes the floppy-joint behavior precise.  preRxn carries 240
angles, postRxn carries 230 -- a net deficit of exactly ten.
The bond count changes correctly (62 -> 61: minus two B-H
bonds for the deleted hydrogens, plus one new B-B bond), but
the angle count is wrong by ten.

The ten missing angles decompose symmetrically.  Around the
side-1 initiator (template atom 1), preRxn has 15 angles
centred on it: ten B-B-B angles among the five B neighbours
{2,3,4,5,6} and five H-B-B angles using the H atom (atom 12)
to be deleted.  postRxn keeps the ten B-B-B angles and drops
the five H-B-B angles -- correct as far as it goes, since
atom 12 no longer exists.  But the five new B-B-B angles
that the new bond 1-18 should produce (`18-1-2`, `18-1-3`,
`18-1-4`, `18-1-5`, `18-1-6`) are simply absent.  The
identical pattern holds on side 2: five missing angles
`1-18-19` through `1-18-23` involving the new bond on the
atom-18 end.  Five plus five equals the observed deficit.

**Physical consequence.**  The new B-B bond carries only a
bond-stretch potential; the angle term contributes nothing
along the new bond axis.  As a result the two cages can
rotate freely about the new B-B bond axis with no restoring
torque, and the bond axis itself can swing relative to the
local cage symmetry without any angular penalty.  In a single
isolated dimer this is already a structural inaccuracy, but
in a chain of N inter-cage reactions the deficit grows
linearly: each joint contributes ten missing angle terms, so
an N-mer chain has 10N unconstrained angular degrees of
freedom at its joints.  This becomes more serious than the
isolated-dimer case once chains are long enough to coil back
on themselves, because unrestricted joint rotation lets
chains reach geometries that the bond/angle topology would
otherwise forbid -- and once the bond/react fix accepts a
reaction, the resulting topology persists for the rest of
the run.

**Phased approach.**  This work is split into two steps
to keep each change testable:

1. **Step 1 (this design, sections 4.8.3-4.8.6 and
   4.8.8):**  Replace the angles.dat database with
   geometry-derived clustering and computed force
   constants.  The system works for all intra-molecular
   angles that already exist in the pre- and post-
   reaction templates.  Post-reaction bonding sites
   remain "floppy" (same as today) because no new
   angles are created by makeReactions.

2. **Step 2 (future work):**  Activate angle creation in
   `make_reactions.py` (porting and completing the
   commented-out Perl subroutine).  Once post-reaction
   templates carry the new angles, condense.py's
   `normalize_types()` will automatically pick them up
   during its template-scanning pass.  The rest angle
   theta_0 can be computed from the post-reaction atom
   coordinates (law of cosines, as the Perl prototype
   does), and K_angle can be computed from the same
   formula (section 4.8.4).  The clustering tolerance
   should be applied when deciding whether a novel
   post-reaction angle merges with an existing type or
   creates a new one.

Step 2 will also need to address whether new *bond* types
(not just angles) can appear in post-reaction templates.
The bond case is simpler because `get_bond_params()` can
always compute K and r0 for any element pair, but the
type must still be registered in the unified type list.

  >> DESIGN QUESTION D5a (deferred to step 2): When
  >> post-reaction angles are added to the templates,
  >> should novel angles always be added as distinct
  >> types to ensure the post-reaction geometry is
  >> exactly preserved, or should they be merged into
  >> the existing cluster list if they fall within
  >> `angle_cluster_tolerance` of an existing type?
  >> Merging keeps the type count down (reducing
  >> bond/react fragility), but exact preservation may
  >> matter for the product geometry.

#### 4.8.8 Impact on condense.py (step 1)

The `AngleData` class is eliminated.  No external data
file is read for angles.  The changes are:

1. **AngleData class: remove.**  The class and its
   `init_angle_data()` method are deleted from every
   source file that currently carries them -- both the
   copy in `condense.py` and the duplicated copy in
   `make_reactions.py` (lines ~113-193) along with its
   `self.angle_data` instantiation (line ~568).  All
   references to `self.angle_data` and
   `ad.hooke_angle_coeffs` are removed from
   `create_lammps_files()`, `normalize_types()`, and
   `make_reactions.py`'s template-emission path (the
   hooke_angle_coeffs scan near line 2518).

2. **Clustering step: add (shared helper).**  A new
   helper routine implements the cluster-by-triplet
   algorithm from section 4.8.3.  Input: the list of
   all angle instances with their (Z1, Zv, Z2,
   theta_obs) tuples from one producer's scope.
   Output: a list of local angle types, each with
   (Z1, Zv, Z2, theta_0) and an observation count,
   plus a mapping from each instance to its local
   type index.  This helper is shared by both
   producers -- `create_lammps_files()` in
   condense.py and the template-emission path in
   `make_reactions.py` -- so that local clustering
   semantics are byte-identical across sources.  The
   cross-source unification described in item 4 then
   operates on the per-source outputs.

3. **Force constant computation: add (condense.py
   only).**  For each angle type in the lammps.dat
   produced by `create_lammps_files()`, compute K_angle
   using the formula from section 4.8.4, calling
   `get_bond_params()` for the two arm bond stiffnesses.
   Apply `angle_stiffness_coeff` and
   `angle_parameter_scale` (both factor into the
   K_angle formula).  `normalize_types()` recomputes the
   same K values in item 4b, which is safe because
   K_angle depends only on the triplet and not on
   theta_0.

   The template producer `make_reactions.py` does **not**
   compute K_angle locally.  Reaction template files
   (pre-, post-, and map-) carry only connectivity,
   per-atom angle entries, and the tag tail
   "{theta_0_local} {t}" -- no K value is ever written
   into a template.  Since `normalize_types()` in item
   4b recomputes K authoritatively from the triplet
   for every final cluster, a redundant producer-side K
   in `make_reactions.py` would be neither written nor
   consumed.  Skipping it keeps `make_reactions.py`
   independent of `BondData` and avoids plumbing
   `angle_stiffness_coeff` and `angle_parameter_scale`
   into a script that never writes their effect to disk.
   See section 4.8.10 for the full rationale -- the
   same decision is what makes reaction templates
   reusable across any condense.py simulation.

4. **normalize_types(): cross-source unification.**
   `normalize_types()` is the authoritative
   cross-source clusterer for angle types, not a
   passive consumer of producer-emitted theta_0
   values.  Each producer (`create_lammps_files()`
   and `make_reactions.py`) locally clusters its
   own observations and emits one type per local
   cluster, with the cluster-mean theta_0 carried
   in the tag tail "{theta_0_local} {t}".  Because
   the two producers see different observation
   populations of the same physical angle, their
   local theta_0 for a chemically identical triplet
   can differ by a few tenths of a degree.  A plain
   string comparison on the tag tail would split
   such cases into distinct types and break
   bond/react type-ID matching across lammps.dat
   and the reaction templates.  `normalize_types()`
   absorbs this drift in four steps:

   a. **Cross-source clustering.**  Collect every
      angle type emitted by every source -- the
      lammps.dat produced by `create_lammps_files()`
      and every reaction template produced by
      `make_reactions.py` -- each carrying
      (z1, zv, z2, theta_0_local, obs_count,
      source, local_type_id).  Group by canonical
      triplet (z1 <= z2).  Within each group, sort
      by theta_0_local and greedy-merge while the
      candidate is within `angle_cluster_tolerance`
      of the running cluster mean.  Apply a spread
      cap (max cluster span <= 2 *
      `angle_cluster_tolerance`) to prevent greedy
      chaining across a wide distribution.  The
      running mean, weighted by obs_count, is the
      final canonical theta_0 for the merged
      cluster.

      **Associativity of obs_count weighting.**  The
      weighted-mean formula used here is associative
      under pre-merging: clustering identical
      observations into one local record with
      obs_count > 1 before cross-source merging
      produces the same final theta_0 as passing
      each observation through as a separate
      weight-1 record.  This property is what makes
      `make_reactions.py`'s local clustering step
      safe at any tolerance that only merges
      bit-identical theta values (see section 4.8.10
      and PSEUDOCODE 10d): the template producer can
      collapse duplicate observations to keep the
      template file compact without perturbing what
      `normalize_types()` computes.  Merging
      non-identical observations at the producer
      would not preserve associativity and would
      create the T_m > T_c hazard described in
      section 4.8.10.

   b. **Force constant computation.**  For each
      final cluster, compute K_angle via
      `get_bond_params()` using the formula from
      section 4.8.4, with `angle_stiffness_coeff`
      and `angle_parameter_scale` applied (same
      formula as item 3).  Because K_angle depends
      only on the arm bond stiffnesses, which are a
      function of the triplet (z1, zv, z2) alone
      and not of theta_0, the K_angle computed here
      matches whatever any producer locally
      computed for a member cluster -- cross-source
      merging does not alter K_angle, only theta_0.

   c. **Tag rewrite and type-ID remap.**  Each
      (source, local_type_id) pair maps to exactly
      one final cluster id.  Walk the Angles
      section of lammps.dat and every angle
      reference in every reaction template, and
      rewrite the per-angle type id to the global
      cluster id.  Rewrite the tag tail
      "{theta_0_local} {t}" to
      "{theta_0_final} {global_t}" so any tool that
      later inspects the tag sees a consistent
      value.  The rewrite is deterministic given
      the cluster map, so repeated runs on
      identical inputs produce byte-identical
      output.

   d. **Cluster-map diagnostic.**  Emit a log file
      or log section listing, for every final
      cluster: global id, canonical theta_0,
      (z1, zv, z2), and every contributing
      (source, local_theta_0, obs_count) tuple.
      Students debugging a bond/react type mismatch
      should be able to open this file and see at a
      glance which observations were merged, which
      were split, and why.  This diagnostic is the
      main debuggability payback for routing all
      clustering through `normalize_types()` rather
      than accepting per-producer string tags.

5. **Parameter plumbing: add.**  Introduce three new
   force-field parameters on the `Condense` class with
   hardcoded defaults in `Condense.__init__`:
   `angle_stiffness_coeff` (default 0.15),
   `angle_parameter_scale` (default 1.0), and
   `angle_cluster_tolerance` (default 5.0).  These
   follow the `bond_parameter_scale` precedent:
   force-field parameters are deliberately kept out of
   `condenserc.py` and `ScriptSettings` to avoid
   cluttering the CLI with rarely-touched knobs.  User
   overrides are accepted through matching keywords in
   `condense.in`, parsed by `parse_input_file()`.

   All three parameters are **condense.py-scoped**:
   they govern the clustering and K computation done
   inside `create_lammps_files()` and
   `normalize_types()`, not anywhere in
   `make_reactions.py`.  `angle_stiffness_coeff` and
   `angle_parameter_scale` appear only where K_angle is
   computed, which per item 3 is condense.py only.
   `angle_cluster_tolerance` governs the two clustering
   sites that live inside condense.py -- local
   clustering in `create_lammps_files()` and the
   cross-source re-clustering in `normalize_types()` --
   along with the matching spread-cap policy
   `2 * tolerance` at each.  The template producer
   `make_reactions.py` uses a fixed tolerance of 0.0 at
   its local clustering site (identity-only merge over
   the 0.5-degree-quantized observed angles from
   `bondAnalysis.ba`), so no user-tunable tolerance is
   exposed there and no parameter coordination is
   required between the two scripts.  Section 4.8.10
   explains why this asymmetry is what makes reaction
   templates reusable across any condense.py simulation
   regardless of its `angle_cluster_tolerance` value.

6. **angles.dat: retire.**  Remove from
   `src/data/CMakeLists.txt` DATABASES list.  Remove
   from `share/` install target.  The file may be kept
   in the repository for historical reference but is no
   longer read by any code path.

Note: the look-ahead pass described in section 4.8.7 is
deferred to step 2.  Step 1 handles all angles that
already exist in the pre- and post-reaction templates
(which is the same set that the old angles.dat handled).
The bonding-site "floppiness" is unchanged from the
current behavior.

#### 4.8.9 Backward Compatibility

The new approach is not backward-compatible with the old
`angles.dat` format.  Since `condense.py` is the active
development path and the Perl toolchain is deprecated,
this is accepted (same reasoning as section 4.7 for bonds).

The behavioral difference is that angle rest values will
now come from the system's own geometry rather than a
curated database.  For well-prepared input structures
(which is the expected use case), this produces identical
or better rest angles.  For poorly prepared structures,
the rest angles will reflect the input geometry -- which
is arguably more honest than imposing idealized angles
that the structure does not actually have.

Users who relied on the old uniform k = 500 behavior can
approximate it by setting `angle_parameter_scale` to a
large value, though the per-triplet variation in K will
still be present.

#### 4.8.10 Template Reusability (make_reactions.py tolerance = 0)

The reaction template files produced by
`make_reactions.py` (pre-, post-, and map-files) are
intended to be reusable across any `condense.py`
simulation, regardless of the `angle_cluster_tolerance`
value that the downstream simulation happens to use.
This reusability is not automatic -- it depends on the
template producer being careful about what it does with
its own local clustering step.  This section explains
the constraint, the failure mode if it is violated, and
why the chosen design (tolerance = 0 at
`make_reactions.py`) makes the guarantee hold.

**Producer and consumer tolerances.**  Let T_m be the
tolerance `make_reactions.py` uses for its local
clustering and T_c be the tolerance `condense.py` uses
inside `normalize_types()` for cross-source clustering.
The two scripts are independent: a given template is
generated once and may later be fed to many different
`condense.py` runs that each set T_c however the user
pleases.

**The asymmetric hazard: T_m > T_c is dangerous, T_m <=
T_c is safe.**  Local clustering in either producer is
in principle an optimization: it compresses the record
stream that `normalize_types()` consumes.  But that
optimization is only semantically neutral while it
merges bit-identical observations.  Once T_m is large
enough to merge non-identical observations, the
producer has collapsed information that the consumer
cannot recover.

- **T_m < T_c (stricter local, looser global).**  The
  producer emits finer local types.  The consumer's
  looser cross-source merge can still fold those finer
  splits together correctly, because the weighted-mean
  formula in item 4a is associative (see the
  associativity note there).  No physics error; at
  worst, slightly more records pass through the cross-
  source step.
- **T_m > T_c (looser local, stricter global).**  The
  producer has already fused physically distinct angles
  into a single local type with a single theta_0 and a
  single local_type_id.  The consumer sees one record
  for what the user wanted to treat as two types.  All
  occurrences in the template share one global type
  after the cross-source step, so LAMMPS applies the
  wrong equilibrium angle and wrong force constant to
  some fraction of the angles, off by up to 2 * T_m
  degrees.  This is not a crash -- the simulation runs
  -- but the results are wrong, and debugging the
  discrepancy requires tracing local_type_id lineage
  through both producers.

**The chosen design: T_m = 0 at `make_reactions.py`.**
Fixing T_m to 0 makes the guarantee symmetric and
absolute: any T_c >= 0 is safe, and T_c >= 0 covers
every valid configuration of `condense.py`.  At
T_m = 0, `cluster_angles()` (PSEUDOCODE 10a) merges
only bit-identical theta_obs values.  Observed angles
in `bondAnalysis.ba` are already quantized to 0.5
degrees by the reader (see `make_reactions.py
_read_angle_data`), so bit-identity is a well-defined
operation and collapses duplicates cleanly -- e.g. a
benzene ring's six geometrically identical C-C-C angles
at 120.0 degrees become a single local record with
`obs_count = 6` rather than six separate records.

**What does not happen under T_m = 0.**  Because no
non-identical angles are ever fused at the producer,
no interpretive merging is performed before the
consumer sees the data.  `normalize_types()` is
therefore free to apply any T_c it likes -- the raw
0.5-degree-quantized local_theta_0 values are still
present in every record, and the weighted-mean cross-
source cluster in item 4a produces the same final
theta_0 for any T_c that it would have produced if the
template had listed each observation separately.  The
associativity property in item 4a is what formally
guarantees this.

**Why not enforce T_m via a manifest instead.**  An
earlier design sketch considered having
`make_reactions.py` write a manifest recording the T_m
it used, and having `condense.py` verify on read.  Two
reasons that approach was rejected:

1. **Needless coordination.**  The manifest introduces
   a hand-off protocol between two independent scripts
   that otherwise share nothing but the template file
   format.  Fixing T_m = 0 removes the coordination
   entirely -- there is no parameter to record, check,
   or propagate.

2. **User experience under mismatch.**  A manifest
   check would force users to regenerate templates any
   time they tuned `angle_cluster_tolerance` in
   `condense.in`.  Since templates are often produced
   by one researcher and consumed by many, regenerating
   them is not cheap.  Fixed T_m = 0 means the
   condense.in tolerance can be re-tuned freely
   without touching the template files.

The cost of T_m = 0 is modestly larger template files
(one local record per distinct 0.5-degree-quantized
observed angle rather than one per coarse cluster),
but the observation data per template is small in
absolute terms and the reusability guarantee is worth
the trade.

---

