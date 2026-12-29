# The Force Terms of the Fitted Charge

Date: 2026-12-29. A working note: nothing here is binding. It
records the third topic of the theory discussion that follows
VISION Goal 10 (forces and stress). The first two are
`forces-energy-hamiltonian-pair-2026-12-27.md` and
`forces-integral-terms-2026-12-29.md`. Decisions the programmer made
are marked DECIDED; everything else is observation or proposal. The
task entries are in `todo/forces-and-stress.md`.

Lengths are in Bohr and energies in Hartree throughout. The scripts,
their outputs and the runs are under
`jobs/claude/force_matched_pair/`. The test system is the water
molecule of reference run `16_water_100` (cubic cell of 8 Angstrom,
Wigner functional, one k-point), with hydrogen 2 moved along x.

## 1. What the Topic Is

Once the charge has been fitted, part of the energy is computed
from the fit alone: Gaussians that sit on the atoms, each with a
coefficient. That part changes when an atom moves even if every
coefficient is held still, because the Gaussians, the nuclei and
the mesh points move with the atoms. Two force terms result:

- **Term 6:** the electrostatic energy between the fitted charges
  and the nuclei.
- **Term 7:** the exchange-correlation energy on the mesh.

Holding the coefficients still is justified by the first topic,
with the electron-count correction as the known exception.

## 2. Term 6: Electrostatics Between Fitted Charges

Read for this: `neutralAndNuclearQPot` and `residualQ` of
`elecStat.f90`, and `sumElecStatEnergy` of `scfEnergy.F90`.

**How the energy depends on the positions.** The energy is a sum of
(charge coefficient) x (operator) x (charge coefficient). Five
operators are built in the setup. Two belong to a single site and
do not depend on where the atoms are (`localNeutQPot`,
`localNucQPot`). Three do:

- `nonLocalNeutQPot`: two Gaussians on different sites or images.
  As a function of their distance d it is a difference of two error
  functions, divided by d.
- `nonLocalNucQPot`: a Gaussian and a screened nucleus. A Gaussian
  of d times an error function, divided by d.
- `nonLocalResidualQ`: the net charge of a type, at long range.
  Error functions divided by d, plus a sum of cos(G . separation)
  over the reciprocal lattice vectors G.

Each is a sum over pairs of sites and over periodic images. The
force on an atom is the same sum with every function replaced by
its derivative with respect to d (or, in the reciprocal sum, cos by
-G sin), restricted to the pairs that contain the atom. All the
derivatives are closed forms.

**The operators are stored by type, the force is by atom.** The
setup adds every pair of sites into an element indexed by the two
potential types. The contribution of one atom cannot be recovered
from the stored operators, so the force needs its own loop over
pairs of sites, of the same shape as the setup loop, in which each
derivative is multiplied by the coefficients at once. No
basis-function integral is involved and the cost is that of the
electrostatic setup, which is small.

**Bookkeeping.** `sumElecStatEnergy` weights the terms as follows,
and the force must use the same weights:

- one half of (total charge + nuclei) against the two long-range
  operators acting on the neutral part and on the residual part;
- the same-site terms, which give no force;
- minus the fitted valence charge against `nonLocalNucQPot`, which
  the energy exchanges for the same quantity from the wave
  functions (`nucPotTrace`). The force from `nucPotTrace` is term 3
  of the second topic, so in term 6 this piece enters with the
  minus sign and must not be dropped.

The interactions between nuclei and cores of different sites are in
the first item and so in the force. The old code's separate
nucleus-nucleus Coulomb force is not needed.

**Smoothness: measured, and not a concern.** With the coefficients
of the undisplaced run held fixed, the electrostatic energy was
recomputed from the operators of each of 81 displaced runs. A
polynomial fits it to 1e-13 over a range of 0.4. The cut-offs of the
lattice sums (1e-16 in this deck) leave no visible steps.

**Reference number.** The slope of that energy at zero displacement
is -0.031559, so term 6 gives +0.031559 to the force on hydrogen 2
along x at the default mesh. This is the number the coded term has
to reproduce.

**One thing to check in DESIGN.** In `residualQ` the loop over
lattice points leaves at the first point beyond the cut-off. The
list is ordered by the length of the lattice vector, but the test
is on the distance between two sites, which is not in the same
order. Any term skipped this way is of the size of the cut-off, so
nothing shows here; the derivative loop should not copy the pattern
without thought.

## 3. Term 7: The Exchange-Correlation Mesh

Read for this: `getECMeshParameters`, `gatherRayBounds` and
`makeECMeshAndOverlap` of `exchCorr.f90`.

**How the mesh is built.**

- Every atom has the same set of directions, fixed in space (100 in
  the deck), spread over the sphere by a spiral rule.
- Along each direction lies a ray of points. The ray ends where it
  meets the nearest of the planes that divide this atom's territory
  from each neighbour's, or at a largest radius if it meets none.
  The plane between two atoms is perpendicular to the line joining
  them and divides that line in the ratio of their covalent radii.
- The points of a ray are at the ray's length times 1, 0.8, 0.64,
  ... (the ratio is the radial spacing of the deck), down to a
  smallest radius set by the sharpest Gaussian of the atom, where
  one closing point is added. The weight of a point is proportional
  to the cube of its radius.
- The energy is (charge coefficients) . S . M^-1 . b, where b holds
  the mesh sums of the energy for each electron against each
  Gaussian, M is the overlap of the Gaussians as the mesh sums it,
  and S is their exact overlap.

**What happens when an atom moves.**

1. Its Gaussians move, so the density changes at every mesh point.
2. Its own mesh points move with it.
3. Every dividing plane it takes part in moves, so the rays that
   end on those planes, its own and its neighbours', change length.
   All the points of such a ray slide along it in proportion and
   their weights change with the cube of the radius.
4. The number of points on a ray changes by one when its innermost
   point crosses the smallest radius. This is the only change in
   whole steps.
5. M and S change, and so does b.

Items 1, 2, 3 and 5 are smooth and have closed-form derivatives.
Item 3 has a kink where the plane that ends a ray gives way to
another. Item 4 is a step.

**The directions do not turn with the structure.** Because they are
fixed in space, turning a molecule as a whole changes its energy
slightly. The energy is unchanged when everything is moved without
turning, so the forces on all the atoms still sum to zero, which is
a free check on the coded force.

## 4. What the Scans Show

Four scans of hydrogen 2 along x, every run converged to 1e-9
(`scan_displacement.py`, `scan_analysis.py`; outputs
`scan_h2_x_*.txt`).

**The step from a change in the number of points is negligible.**
Over a range of 0.02 in 81 runs the number of mesh points changed 4
times. The jump of the energy across those changes is 3e-9, no
larger than between neighbouring runs anywhere else.

**The energy has a ripple, and it is the mesh's.** Over a range of
0.4 the exchange-correlation energy departs from a smooth curve by
about 1e-5 (rms 8.6e-6), slowly, over lengths of about 0.1. The
total energy shows the same departure to within 1e-6, the
exchange-correlation energy at fixed coefficients shows it too, and
the electrostatic energy shows none. With 400 directions and a
radial spacing of 0.9 the ripple falls to 2.3e-6.

**The ripple limits what a force can mean.** At the default mesh
the force on the hydrogen comes out as 0.10641 from the slope over
a range of 0.02, 0.10646 from two runs at +/-0.02, and 0.10615 from
the fit over a range of 0.4. The spread, 3e-4 or 0.3%, is not an
error of any of the three. It is how much the slope of this energy
depends on the length over which it is taken.

**Reference number.** The slope of the exchange-correlation energy
at fixed coefficients is +0.064260 at the default mesh (local slope,
range 0.02), so term 7 gives -0.064260 to the force.

**Where the force on the hydrogen comes from, default mesh:**

| Part | Force |
| --- | --- |
| Term 6, electrostatics at fixed coefficients | +0.03156 |
| Term 7, exchange-correlation at fixed coefficients | -0.06426 |
| Everything else (terms 1 to 5 and the departures of topic 1) | +0.13911 |
| Total, by finite difference | +0.10641 |

## 5. The Force Depends on the Mesh by Ten Percent

Found while confirming that the ripple is the mesh's. Each row is
three runs, at 0 and +/-0.02:

| Directions | Radial spacing | Total energy | Force | Curvature |
| --- | --- | --- | --- | --- |
| 100 | 0.8 (deck) | -17.142256 | 0.10646 | 0.556 |
| 100 | 0.9 | -17.142883 | 0.10715 | 0.560 |
| 400 | 0.8 | -17.142714 | 0.09641 | 0.534 |
| 400 | 0.9 | -17.143376 | 0.09672 | 0.537 |
| 400 | 0.95 | -17.143536 | 0.09677 | 0.538 |
| 1600 | 0.9 | -17.143695 | 0.09782 | 0.506 |
| 1600 | 0.95 | -17.143857 | 0.09789 | 0.506 |

- The number of directions decides it. Going from 100 to 400
  changes the force by 0.010, a tenth of its size; the radial
  spacing changes it by less than 0.001.
- From 400 to 1600 the force moves by another 0.001 and the
  curvature by 6%, so 400 is not converged either.
- The total energy moves by 1.6e-3 over the table.

This is a property of the energy, not of any force formula: each
row is a finite difference of the energy the code reports. A force
that is the exact derivative of the energy will reproduce the row
of whatever mesh the run used. It says that for water the default
mesh is far from good enough for forces, and that the precision a
user chooses (VISION Goal 10) will in practice be chosen largely
through the mesh.

It also weakens the remark in the first note, section 8, about
where the energy minimum of water lies: the figure there is for the
default mesh. With 1600 directions the force is 0.098 and the
curvature 0.506, which puts the minimum about as far out, so the
conclusion stands, but it should be read as mesh-dependent.

## 6. What "Exact Derivative" Can Mean for the Mesh Term

The programmer's guidance (2026-12-29): moving the atoms will change
the number of mesh points, and "exact derivative" has to make
accommodations for values that depend on a numerical mesh.

The measurements suggest where the accommodation is needed and
where it is not:

- **The change in the number of points needs none.** Its step is
  3e-9, far below anything a force will be asked for.
- **The sliding of the points is not a small effect.** It is what
  produces the ripple, and the ripple changes the local slope by
  0.3% at the default mesh.

Two forms of term 7 follow, and they are different forces:

1. **The derivative of the mesh sum as the code computes it:**
   Gaussians moving, points moving with their atom, rays changing
   length, weights changing, M and S changing. It agrees with a
   finite difference of the energy taken over a short range,
   ripple included, and is undefined only at the kinks and steps.
2. **The derivative as if the mesh integrated exactly:** the
   Gaussians move and the points are treated as a fixed, perfect
   quadrature. It is simpler, and it does not follow the ripple. It
   agrees with a finite difference only to the accuracy of the mesh,
   which the table of section 5 puts at several percent for 100
   directions.

Form 1 is what Goal 10 asks for as written. Form 2 is the kind of
cheaper force the goal allows, provided it is named and its error
is measured against form 1. Which of them is nearer the force of a
converged mesh is not known and can be measured once both exist.

**The standing test must state its range.** Because of the ripple,
"agreement with a finite difference" is only defined once the
displacement is given. Here the slope over a range of 0.02 and the
difference of two runs at +/-0.02 already differ by 5e-5, though
each energy is converged to 1e-10. The first note's statement that
those two runs give the force to about 1e-8 is true of the
difference quotient and not of the derivative. The test should fix
a displacement, small enough that the ripple does not enter, and
say what it is.

## 7. Rulings and One Open Proposal

1. DECIDED (2026-12-29): term 6 is coded as its own loop over
   pairs of sites with the derivative functions of section 2 and
   the weights of `sumElecStatEnergy`. Its test is the reference
   number of section 2, obtained from the operators of displaced
   runs.
2. DECIDED (2026-12-29): term 7 is coded in both forms of section
   6, so that their accuracy and their cost can be compared.
   Neither is chosen as the force of a run until that comparison
   has been made.
3. DECIDED (2026-12-29): the convergence of the energy and the
   force with the number of mesh directions is its own question,
   to be resolved later. It belongs to the energy code and to the
   choice of default mesh, not to the force work (TODO F14).
4. DECIDED (2026-12-29): the starting settings of the standing
   finite-difference test of VISION Goal 10.
   - **Displacement:** 0.001 either way, taken with a five-point
     difference so that the result does not depend on the
     curvature. That is short enough to give the local slope of
     the energy, ripple included, which is what form 1 of term 7
     has to match. The energy must be converged to about 1e-10.
   - **Mesh:** the default one (100 directions, radial spacing
     0.8), named in the test. The test compares a force with the
     energy of the same run, so it is valid on any mesh; a coarse
     mesh has the larger ripple and is the harder test, and the
     test does not then depend on how F14 is resolved.
   - **Agreement, form 1:** the first run of the test measures
     what the difference can resolve (about 1e-6 is expected, not
     yet measured). The tolerance is then set a little above that
     and written into the test.
   - **Agreement, form 2:** no pass or fail threshold. The test
     reports its difference from form 1 and from the finite
     difference as measured numbers, until they have been seen on
     several systems.

## 8. For the Later Topics

- **Stress.** The reciprocal-space sum of `residualQ` depends on
  the cell through the reciprocal lattice vectors and the volume,
  and the smallest exponent of the whole system enters it. The mesh
  rays that end at the largest radius do not scale with the cell;
  those that end on a plane do.
- **PBE.** Term 7 then needs the second derivatives of the
  Gaussians at the mesh points, which the setup already stores for
  the potential.
- **Not identified.** At the finest scale the exchange-correlation
  energy is rough at about 1e-9 between runs 0.00025 apart, with or
  without a change in the number of points. The cause was not
  found. It is too small to matter for a force.
