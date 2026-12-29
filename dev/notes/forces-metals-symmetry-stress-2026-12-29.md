# Forces: Partial Occupations, Symmetry and Stress

Date: 2026-12-29. A working note: nothing here is binding. It
records the fifth and last topic of the theory discussion that
follows VISION Goal 10 (forces and stress). The earlier four are
`forces-energy-hamiltonian-pair-2026-12-27.md`,
`forces-integral-terms-2026-12-29.md`,
`forces-fitted-charge-terms-2026-12-29.md` and
`forces-core-orthogonalization-2026-12-29.md`. Decisions the
programmer made are marked DECIDED; everything else is observation
or proposal. The task entries are in `todo/forces-and-stress.md`.

Nothing was run for this topic. It rests on reading `populate.F90`,
DESIGN 1 and DESIGN 2, and on the results of the earlier topics.
Statements that come from the literature and were not re-derived
here are marked as such.

## 1. Partial Occupations

**Where the question comes from.** Every term so far weights each
state by the number of electrons it holds. In an insulator that
number is fixed (full or empty) and does not change when an atom
moves. In a metal the states near the Fermi level are partly
filled, and the filling changes when an atom moves because the
eigenvalues do. The first topic's condition, that a small
rearrangement costs no energy at first order, then has to hold for
a rearrangement of the occupations as well.

**What that requires.** Moving a little occupation from a state of
eigenvalue e1 to one of eigenvalue e2 changes the energy by
(e2 - e1) times the amount moved. That is not zero unless something
else in the reported quantity changes to cancel it. So with partial
occupations the plain total energy is not stationary, and a force
computed with the terms of topics 2 to 4 is not its derivative.

The engine has three ways of setting occupations (`populateStates`),
and the answer differs for each.

**1. Whole occupations, no smearing** (`populateStandard` alone).
Exact for an insulator. For a metal the occupations change in
jumps as levels cross, the energy has kinks, and no force is
defined at them. Nothing can be done about this case except to say
so.

**2. Thermal smearing** (`populateSmearing`). The occupation is the
Fermi function of (eigenvalue - Fermi level) / width
(`stepFunction` of `mathSubs.f90`). For this choice the quantity
that is stationary is known exactly. It is the free energy

    F = E - width x S
    S = - sum over states of [ f ln f + (1 - f) ln(1 - f) ]

with f the fraction of a state that is filled, weighted as the
occupations are. The force terms of topics 2 to 4, with the smeared
occupations in the density matrix and the energy-weighted density
matrix, are the exact derivative of F, not of E.

The engine does not compute S and reports E alone. So for a smeared
metal the force would today be the derivative of a number the run
does not print. The remedy is small: compute S, a sum over states
of a function of numbers already held, and report F beside E. This
is a change to what the energy code reports, like the electron-count
question of the first topic, and it changes no converged density.

**3. Tetrahedron integration** (`populateLAT`), with the Bloechl
correction that DESIGN 1.3.1 added. The weights of the states are
functions of the eigenvalues at the corners of each tetrahedron.

- Without the correction the method is, according to Bloechl's
  paper, consistent in the required sense: the weights are the
  derivative of the integrated band energy with respect to the
  eigenvalues.
- With the correction it is not. The correction improves the
  energy at a given mesh but the corrected weights are no longer
  the derivative of anything the run reports. This is a known
  property of the method in the literature; other codes warn that
  forces in metals computed this way can be wrong by several
  percent, while insulators are unaffected because the correction
  vanishes when no state is partly filled.

I have not re-derived either statement, and the size for Imago is
unmeasured.

**What this means for the plan.**

- Insulators and molecules: nothing changes. All tests so far are
  of this kind.
- Metals with smearing: exact once F is reported.
- Metals with tetrahedron integration: not exact with the
  correction on. The choices are to refuse, to warn, to turn the
  correction off for a force-computing run, or to accept a measured
  error. This is the kind of rough-against-accurate choice that
  TODO F16 collects.

The standing rule of the project is that the two are alternatives
(DESIGN 1.6e): when tetrahedron integration is active it owns the
occupations and the smearing width is ignored. So a metal that
wants exact forces would be run on the smearing path.

## 2. Symmetry

**The k-points are reduced by symmetry.** The SCF solves only at
the k-points of the irreducible wedge, each with a weight. The
density matrix summed over those alone is not the density matrix of
the whole zone. DESIGN 2 treats this at length for charges, bond
orders and partial densities of states.

**Why the fitted charge is nevertheless right.** The fit adds the
contributions of all atoms of a type before anything is solved, and
a symmetry operation carries each atom onto one of the same type,
so the type-level sums are unchanged by the reduction
(DESIGN 2.5, the remark marked with one star).

**Why the force is not.** A force belongs to one atom and has a
direction. The part of it from k-point k and the part from the
k-point that an operation R carries k to are related by

    force on atom A from R k  =  R ( force on atom R^-1 A from k )

Summing over the wedge alone gives "raw" forces that are wrong atom
by atom. The whole-zone force is recovered afterwards:

    force on A = average over operations R of
                 R ( raw force on atom R^-1 A )

**What it needs, and what it does not.**

- The rotation matrices of the operations: on file already.
- The table saying which atom each operation carries each atom to:
  `invAtomPerm`, built and checked at start-up by `buildAtomPerm`.
- It does not need the matrices that rotate the angular parts of
  the basis functions, which DESIGN 2.5 defers. The correction is
  applied to the finished force, three numbers for each atom, not
  to the density matrix.

The cost is negligible. The terms that involve no k-point (terms 6
and 7) are unchanged by the averaging.

**Three cautions.**

- **The mesh is not symmetric.** The directions of the
  exchange-correlation mesh are fixed in space (third topic), so
  the energy itself does not have the full symmetry of the
  structure, by an amount of the size of the mesh error. The
  averaged force is the derivative of the energy averaged over the
  operations, not of the energy the run reports. The
  finite-difference test must therefore be made with the raw force
  of a run that uses every k-point, or on a structure without
  symmetry.
- **Types must not change during a relaxation.** The fitted
  coefficients are shared by the atoms of a type. If the assignment
  of atoms to types were redone as the atoms move, the energy would
  jump. The assignment has to be held for the whole of a
  relaxation. This belongs in the ARCHITECTURE section.
- **Symmetry makes forces vanish.** In silicon or cubic KNbO3
  every force is zero by symmetry. Tests need structures in which
  each term is not zero, as Goal 10 already says: a displaced atom,
  a molecule, a low-symmetry cell.

**A free check.** The forces on all the atoms must sum to zero, for
the raw force as for the averaged one, because moving everything
together changes nothing in the energy (third topic).

## 3. Stress

**What it is.** The derivative of the energy with respect to a
uniform strain of the cell, divided by the volume: six independent
numbers.

**Most of it comes from the force loop.** Under a uniform strain
every position, of atoms and of their periodic images, moves in
proportion to where it is. Three properties of the method make this
simple:

- The basis functions and the fitting Gaussians do not change shape
  with the cell: their exponents are fixed. Only their centres move.
- The phase that a k-point gives to a lattice translation does not
  change under a uniform strain, because the k-point scales
  inversely to the lattice.
- Every integral depends on the centres only through the vectors
  between them.

So for every term that the force obtains from the derivative of an
integral or of a function of distance, the stress is the same
derivative multiplied by the vector between the centres and summed.
The loop that accumulates three numbers for each atom accumulates
nine more for the cell. This covers terms 1 to 5, the real-space
part of term 6, and the third term of the fourth topic.

**What needs its own derivation.**

- **The reciprocal-space sum** of `residualQ`. It depends on the
  cell through each reciprocal lattice vector and through the
  volume, and it has a constant term divided by the volume. Its
  strain derivative has the form of the standard result for an
  Ewald sum and has to be written out for the engine's version.
- **The exchange-correlation mesh.** In the form that treats the
  mesh as exact (form 2 of the third topic) the stress follows from
  the Gaussians' centres moving and is of the same kind as the
  rest. In the form that follows the mesh (form 1), rays that end
  on a dividing plane stretch with the cell and rays that end at
  the largest radius do not, so the derivative has to follow each
  ray, as the force does.
- **Lists that change with the cell.** The number of lattice
  translations inside each cut-off changes under strain. The steps
  are of the size of the cut-offs (1e-16 in the decks used here).

**What does not arise.** Codes that expand in plane waves have a
spurious stress because their basis changes with the cell. Imago's
basis is attached to the atoms and does not, so there is no such
term.

**Symmetry.** The stress from the irreducible wedge is corrected as
the force is: averaged over the operations, each applied to both
indices of the tensor.

**Test.** A finite difference of the energy under a small strain of
the cell, by the same rule as for the force: each of the six
strains, on a structure where the result is not fixed by symmetry.
Silicon under a volume change gives the pressure; a shear needs a
cell of lower symmetry or a sheared one.

**Order.** The stress is designed with the force, because it shares
the loop, and coded after it, because every term of the force has
to be right first.

## 4. Rulings

All DECIDED by the programmer, 2026-12-29.

1. A run that computes a force with thermal smearing reports the
   free energy beside the energy, and the force is stated to be the
   derivative of the free energy.
2. A run that asks for forces with tetrahedron integration and has
   partly filled states is not silently accepted. What it does
   instead (refuse, warn, or drop the correction) is decided after
   the error has been measured on a metal.
3. A run that asks for forces with whole occupations and has a
   partly filled level at the Fermi energy is warned, not refused.
   The warning says that no force is defined where levels cross.
4. Forces and stress from symmetry-reduced k-points are corrected
   by averaging over the operations with the existing atom table.
5. The assignment of atoms to potential types is held fixed
   throughout a relaxation, for the time being. The work is to be
   developed in the expectation that a relaxation or a
   molecular-dynamics run may later need the assignment to change
   from one ionic step to the next, and nothing built now is to
   close that off. In practice: the type assignment is an input of
   each ionic step, not a constant of the loop; nothing carried
   from one step to the next (a starting potential, an
   extrapolated guess, a stored table) may assume that the number
   of types or the membership of a type is the same as in the step
   before; and a step at which the assignment changes is known to
   bring a jump in the energy, which whatever drives the loop has
   to be told about.
6. The stress is accumulated in the force loop from the same
   derivatives, with the reciprocal-space sum and the mesh derived
   separately; it is designed with the force and coded after it.
