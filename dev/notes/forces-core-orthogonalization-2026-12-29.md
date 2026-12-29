# Forces and the Orthogonalization to the Core

Date: 2026-12-29. A working note: nothing here is binding. It
records the fourth topic of the theory discussion that follows
VISION Goal 10 (forces and stress). The earlier three are
`forces-energy-hamiltonian-pair-2026-12-27.md`,
`forces-integral-terms-2026-12-29.md` and
`forces-fitted-charge-terms-2026-12-29.md`. Decisions the programmer
made are marked DECIDED; everything else is observation or proposal.
The task entries are in `todo/forces-and-stress.md`.

The check of section 5 is in
`jobs/claude/force_core_orthogonalization/`.

## 1. The Question

The second topic wrote the basis-function part of the force as

    density matrix x derivative of the Hamiltonian integrals
    - energy-weighted density matrix x derivative of the overlap

and noted that this assumes matrices over all the basis functions,
core ones included, while the engine solves only for valence states
in functions that have been made orthogonal to the core. The core
functions sit on the atoms and move with them. Two things had to be
settled: whether the expression is still right, and what the core
contributes to the force.

The answer in short: the expression is exactly right when written in
the engine's own orthogonalized functions. Written over all the
basis functions, which is how the force loop will work, it gains
exactly one more term. That term is the part of the Hamiltonian that
the method leaves out, the coupling between the valence functions
and the core, multiplied by the derivative of the core-valence
overlap.

## 2. What the Engine Does

Read for this: `orthoOL`, `ortho` and `orthoHamPSCF` of
`integrals.F90`, and `intgOrtho.F90`.

At every k-point each valence function v is replaced by

    v' = v - sum over core functions c of  c x O(c,v)

where O is the overlap between the core functions and the valence
functions (`coreValeOL`). The matrices of the secular equation are
then the exact matrices of the functions v':

    S' = S_vv - 2 O^H O + O^H S_cc O
    H' = H_vv - O^H H_cv - H_vc O + O^H H_cc O

(`valeCoreCoreValeOL`, `valeCoreCoreVale`, `coreValeCoreCore`,
`makeValeVale`). The subscripts name the blocks of a matrix over all
the functions: vv valence with valence, cv core with valence, cc
core with core. Every operator is treated this way: overlap, kinetic
energy, nuclear attraction, each Gaussian of the fitted potential
and the mass-velocity term.

Three facts about this matter for the force.

- **The matrices are exact for the functions v'.** Nothing is
  approximated in forming S' and H'. The engine does a complete
  variational calculation in the set of functions v'.
- **The functions v' are not exactly orthogonal to the core.** The
  overlap of v' with a core function is O - S_cc O, which is zero
  only if the core functions are orthonormal among themselves. Core
  functions on neighbouring atoms overlap a little, so S_cc is not
  quite the unit matrix. This does not affect the force; it is why
  the name "orthogonalized" should not be leaned on in a derivation.
- **The core electrons are not solved for.** Their charge enters the
  energy as the fitted core charge of the free atom, a fixed set of
  coefficients on Gaussians that ride on each atom. Their kinetic
  energy and their interaction with their own nucleus are constants
  that the energy leaves out.

## 3. Why the Expression Holds in the Engine's Functions

The derivation of the basis-function force needs only two things:
that the occupied states are exact solutions of the secular equation
in some set of functions, and that the Hamiltonian matrix is the
derivative of the energy with respect to the density matrix in those
functions. It does not need the functions to be atomic orbitals, to
be orthogonal to anything, or to be complete.

Both hold for the functions v'. The states solve H' x = e S' x
exactly. The energy is built from traces of the density matrix with
the primed operator matrices and from the fitted charge, which is
itself a function of those traces; the first topic measured how
nearly the Hamiltonian is the derivative of that energy, in runs
that had cores (oxygen 1s in water, the silicon and KNbO3 cores).

So, with P' and W' the density matrix and the energy-weighted
density matrix that the engine has in its own functions,

    force = - Tr( P' dH' ) + Tr( W' dS' ) + the terms of topic 3

is exact, where dH' and dS' are the derivatives of the primed
matrices with the potential coefficients held still.

**The core as a charge.** Because the core charge is a rigid set of
fitted Gaussians, it adds nothing of a new kind. It is already in
term 6 and term 7 of the third topic (the "total" charge there is
core plus valence), and in the fitted potential that term 4 uses.

## 4. The Same Expression Over All the Functions

The force loop computes derivative integrals between the original
basis functions, core and valence, not between the functions v'. The
primed matrices have to be related to those.

Let T be the matrix that holds the coefficients of each v' over all
the functions: its valence rows are the unit matrix and its core
rows are -O. Then H' = T^H H T and S' = T^H S T, with H and S over
all the functions. When an atom moves, H, S and T all change.

Define, over all the functions,

    P = T P' T^H        W = T W' T^H

whose blocks are

    valence-valence   P'            core-valence   - O P'
    core-core         O P' O^H

and the same for W. Differentiating H' = T^H H T and S' = T^H S T
gives

    Tr(P' dH') - Tr(W' dS')
       =  Tr(P dH) - Tr(W dS)  -  2 Re Tr( G dO )

    G  =  P' ( H_vc - O^H H_cc )  -  W' O^H ( 1 - S_cc )

- **The first two terms** are the expression of the second topic,
  with the full matrices P and W. Terms 1 to 4 are therefore
  computed exactly as planned, over core and valence functions
  alike, using the blocks above.
- **The third term** exists only because the coefficients O move
  with the atoms. dO is the derivative of the core-valence overlap,
  which the overlap-derivative routine already gives.

**What G is.** H_vc - O^H H_cc is the Hamiltonian matrix between a
function v' and a core function: the coupling of the valence
functions to the core. The method leaves this block out when it
solves for valence states alone. If every core function were an
exact solution of the solid's Hamiltonian, and the core functions
were orthonormal among themselves, both parts of G would vanish and
the third term with them. They are free-atom core orbitals in a
solid's potential, so G is not zero.

**How it enters the loop.** The third term is an extra weight on the
derivative of the core-valence overlap. In the loop over pairs of
atoms, the overlap derivative of a core function with a valence
function is multiplied by the core-valence block of W, as in term 2,
and additionally by G. Nothing else in the loop changes.

## 5. Check of the Algebra

`projection_identity_check.py` builds random Hermitian matrices H
and S over three "core" and six "valence" functions, lets both
depend on a parameter, forms the projected problem as the engine
does, and compares the derivative of the sum of the occupied
eigenvalues with a finite difference.

Case A has core functions that are not eigenfunctions. Case B has
core functions that are orthonormal and are exact eigenfunctions.

| Case | Finite difference | First two terms | All three |
| --- | --- | --- | --- |
| A | 1.6425631792 | 1.6110358051 | 1.6425631792 |
| B | 2.9608038104 | 2.9608038103 | 2.9608038103 |

With all three terms the agreement is to ten digits. Without the
third term the general case is wrong by 2%, and in the second case
the third term is zero as section 4 says. The check is of the
algebra only: random matrices say nothing about the size of the
term in a real calculation.

## 6. How Large the Third Term Is

Not known. It cannot be found from the files a run leaves, because
the core-valence and core-core blocks of the Hamiltonian are formed
during the setup and discarded (section 7).

What can be said:

- It is governed by how far the free-atom core orbitals are from
  being solutions in the solid. A potential that differs from the
  free atom's by a constant over the core region gives no coupling,
  because v' is nearly orthogonal to the core; only the variation
  of the difference across the core region does.
- It should be smallest for deep cores (oxygen 1s) and largest for
  shallow ones treated as core (the outermost core shell, which the
  basis work of 2026-12-20 already found to be the sensitive one).
- The second part of G is multiplied by 1 - S_cc, the overlap of
  core functions on different atoms, which is very small; but it is
  also multiplied by W', and through H_cc the first part carries
  core energies of tens of Hartree. Small times large is not safely
  negligible without a number.

A direct measure exists and is cheap once the blocks are available:
the size of H_vc - O^H H_cc itself. It is also a measure of the
frozen-core approximation in the energy, of interest beyond forces.

## 7. Where Each Quantity Comes From

- **O** (`coreValeOL`), each k-point. Left in memory by the setup
  (`imago.F90:423`; the routine that would release it,
  `secondCleanUpIntegrals`, is called from nowhere) and also written
  to the integral file by `orthoOL`. The force uses it as it is.
- **P'**, each k-point and spin. Formed by `makeValenceRho`. The
  force uses it as it is and converts it to P.
- **W'.** Not formed today. A new accumulation in `makeValenceRho`
  (second topic).
- **S_cc.** Formed in `orthoOL` and released. To be recomputed or
  kept.
- **H_cv and H_cc.** Formed for one operator at a time in `ortho`
  and released, before the potential coefficients are known. The
  force needs these blocks of the converged Hamiltonian.
- **dO.** Not formed today. The overlap derivative for pairs of a
  core function and a valence function.

The gap is H_cv and H_cc of the converged Hamiltonian. The setup
cannot supply them: it handles one potential Gaussian at a time,
before any coefficient exists, and keeps only the primed result.
Two ways to get them:

1. **One pass with the converged coefficients.**
   `gaussOverlapHamPSCF` already builds the whole Hamiltonian in a
   single pass with known coefficients, and `orthoHamPSCF` forms
   its core-valence and core-core blocks. A pass restricted to
   pairs that include a core function is a fraction of that work.
2. **Keep the blocks from the setup**, one set for each potential
   Gaussian. This avoids recomputing but stores a matrix of core
   by valence size for every term and every k-point.

The first is the smaller change and costs memory for one set of
blocks only.

**Order of work that follows.** G needs the complete blocks before
any overlap derivative can be weighted by it. So the force has two
stages: first the core-valence and core-core Hamiltonian blocks and
from them G; then the loop over pairs of atoms, in which G is one
more weight. This is a consequence of the seam, not a preference.

## 8. Other Observations

- **Small elements are set to zero.** `makeValeVale` replaces any
  real or imaginary part below 1e-10 of a primed matrix element by
  zero. As an atom moves, an element crossing that limit makes a
  step of 1e-10 in the matrix. It is far below the mesh ripple of
  the third topic, but it is a second place where the energy is not
  strictly smooth.
- **Which states are core is a choice of the basis.** The
  expression does not depend on it. Moving a shell from core to
  valence removes its part of the third term and adds it to the
  ordinary terms.
- **The mass-velocity term** is orthogonalized as every other
  operator is, so it enters H_cv and H_cc and the third term in the
  same way when relativistic forces are taken up.
- **Spin.** P', W' and G are formed for each spin direction; O is
  common to both.
- **k-points.** O differs at each k-point, so P, W and G are formed
  at each k-point before the conversion to the pair-and-cell
  arrangement of the second topic.

## 9. Rulings

1. DECIDED (2026-12-29): the force is formulated over all the
   basis functions with the three terms of section 4: the blocks
   of P and W built from P', W' and O, and G as an extra weight on
   the core-valence overlap derivative. Once the size of the third
   term is understood, leaving it out may be offered as an option
   for a user who wants a faster force. More generally the
   programmer expects the work to turn up ways of producing a
   rough but fast force and an accurate but expensive one, with
   the user choosing between them, or asking for the change from
   one to the other to be made automatically as a relaxation
   proceeds (TODO F16).
2. DECIDED (2026-12-29): H_cv and H_cc of the converged
   Hamiltonian come from one pass with the converged coefficients,
   restricted to pairs that include a core function (way 1 of
   section 7).
3. DECIDED (2026-12-29): the size of the coupling
   H_vc - O^H H_cc is printed whenever a force is computed, as a
   measure of the third term and of the frozen-core approximation.
   It is to be a summary of a few numbers that a person will read,
   not a table of matrix elements.
4. DECIDED (2026-12-29): the check of section 5 is carried into
   the tests as the statement of the identity the code implements,
   provided it stays fast. As written it runs in well under a
   second.
