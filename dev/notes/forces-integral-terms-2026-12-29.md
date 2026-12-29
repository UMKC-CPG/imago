# The Force Terms That the Derivative Integrals Serve

Date: 2026-12-29. Covers the discussion and test of 2026-12-27 to
2026-12-29. A working note: nothing here is binding. It records the
second topic of the theory discussion that follows VISION Goal 10
(forces and stress); the first is
`forces-energy-hamiltonian-pair-2026-12-27.md`. Decisions the
programmer made are marked DECIDED; everything else is observation
or proposal. The task entries are in `todo/forces-and-stress.md`.

Lengths are in Bohr and energies in Hartree throughout. The test
program and its output are under
`jobs/claude/force_derivative_integrals/`.

## 1. The Five Terms

The density matrix says how much each pair of basis functions
contributes to the electron density. The energy-weighted density
matrix is built the same way with one extra factor for each state:
that state's own eigenvalue (section 4).

| # | Multiplied together | Derivative routine | Atoms |
| --- | --- | --- | --- |
| 1 | density matrix, kinetic energy | `dkinetic2CIntg` | two |
| 2 | energy-weighted density matrix, overlap | `momentum2CIntg` | two |
| 3 | density matrix, screened nucleus | `dnuclear3CIntgCB` | three |
| 4 | density matrix, fitted potential | `delectron3CIntgCB` | three |
| 5 | fitted coefficients, potential overlap | closed form | two |

Term 5 multiplies the coefficients of the fitted potential, the
coefficients of the fitted charge and the derivative of the overlap
of two Gaussians of the potential.

A two-atom integral has a first basis function on one atom (A) and
a second on another (B). A three-atom integral has in addition one
Gaussian of the fitted potential, or one screened nucleus, on a
third atom (C). The force needs the derivative with respect to the
position of every atom involved.

Terms that need no basis-function integral (the electrostatic
operators between fitted charges, the exchange-correlation mesh) and
the effect of core orthogonalization are later topics.

## 2. The Test of the Existing Routines

The generator `osrecurintg.py` produces routines for the derivative
with respect to B only. `derivativeIntegralTest.f90` compares them
with finite differences of the ordinary integral routines that the
SCF cycle already relies on, evaluated at displaced centres. It
uses no formula of the dissertation and none of the generator's own
numerical integration. It covers every pair of angular momenta from
s-s to f-f, five arrangements of the centres (all separate; A = B;
A = B = C; A = C; sharp basis functions with a broad potential
Gaussian far away) and 200 random draws of each.

| Integral | Centre | How obtained | Worst error | Sign |
| --- | --- | --- | --- | --- |
| Overlap | B | `momentum2CIntg` | 3.3e-11 | minus |
| Kinetic | B | `dkinetic2CIntg` | 4.8e-11 | plus |
| Potential Gaussian | B | `delectron3CIntgCB` | 1.0e-10 | plus |
| Potential Gaussian | A | exchange, transpose | 9.8e-11 | plus |
| Potential Gaussian | C | minus (A + B) | 2.0e-11 | plus |
| Screened nucleus | B | `dnuclear3CIntgCB` | 1.0e-10 | plus |
| Screened nucleus | A | exchange, transpose | 1.6e-10 | plus |
| Screened nucleus | C | minus (A + B) | 1.6e-10 | plus |

The error is the largest absolute difference in a block of
integrals divided by the largest derivative in that block. The
figures are at the accuracy of the finite difference itself. With
the opposite sign every check gives 2.0.

What the test settles:

- The four routines are correct for every angular momentum.
- **A by exchange.** Calling a routine with the two basis functions
  exchanged and transposing the result gives the derivative with
  respect to A.
- **C by invariance.** Moving all three atoms together changes
  nothing, so the derivative with respect to C is minus the sum of
  the other two.
- **`momentum2CIntg` returns minus the derivative of the overlap
  with respect to B.** That is the right convention for a momentum
  matrix element, which differentiates with respect to the
  electron's coordinate. The other three routines return plus the
  derivative with respect to B.
- The Boys function supplies enough orders for the f-f derivative
  of the nuclear integral (the concern behind BUG-014).
- The unresolved "FIX: Check" comments of `osrecurintgnum.py` lie
  in the generator's numerical test formulas, not in the analytic
  routines.

## 3. Rulings

- DECIDED (2026-12-29): each derivative integral is multiplied by
  the density matrix as it is computed, inside the loop over pairs
  of atoms, and added to the force on each atom involved. Nothing
  the size of a matrix is stored. This replaces the stored force
  matrices of `forces.F90`, which cannot attribute a three-atom
  integral to the atom of the potential site. The loop needs the
  density matrix arranged by pair of atoms and by the copy of the
  cell that the second atom sits in; the engine holds it by
  k-point, so the conversion is new code. The arrangement is to be
  designed with the repeated use of the force in relaxation and
  molecular dynamics in view (section 5).
- DECIDED (2026-12-29): the derivative with respect to A is taken
  first by calling the existing routine twice. A generated routine
  that returns both derivatives and shares the intermediate
  quantities follows later and is checked and timed against the
  first.
- DECIDED (2026-12-29): the generator gains a separately named
  routine for the derivative of the overlap, with the sign
  convention of the other three. `momentum2CIntg` stays as it is
  for the optical code.
- DECIDED (2026-12-29): the generator's options for a direct
  derivative with respect to C are left as they are, the
  non-working nuclear ones included (BUG-013 stays open). They are
  not needed for correctness, and may be returned to later if a
  direct derivative proves faster than two calls and a subtraction.
- DECIDED (2026-12-29): correctness first, then efficiency.
  Efficiency options seen along the way are written down, and taken
  at once only where that is not out of the way.

## 4. The Weight on the Overlap Derivative

Each occupied state n is a combination of basis functions with
coefficients c(n), has an eigenvalue e(n) and holds f(n) electrons.
When an atom moves, the basis functions on it move with it. The
part of the force that comes from that motion is, for each state,

    -2 f(n) Re Sum c*(n,i) c(n,j) < d(basis i)/dR | H - e(n) | basis j >

It has two pieces:

- The piece with H. Summed over the states it is the density matrix
  times the derivatives of the Hamiltonian's integrals: terms 1, 3
  and 4.
- The piece with e(n). Summed over the states it is the derivative
  of the overlap times

      W(i,j) = Sum over n of f(n) e(n) c*(n,i) c(n,j),

  the energy-weighted density matrix: term 2, with the opposite
  sign to the first piece.

Each state carries its own eigenvalue. The dissertation's equation
91 has one energy E for everything, and the existing code followed
it: `computeForceIntg` forms (Hamiltonian derivative) minus
2 x (total energy) x `momentum2CIntg` and multiplies the whole by
the plain density matrix. Three things are wrong with that term:

- **The weight.** The total energy of the cell stands where each
  state's eigenvalue belongs. In water the total energy is -17.1
  and the valence eigenvalues lie between about -1 and -0.3.
- **The sign.** `momentum2CIntg` is minus the derivative of the
  overlap (section 2) and was used without a change of sign.
- **The factor of two.** It multiplies the overlap part alone
  (`forces.F90:711`), and the density matrix that the sum is then
  multiplied by has had its transpose added (`forces.F90:914`),
  which doubles both parts. Whether the two doublings together are
  consistent was not worked out, since the term is to be replaced.

How the correct weight enters the new work:

- W is accumulated where the density matrix is, in
  `makeValenceRho`, from the same eigenvectors and occupations with
  the eigenvalue as one more factor, and only on an iteration that
  computes a force. It costs one more matrix product for each
  k-point.
- Partial occupations (metals, thermal smearing) enter through
  f(n) with no change of form.
- A free check: the trace of W with the overlap matrix is the sum
  of the occupied eigenvalues, which the engine already prints.
- DESIGN 9.6 keeps a force-computing iteration on the serial path.
  The accumulation of W belongs on the dealt path as well.
- W and the density matrix above are over all basis functions, the
  core ones included. The engine's density matrix is over the
  valence functions after orthogonalization to the core. Whether
  the expression above then holds unchanged is the open derivation
  of the core-orthogonalization topic.

## 5. The Force Inside a Relaxation or Molecular-Dynamics Run

The sequence for each geometry is: ordinary integrals, SCF cycle,
force integrals, move the atoms. The force integrals need the
converged density matrix, so they cannot be done earlier; the
ordinary integrals depend on the positions, so they cannot be kept.

Efficiency options seen so far. None is measured, and none is to be
taken before the force is correct.

1. **Start each SCF cycle from the last geometry's result.** The
   fitted potential is a set of coefficients on atom-centred
   Gaussians, so it moves with the atoms and is a good first guess.
   Fewer iterations per geometry. In molecular dynamics the guess
   can be extrapolated from the last few steps.
2. **Keep the engine running across geometries.** At present each
   run is a separate program launch that reads its input and
   rebuilds its lattice sums, mesh and lists. An outer loop over
   geometries inside the engine, or the engine kept alive by a
   driver, saves that. This is an ARCHITECTURE question: who owns
   the loop over geometries. VISION Goal 4 and ARCHITECTURE 9
   already give it to ASE, through the calculator `ase_imago.py`.
   DECIDED (2026-12-29): molecular dynamics stays with ASE and
   its development is held until later; relaxation is the nearer
   need.
3. **Recompute only what moved.** When one atom is displaced (a
   finite-difference phonon calculation), only the integrals that
   involve that atom change. In relaxation and molecular dynamics
   every atom moves and this does not apply.
4. **Compute forces only on atoms that symmetry does not relate**,
   and obtain the rest by the symmetry operations.
5. **The combined derivative routine** of section 3.
6. **Share work between an integral and its derivative.** The two
   are built from the same intermediate quantities, but one is
   needed before the SCF cycle and the other after it. Sharing
   would mean storing the derivatives, which section 3 rules out,
   or storing only the cheap shared factors for each pair of
   primitive Gaussians.
7. **Match the SCF convergence to the force accuracy wanted.** The
   error of the energy is second order in the error of the density
   but the error of the force is first order, so a force needs a
   tighter convergence than an energy. A user-chosen force
   precision (VISION Goal 10) should set the SCF limit, not the
   reverse.
8. **Skip integrals that cannot matter.** A derivative integral
   multiplied by a negligible element of the density matrix can be
   skipped before it is computed, because the density matrix is
   known when the force loop runs. The ordinary integrals have no
   such test available.

Expected cost, to be measured: the force loop visits the same
triples of Gaussians as the three-atom integral stage of the setup,
with two routine calls for each and three components, so its cost is
of the order of that stage and not small beside it. It runs once for
each geometry, not once for each SCF iteration.
