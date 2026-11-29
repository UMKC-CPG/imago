## 15. Electric Polarization by the Berry-Phase Method

*Serves VISION Goal 8. Module placement is ARCHITECTURE 14.
This section is written from three sources, in this order of
authority: the theory (King-Smith & Vanderbilt, PRB 47, 1651,
1993; Resta, Rev. Mod. Phys. 66, 899, 1994), the engine the
calculation attaches to (15.13 is the inventory of that seam),
and the implementation that predates this chain (15.14 sorts
it into what is kept, repaired and replaced).*

*Status of the mathematics: every relation below was derived
on paper against the conventions read from the source. None
has yet been confirmed by a run. 15.15 lists the checks that
do that, and no polarization is to be reported as physics
until they pass.*

### 15.1 What Is Computed

The macroscopic polarization of an insulating crystal is the
sum of a part from the ions and a part from the electrons:

```
P = P_ion + P_el
```

The ionic part is a plain sum over point charges (15.10). The
electronic part cannot be obtained the same way. In a periodic
crystal the electrons are spread through every cell, and the
average position of an electron -- which is what a dipole
moment needs -- depends on where the boundary of the cell is
drawn. The modern theory of polarization replaces that
ill-defined average with a quantity that is well defined: the
phase that the occupied states accumulate as the wave vector k
is carried once across the Brillouin zone along a straight,
closed line. Such a line is called a string here. For each of
the three reciprocal-lattice directions the Brillouin zone is
covered by a bundle of parallel strings, one starting at each
point of the mesh in the plane across that direction.

The calculation therefore has four parts:

1. For every pair of neighbouring k-points on a string, a
   matrix of overlaps between the occupied states at the one
   k-point and at the other (15.3 to 15.7).
2. For every string, the phase of the product of those
   matrices around the string (15.8).
3. For every direction, one phase obtained by averaging over
   the strings of that direction (15.9).
4. The conversion of the three phases to a polarization
   vector, and the addition of the ionic part (15.10).

### 15.2 Conventions Taken From the Engine

Everything below depends on five conventions that the engine
already has. Each was read from the source at the place named.

**Bloch sums.** A basis function at wave vector k is built
from an atomic orbital and its copies in the other cells:

```
b_mu(k; r) = sum over lattice vectors D of
             exp(+i k.D) * phi_mu(r - tau_mu - D)
```

where tau_mu is the position of the atom that carries orbital
mu. The phase depends on the lattice vector D only, not on the
atomic position (`phaseFactor`, `kpoints.f90:678`, applied to
the second atom of each pair in `intgSaving.F90`). Two
consequences are used repeatedly: adding a reciprocal lattice
vector G to k leaves every Bloch sum unchanged, because
exp(i G.D) = 1; and the complex conjugate of b_mu(k) is
b_mu(-k), because the atomic orbitals are real.

**Real atomic orbitals.** The angular parts are the real
spherical harmonics listed at the head of `KOverlap2CIntg`,
and the radial parts are real Gaussians.

**The valence basis is orthogonalized to the core, k-point by
k-point.** With O(k) the matrix of overlaps between core and
valence Bloch sums at k (`coreValeOL(:,:,k)`), the basis in
which the secular equation is solved is

```
v'_mu(k) = v_mu(k) - sum over core c of  c(k) * O(k)_c,mu
```

**Eigenvectors.** The array `valeVale(:,n,spin)` read back
from the file holds the coefficients C(k)_mu,n of state n in
that orthogonalized basis.

**The mesh and the step.** The MTOP mesh is uniform, with
N_a points along reciprocal axis a at fractional positions
(m + shift)/N_a for m = 0 .. N_a - 1 (`kpoints.f90:985-992`).
Neighbouring points on a string along axis a differ by the
step

```
b_a = recipVectors(:,a) / N_a
```

and N_a steps make one full reciprocal lattice vector.

### 15.3 The Overlap Between Neighbouring K-Points

The quantity the method needs is the overlap between the
cell-periodic parts of two states at neighbouring k-points. A
Bloch state is psi_n(k; r) = exp(i k.r) * u_n(k; r) with u
having the periodicity of the lattice. For a step b from the
k-point k' to the k-point k = k' + b, per unit cell,

```
M(k',k)_m,n = < u_m(k') | u_n(k) >
            = < psi_m(k') | exp(-i b.r) | psi_n(k) >
```

Expanding both states in the basis of 15.2 gives

```
M(k',k) = C(k')^H * T(k',k) * C(k)

T(k',k)_mu,nu = < v'_mu(k') | exp(-i b.r) | v'_nu(k) >
```

where ^H is the conjugate transpose, the rows of T belong to
the earlier k-point k' (the bra) and the columns to the later
k-point k (the ket). T is called the k-overlap. Only the
occupied columns of the two eigenvector arrays are used, so M
is a square matrix whose size is the number of occupied
states.

**The k-overlap is not Hermitian.** This is the fact the
existing implementation lost, so it is shown here in the
simplest case. Take one atom at position tau with one s
orbital, and keep only the term in which both orbitals sit on
that atom:

```
< phi(r - tau) | exp(-i b.r) | phi(r - tau) >
      = exp(-i b.tau) * (a real positive number)
```

A Hermitian matrix has real diagonal elements. This one has
the phase exp(-i b.tau) on its diagonal, and that phase is
exactly where the position of the charge enters the
calculation. Forcing the matrix to be Hermitian discards the
information the method exists to extract. For a general pair
of orbitals the correct relation between the two triangles is
given in 15.6; it is not conjugate transposition.

**As the step goes to zero the k-overlap becomes the ordinary
overlap matrix,** and M becomes C^H S C, which is the identity
on the occupied states. This is the first known-answer check
of 15.15.

### 15.4 The Filing Convention

Each stored k-overlap matrix belongs to two k-points and is
filed under one index. The convention, which is part of the
file format (ARCHITECTURE 14.2):

```
dataset (k, axis a)  holds  T(prev_a(k), k)
```

where prev_a(k) is the k-point one step before k on its
string along axis a, the first point of a string taking the
last point as its predecessor. In words: the matrix filed
under a k-point connects that k-point, as the ket, to its
predecessor, as the bra.

The existing code already behaves this way, though it never
says so. The integral routine applies exp(+i k.D) with k the
filing index, and with the Bloch sums of 15.2 that phase is
the correct one when k is the ket. The consumer reads the
matrix at the later of its two k-points (`mtop.F90:281`),
which agrees. This convention is kept.

### 15.5 The Last Link of a String

A string along axis a has N_a k-points and N_a links. The last
link leads from the last k-point back to the first, and the
two differ not by one step but by one step minus a whole
reciprocal lattice vector G. It is natural to ask whether
that link needs a different matrix, computed with b + G in
the operator (`dev/campaigns/debug.md` BUG-010 records the question).
It does not, and the reason is short.

The state the last link must reach is the one at k_first + G,
which lies one true step beyond k_last. A Bloch state at
k_first + G is the same function as the Bloch state at
k_first; only the way it is split into a plane wave and a
periodic part changes: u(k_first + G) = exp(-i G.r) *
u(k_first). Therefore

```
< u_m(k_last) | u_n(k_first + G) >
   = < psi_m(k_last) |
       exp(+i k_last.r) exp(-i (k_first + G).r)
     | psi_n(k_first) >
   = < psi_m(k_last) | exp(-i b.r) | psi_n(k_first) >
```

because k_first + G - k_last = b. The operator is the same
exp(-i b.r) as on every other link. The Bloch sums at k_first
are unchanged by adding G (15.2), so the matrix is the lattice
sum with phase exp(+i k_first.D), which is exactly what the
ordinary dataset filed under k_first already holds, and the
eigenvectors are the ones already stored for k_first.

So the last link uses the ordinary dataset of its ket k-point
and the ordinary eigenvectors, and the predecessor rule of
15.4 covers it without a special case. There is one family of
datasets and one integral pass. Adding G to the step for this
link would change the operator to exp(-i (b + G).r), which is
wrong for this convention.

**The numerical confirmation** is check 6 of 15.15 on a mesh
with one k-point along the direction, where every string is
its last link alone. In zincblende SiC, translated rigidly by
0.03 of the first lattice vector with four occupied states,
each of the sixteen strings changes its phase by 0.75398224,
which is 2 pi * 4 * 0.03 to every printed digit. A last link
built with b + G would have given a different change.

### 15.6 Assembling the K-Overlap From Atom Pairs

Write the full set of Bloch sums, valence and core together,
as w_mu(k), and let

```
I_ij(D)  =  the matrix over the orbitals of atoms i and j of
            < phi_alpha(r - tau_i) | exp(-i b.r) |
              phi_beta(r - tau_j - D) >
```

with rows over the orbitals alpha of atom i and columns over
the orbitals beta of atom j, atom j displaced by the lattice
vector D. These are the primitive integrals that
`KOverlap2CIntg` produces, contracted with the radial
coefficients. The block of the unprojected k-overlap that
connects atom i (bra) to atom j (ket) is then

```
U_ij(k) = sum over D of  exp(+i k.D) * I_ij(D)          (A)
```

with k the ket k-point, which is the filing index.

**The reference form: every ordered pair.** The atom loops run
over all i and all j. Each ordered pair (i,j) fills its own
block from (A) and no other block. Nothing is conjugated,
transposed or copied. Each block carries four sub-blocks --
valence-valence, core-valence, valence-core and core-core --
and each is stored as computed. This costs twice the integrals
of a Hermitian matrix, and it is the form coded first, because
it is correct by inspection and everything else can be checked
against it.

**The half-cost form: each unordered pair once.** The pair
loop of the existing code, which visits each pair with j >= i
once, is the right skeleton for this, and it is retained. What
has to change is the single rule by which the second block is
obtained from the first. Start from the definition of the
block with the atoms in the other order and shift the
integration variable by D:

```
I_ji(D)_beta,alpha
   = < phi_beta(r - tau_j) | exp(-i b.r) |
       phi_alpha(r - tau_i - D) >
   = exp(-i b.D) * < phi_beta(r - tau_j + D) | exp(-i b.r) |
                     phi_alpha(r - tau_i) >
   = exp(-i b.D) * I_ij(-D)_alpha,beta
```

The last line uses only that the orbitals are real, so that
the two of them may be written in either order. Summing over
D with the phase of (A), and renaming -D as D:

```
U_ji(k) = sum over D of
          exp(-i prev(k).D) * transpose( I_ij(D) )      (B)
```

where prev(k) is the predecessor of 15.4, and k - b may be
replaced by prev(k) even on the last link because the two
differ by a reciprocal lattice vector.

So the second block comes from the same primitive integrals,
with two differences from the first: the phase is the complex
conjugate of the predecessor's phase factor, and the matrix
over orbitals is transposed but NOT conjugated. For i = j, (A)
gives the block directly and nothing further is done.

The rule the existing code uses instead is

```
existing:  U_ji(k) = sum over D of
           exp(-i k.D) * conjugate transpose( I_ij(D) )
```

which differs from (B) in both respects -- the k-point and the
conjugation -- and additionally overwrites the i = j block
with its own conjugate transpose.

The half-cost form needs one extra accumulation per pair (the
same integrals summed a second time with a second set of
phase factors) and the predecessor table at the integral
stage. It is coded second, after the reference form, and
accepted only when the two agree to rounding on a system with
several atoms of more than one element and a mesh that is not
symmetric between the axes (check 5 of 15.15).

**The lattice origin shift.** The integral routines measure D
from the lattice vector L that brings atom j nearest to atom
i, and multiply the finished block by exp(+i k.L)
(`kPointLatticeOriginShift`). In (A) that is simply part of D.
In (B) the corresponding factor is exp(-i prev(k).L).

### 15.7 Projecting Out the Core

Substituting the orthogonalized functions of 15.2 into the
definition of T in 15.3, with the bra at k' = prev(k) and the
ket at k, and writing the four sub-blocks of the unprojected
matrix as U^vv, U^cv (core rows, valence columns), U^vc
(valence rows, core columns) and U^cc:

```
T(k',k) = U^vv
        - O(k')^H * U^cv
        - U^vc * O(k)
        + O(k')^H * U^cc * O(k)
```

Two features distinguish this from the projection of a
Hermitian matrix, and both follow from the matrix connecting
two k-points:

1. **The projection on the left uses the predecessor's
   core-valence overlap, O(k'), and the one on the right uses
   O(k).** The valence functions at the two k-points are
   orthogonalized to two different sets of core Bloch sums.
2. **U^vc is a matrix in its own right.** For a Hermitian
   operator it is the conjugate transpose of U^cv and need
   not be stored. Here it is not, so it is assembled from the
   atom pairs like the other three sub-blocks and kept in an
   array of its own.

As the step goes to zero, U^cv and U^vc become O and O^H, the
two k-points coincide, and the expression reduces to the
projection the engine already applies to the ordinary overlap
(`integrals.F90:4318-4327`).

**The approximation that is available, named.** Using O(k) on
both sides removes the need for the predecessor's slab at the
integral stage (ARCHITECTURE 14.6). The error is of first
order in the step and is expected to be small where core and
valence orbitals overlap little between neighbouring atoms,
but it has not been measured. Under VISION Goal 8 it may be
adopted only after it has been compared with the exact form
above on a small system. The exact form is what is specified
and coded first.

### 15.8 The Phase of One String

For a string with k-points k_1 .. k_N along axis a, and with
k_(N+1) meaning k_1:

```
for each link j = 1 .. N:
    T_j = dataset (k_(j+1), a)          the filing rule, 15.4
    M_j = C(k_j)^H * T_j * C(k_(j+1))   occupied columns only

phase(string) = - sum over j of  argument( det M_j )
```

reduced to the interval from -pi to +pi. The sign is fixed by
the simplest case: one electron sitting at position x along a
cell of length a gives M_j = exp(-i b x) on every link, a sum
of arguments equal to -2 pi x / a, and so a phase of
+2 pi x / a, which 15.10 turns into the dipole of a charge -e
at x.

**The contraction.** M_j is formed as two matrix products: W =
T_j times the occupied columns of C(k_(j+1)), then M_j = the
occupied columns of C(k_j), conjugate transposed, times W. The
existing code instead builds, for every pair of occupied
states, a full square matrix from the two coefficient vectors
and sums it element by element against the k-overlap. That is
slower by a factor of the number of occupied states, and it
attaches the coefficients to the wrong indices: it evaluates
C(k_j)^H * transpose(T_j) * C(k_(j+1)), the coefficients of
the bra multiplying the ket index of the k-overlap. For a
matrix that is not symmetric that is a different number.

**The determinant.** M_j is factored by LU decomposition with
row exchanges (`zgetrf`). Its determinant is the product of
the diagonal elements of the upper factor, times -1 for every
row exchange that actually moved a row. Only the argument is
needed, so it is accumulated as a sum:

```
argument( det M_j ) = sum over i of argument( U_ii )
                    + pi * (number of i with ipiv(i) /= i)
```

In this form the product of the magnitudes is not needed.
Each diagonal element is smaller than one in magnitude, and
for a few thousand occupied states their product can fall
below the smallest representable number; a sum of arguments
cannot.

The existing routine squares the determinant, which hides the
missing sign of the row exchanges but doubles the phase. Its
prefactor already contains the factor of two for double
occupancy (15.10), so the electronic part came out twice too
large. The squaring is removed and the sign is counted.

**How the phase is accumulated around a string, and why.**
There are three ways to combine the links of a string, equal
in exact arithmetic up to a multiple of 2 pi:

```
A   multiply the matrices M_j together around the string,
    then take the determinant of the product once
B   take the determinant of each M_j, and multiply the
    determinants together
C   take the argument of each determinant, and add the
    arguments
```

The code uses C, with one refinement: after each link the
running sum is reduced by whole turns into the interval from
-pi to +pi. The choice between the three is one of rounding
accuracy and of robustness, and it was made by measurement
(check 11 of 15.15), not by argument. Each link matrix the
engine formed was accumulated by all three forms in double
precision and again in quadruple precision, and the
quadruple result was taken as the reference. Worst error in
radians, along the direction with the long strings:

```
case                                    A       B       C
SiC 12x12x12   ( 4 states,  12 links)  2e-15   3e-15   2e-14
SiC 1x1x400    ( 4 states, 400 links)  1e-15   2e-15   1e-14
KNbO3 1x1x64   (18 states,  64 links)  2e-15   7e-15   6e-14
SiC 54 atoms   (108 states,  4 links)  4e-13   1e-12   1e-12
KNbO3 40 atoms (144 states,  8 links)  7e-14   3e-12   2e-12
random links, 4 states, 10000 links    2e-14   2e-12   7e-11
random links, 20 states, 10000 links   4e-10   1e-11   9e-10
random links, 100 states, 1000 links   1e-12   5e-10   2e-10
```

The C column is the plain sum, without the reduction. What
the measurement shows:

- Every error is many orders of magnitude below the error of
  the method itself, which comes from the finite mesh and is
  1e-3 of a turn or more (check 9). No choice among the three
  can change a result.
- The plain sum loses accuracy in proportion to the length of
  the string, because the sum of many angles grows large and
  a large number holds fewer digits after the decimal point.
  Reducing the running sum after each link removes that
  growth: with few occupied states it brings C to about
  1e-14, within a small factor of A.
- With many occupied states the error is set by the LU
  factorization of each link matrix, which B and C share, and
  the reduction changes nothing. A is better there because it
  factors once per string.
- A is the most accurate on every real system measured. It is
  not chosen because it is the form exposed to failure on
  large systems: the product of many matrices, each slightly
  less than unitary, can become singular to rounding, and it
  costs a matrix product per link. B multiplies magnitudes
  that are each below one and can fall below the smallest
  representable number. Neither failure occurred in the
  measurement, which reached 144 occupied states; both are
  possible in principle for thousands. A sum of angles cannot
  fail in either way.

So C is kept for robustness, at an accuracy that is ample,
and A and B are not computed.

**A diagnostic worth keeping.** The magnitude of det M_j is
one for an infinitely fine mesh and falls as the mesh
coarsens. Its logarithm, the sum of ln |U_ii|, costs nothing
extra. The smallest value over all links of a direction is
recorded as a measure of whether the mesh is fine enough
(15.11).

**A singular link.** If a diagonal element of the upper factor
vanishes, the occupied states at the two k-points do not span
overlapping spaces. The run stops with a message naming the
two k-points. This is what a metal or a far too coarse mesh
produces.

### 15.9 Combining the Strings of One Direction

The phase of a direction is the average of the phases of its
strings. The difficulty is that each string's phase is an
angle, known only up to whole turns of 2 pi, and an average of
angles is not meaningful until every angle has been placed on
the same turn.

An example with two strings shows the problem. Suppose their
phases are really 3.0 and 3.3. The second lies beyond pi, so
it is reported as 3.3 - 2 pi = -2.98. The plain average of 3.0
and -2.98 is 0.01, which is wrong; the right answer is 3.15,
or equally -3.13. The two strings agree closely with each
other. It is only the bookkeeping of turns that separates
them.

The rule adopted is to make the strings agree WITH EACH OTHER,
and to use nothing else:

```
x = sum over strings of cos( phase_s )
y = sum over strings of sin( phase_s )
centre = atan2( y, x )

for each string:
    add or subtract 2 pi until  |phase_s - centre| <= pi

phase(direction) = average of the adjusted phase_s
coherence        = sqrt( x*x + y*y ) / (number of strings)
```

The centre is the direction in which the strings point on
average when each is drawn as an arrow on a circle. It does
not depend on the order of the strings or on which one is
taken first. In the example it is 3.15, both strings are
placed within 0.15 of it, and the average is right.

The coherence is one when all strings have the same phase and
falls toward zero as they scatter around the circle. It is
reported for every direction. A low value means the strings
do not agree and the average should not be trusted; the cure
is more strings, that is a finer mesh across the direction.

**What this replaces, and why.** The existing routine places
each string, separately, as near as it can to a target
computed from the positions of the ions, and then looks for
the largest gap between sorted phases and moves everything on
one side of it by a whole turn. Three things are wrong with
that. A target taken from the ions is a statement about which
answer is wanted, and the two strings of the example are
split by it whenever they happen to straddle the point
opposite the target. The second step always moves one group,
even when all the strings were already together, which breaks
a good set. And it compares a target measured in units of
length with phases measured in radians.

The wish behind the target -- to print the value nearest to
zero total polarization -- is reasonable, and it is kept, but
as a single choice made once for the finished total (15.10)
and not string by string.

**The strings are a result in their own right, not only a
means to an average.** The phase of one string is, apart from
a factor, the summed position along the direction of the
electrons that belong to that line of k-points. How it varies
from string to string is physics: it shows how the centre of
the electronic charge depends on the wave vector across the
direction, and it decides how many strings the average needs.
So the phases, once placed on the same turn, are kept and
described, not just averaged. For every direction and spin
channel the run reports

```
number of strings
mean                          the phase of the direction
standard deviation            scatter about the mean
smallest and largest phase
coherence                     defined above
```

and, when asked (15.11), the whole table of strings: for each
one its position in the mesh across the direction, its phase
as first computed, the number of whole turns added, and its
phase as placed. The standard deviation and the coherence say
related things in different units. The coherence is the right
test of whether the strings agree at all, because it does not
depend on the placing; the standard deviation is the more
readable number once they do.

The statistics are taken over strings that carry equal weight,
which is right for the uniform, unreduced mesh this
calculation always uses (ARCHITECTURE 14.1).

**An option kept for later: a centre taken from the ions.**
Not implemented in the first version, and recorded here so
that it can be explored. In place of the centre computed from
the strings themselves, the centre could be the phase at which
the electronic part of that direction would exactly cancel the
ionic part:

```
centre_a = 2 pi * (fraction of P_ion along direction a,
                   in units of f * Q_a)
```

with f and Q_a as in 15.10. Every string would then be placed
within half a turn of that value, and the total would come
out near zero by construction. What speaks for it: it ties
the choice of turn to something physical and fixed by the
structure alone, so two calculations on the same structure
with different meshes are certain to land on the same member
of the lattice of values, and along a sequence of slightly
different structures the printed values would tend to follow
one another without jumps. What speaks against it: the
strings of a strongly polar or poorly converged system can
lie on both sides of the point opposite the centre, and are
then separated by a whole turn although they agree with each
other, which is the failure the present rule was chosen to
avoid; and the ionic part depends on the periodic image at
which each atom is recorded, so the centre moves when an atom
is written one cell over. A fair trial would compute both
centres on the same strings and report where they place any
string differently. The table of strings above is what makes
that trial possible without new code in the integral stage.

### 15.10 From Phases to a Polarization

**The electronic part.** With V the cell volume, R_a the
real-space lattice vector of direction a, and f the number of
electrons each occupied state holds (2 without spin
polarization; 1 with it, the two spin channels being computed
separately and added):

```
P_el = - (f * e / V) * sum over a of
         ( phase_a / (2 pi) ) * R_a
```

per spin channel. The existing prefactor, phase / pi / spin,
is this same expression.

**The ionic part.**

```
P_ion = (e / V) * sum over atoms i of  Z_i * tau_i
```

with Z_i the nuclear charge less the number of core electrons
of atom i (`computeIonicMoment`). Counting the core electrons
with the nucleus is not a further approximation. The core
states of this method are atomic orbitals fixed to their atoms
and fully occupied, so their charge is centred on the nucleus
exactly.

**The quantum.** Moving one electron, or one ion of unit
charge, by a whole lattice vector changes nothing physical and
changes P by

```
Q_a = e * R_a / V
```

for each direction. The polarization is therefore one member
of a lattice of equally valid values spaced by the three Q_a.
Two things in the calculation move the answer by such amounts:
the turn on which each direction's phase was placed, and the
periodic image at which each atom's position happens to be
recorded. The second can move the answer by an odd multiple of
Q_a even without spin polarization, so the spacing used for
reduction is always Q_a, never 2 Q_a.

This is a choice, and the other choice is defensible. Without
spin polarization the electronic part alone is uncertain by
2 Q_a, because each occupied state holds two electrons and
one turn of its phase moves both. Some codes report that
larger spacing. Q_a is selected here because it is the
spacing of the total, ions included, and the total is what is
printed and compared between structures. The output states
which spacing was used (15.11).

**The printed value.** The total is expressed along the three
lattice directions, and along each direction the member of the
lattice nearest zero is chosen. That is a convention for
printing, applied once, to the total. The physical quantity is
the difference of P between two structures joined by a
continuous deformation, and a user forming such a difference
may need to add a multiple of Q_a to keep the sequence
continuous. The output gives what is needed to do that (15.11).

**Units.** The lengths are in bohr and e is carried as a count,
so the expressions above are in electrons per square bohr.
With the engine's constants (`eCharge` in units of 1e-19 C and
`bohrRad` in units of 1e-10 m) the conversion to coulombs per
square metre is multiplication by eCharge * 10 / bohrRad**2,
as the existing code has it.

### 15.11 Scope, Occupations and Output

**Insulators only.** The method needs the same number of
occupied states at every k-point. That number is taken, for
each spin channel separately, from the occupations that
`populateStates` computes, and the run stops with a message if
any k-point disagrees with the first. The existing code counts
on the sum over spins, which assumes the two channels hold
equal numbers; a magnetic insulator does not.

**Both entry points.** `-scfmtop` and `-mtop`, as in
ARCHITECTURE 14.1.

**Output, and showing how the answer is built.** This
calculation is taught as well as used, and a student learns
it by seeing the answer assembled from its parts. The output
is therefore organized in three layers, the first always
present and the other two requested by name through the
facility of ARCHITECTURE 12. The two names, `detail` and
`trace`, are general categories of that facility and not
names for this property: `detail` means how a result is built
from its parts, and `trace` the step-by-step record behind
it, for whichever stage of the engine prints under them.

1. *Always, in the log.* For each direction and spin channel:
   the statistics of 15.9 and the smallest determinant
   magnitude of 15.8. Then the assembly of the result, one
   line per step: the phase of each direction, the electronic
   part it gives, the ionic part, the total before reduction,
   the multiples of the quantum removed, and the total as
   printed. A reader can follow the arithmetic of 15.10 with
   a calculator.
2. *On request (`detail`), the strings.* The table of 15.9,
   one row per
   string, and the ionic part atom by atom: each atom's
   charge, position and contribution. This is the layer that
   shows a polarization being built from lines across the
   Brillouin zone and from point charges.
3. *On request (`trace`), the links.* For each link of each
   string: the
   two k-points, the argument and the magnitude of the
   determinant of its matrix, and the running sum of
   arguments. This shows the phase of a string accumulating
   step by step, and it is long.

The output file receives the result in a form meant to be
read by a person and parsed by a script:

- the electronic part of one spin channel, the ionic part and
  the total, each as a Cartesian vector, in electrons per
  square bohr and in coulombs per square metre;
- the three quantum vectors Q_a in the same units;
- the total along the three lattice directions as fractions
  of the corresponding quantum.

One such file is written per spin channel, which is the
engine's convention for every property: a spin-polarized run
writes two, and `imago.py` stores them under its spin-up and
spin-down names. Each file carries the electronic part of its
own channel. The ionic part, the total and the quanta do not
belong to a channel, and are repeated identically in both, so
that either file can be read on its own. No other file is
written (ARCHITECTURE 14.5).

### 15.12 Cost

With N_k k-points, valence dimension n and N_occ occupied
states:

- integral stage: the pair integrals of a Hermitian two-centre
  matrix, doubled in the reference form of 15.6 and not
  doubled in the half-cost form; the projection of 15.7 at
  each k-point and direction, of order n*n*(core dimension);
- memory at the integral stage: with c the core dimension,
  48 bytes * (n + c) * (n + c) * N_k, all k-points and
  directions held at once. That is the four blocks together
  -- valence-valence, core-valence, valence-core and
  core-core -- at 16 bytes per complex number and three
  directions. The half-cost form adds a second accumulator
  for one atom pair at a time, which is small beside this.
  The layout is accepted for the first version and recorded
  as a known limit (ARCHITECTURE 14.7);
- polarization stage: for each of the 3 * N_k links, two
  matrix products of order n * n * N_occ and one factorization
  of order N_occ cubed, plus the reading of one k-overlap
  matrix and two sets of eigenvectors.

### 15.13 Seam Inventory

For every quantity the calculation consumes or produces: where
it lives, who allocates it, who fills it, and when. Where an
entry says something was not traced, that is the limit of
what was read.

```
Quantity             Lives in / allocated by / filled by / when
-------------------  ------------------------------------------
kPoints(3,Nk)        O_KPoints; initializeKPointMesh, from the
  Cartesian            MTOP branch of initializeKPoints; before
                       any integral.
numAxialKPoints(3)   O_KPoints; set from numAxialMTOP_KP in the
                       same branch (kpoints.f90:1245, :1252).
recipVectors(3,3)    O_Lattice; set with the lattice at start.
                       The step is recipVectors(:,a)/N_a.
phaseFactor          O_KPoints; computePhaseFactors allocates
  (Nk,numCellsReal)    and fills exp(+i k.D) for every k-point
                       and lattice vector; called from
                       initializeKPoints (kpoints.f90:1407).
mtopKPMap(3,Nk)      O_KPoints; makeMTOPIndexMap, in the MTOP
                       branch; the k-points of each string in
                       walking order, for each direction.
prevKPoint(Nk,3)     O_KPoints; built beside mtopKPMap and
  predecessor table    from the same loops: prev_a(k) of 15.4.
                       Consumed by the integral stage (15.6
                       form B, and 15.7).
coreValeOL           O_Integrals; allocated at integrals.F90
  (core,vale,Nk)       :101 (SCF) and :133 (post-SCF); filled by
                       the overlap integral; still allocated
                       through the supplementary stage and
                       released by secondCleanUpIntegrals
                       directly after it (imago.F90:541, :984).
                       Every k-point's slab is present, which
                       is what 15.7 needs.
coreCore, valeVale   O_Integrals3Terms; allocateIntegrals3Terms
  (.,.,Nk,3)           before the supplementary integrals;
                       released by cleanUpIntegrals3Terms.
coreVale             O_Integrals3Terms; allocated inside
  (core,vale,Nk,3)     gaussKOverlap, released inside
                       orthoKOverlap.
valeCoreKO           O_Integrals3Terms; same lifetime as
  (vale,core,Nk,3)     coreVale. The U^vc block of 15.7. The
                       array named valeCore in ortho3Terms is
                       a work array of a different shape and
                       meaning.
primitive integrals  O_GaussianIntegrals, KOverlap2CIntg; one
                       call per pair of Gaussian exponents and
                       direction; returns the 16 by 16 block
                       over angular functions.
atomKOverlap         hdf5SCFIntg.F90 / hdf5PSCFIntg.F90; ids
  datasets             (Nk,3,2) for real and imaginary parts,
                       created or opened with the file; written
                       by orthoKOverlap; a completion attribute
                       lets a later run skip the stage.
valeValeKO           O_SecularEquation declares it
  (vale,vale,3)        (secularEqn.F90:27); the polarization
                       stage allocates it (mtop.F90:169);
                       readDataSCF / readDataPSCF fill one
                       direction per call, matrix codes 3-5.
eigenvectors         O_SecularEquation, valeVale(:,:,spin);
                       filled one k-point at a time by the same
                       readers under the slab contract of
                       DESIGN 2.8. Allocated by the
                       polarization stage on the post-SCF path
                       (mtop.F90:172), because the post-SCF
                       solver frees its own copy after the last
                       spin channel (secularEqn.F90:1057). On
                       the SCF path the SCF solver allocates it
                       as (valeDim,valeDim,spin)
                       (secularEqn.F90:137) and it stays
                       allocated through the property dispatch,
                       until the guarded release at :1841. The
                       stage allocates it only when it is not
                       already allocated, which covers both.
electronPopulation   O_Populate; populateStates, called from
  (Nk*spin*states)     subroutine mtop in imago.F90 just before
                       the polarization stage; ordered k-point,
                       then spin, then state
                       (populate.F90:361). populateStates
                       always runs populateStandard first,
                       which fills this array, and only then
                       the tetrahedron or smearing routine if
                       one is selected (populate.F90:189-205).
                       Whether those later routines also
                       rewrite this array was not traced; for
                       an insulator the count of occupied
                       states is the same either way, and
                       15.11 stops on anything else.
atom positions and   O_AtomicSites (cartPos), O_PotTypes
  charges              (nucCharge), O_ElementData (coreCharge);
                       all set at input; computeIonicMoment.
realVectors,         O_Lattice; set with the lattice.
  realCellVolume
```

Two structural consequences follow from the inventory and are
not matters of taste. The predecessor's slab of `coreValeOL`
is needed inside the loop over k-points in the projection, so
the projection of the k-overlap cannot stay in the
k-point-local form that `ortho3Terms` has today. And the
eigenvectors arrive one k-point at a time into a single array,
so the polarization stage must hold a copy of one k-point's
vectors while it reads the next, as the existing code does
with `CKnxt`.

### 15.14 Disposition of the Existing Implementation

```
Kept as it is
  the string walk and mtopKPMap
  the filing of the k-overlap under the ket k-point (15.4)
  the unpacked HDF5 datasets and readMatrix
  the pair loop over j >= i, as the skeleton of the
    half-cost form (15.6)
  the ionic moment, the sign of the formula, the prefactor
    and the unit conversion (15.10)

Kept, pending a check that has not been made
  KOverlap2CIntg. Only its s-s prefactor was read. Checks 1
    and 2 of 15.15 test the rest.

Repaired
  the rule that fills the second block of a pair: (B) of
    15.6 in place of conjugate transposition, and no second
    fill for i = j
  the determinant: row-exchange sign counted, no squaring,
    arguments summed (15.8)
  the occupied-state count: per spin channel (15.11)

Replaced
  the core projection, by the two-k-point form (15.7)
  the contraction, by two matrix products with the indices
    in the right order (15.8)
  the combination of strings (15.9)
  the diagnostics written to bare Fortran units (15.11)

Removed once correct results had been seen
  the second dataset family, matrix codes 6 to 8, the second
    integral pass and the disabled +G form (15.5)

Documented as an option, not implemented
  a centre for the strings taken from the ions (15.9)

Decided by measurement
  of the three phase accumulations A, B and C, the sum of
    arguments C is kept and A and B are removed (15.8).
```

### 15.15 Known-Answer Checks

None of these needs a published number to compare with. Each
has an answer fixed by the mathematics.

1. **Zero step.** With the step set to zero the primitive
   integrals equal the ordinary overlap integrals, block by
   block, for every pair of angular functions the basis uses.
2. **First order in the step.** For a small step, (k-overlap
   minus overlap) divided by the step equals -i times the
   matrix of the position operator along that direction, which
   the dipole integrals of `gaussOverlapDM` supply
   independently. This tests the angular parts of
   `KOverlap2CIntg` that check 1 cannot see.
3. **Near-unitarity.** The magnitude of det M_j approaches one
   as the mesh along the string is refined, and does so
   smoothly.
4. **The Hermitian fill is wrong, visibly.** On a cell with
   one atom away from the origin, the diagonal of the
   k-overlap carries the phase exp(-i b.tau). This is a check
   of the test itself: it must fail on the existing code.
5. **Half-cost form against reference form** (15.6): equal to
   rounding, on several atoms of more than one element and a
   mesh with three different counts.
6. **The last link** (15.5). Moving every atom by the same
   arbitrary vector d multiplies the k-overlap of every link
   by exp(-i b.d) and changes nothing else, so the phase of
   every string along direction a must change by exactly
   (number of occupied states) * G_a.d, up to a multiple of
   2 pi, with G_a the reciprocal lattice vector of that
   direction. This holds exactly on any mesh, coarse or
   fine, and is tested string by string. It is the test of
   15.5 because it fails if the last link carries any
   operator other than exp(-i b.r): a last link built with
   the step b + G would contribute (b + G).d where b.d is
   required. The sharpest form uses a mesh with one k-point
   along the direction, where the only link of each string
   is the last link.

   Starting a string at a different one of its k-points is
   NOT a test of the last link, although it looks like one.
   It only reorders the same matrices, and the phase of a
   product of determinants does not depend on their order.
7. **Rigid translation, the total.** Under the same
   translation the total is unchanged up to the quantum,
   while the ionic and electronic parts each change. This
   follows from check 6 and the neutrality of the cell, and
   it is the form a user can run without reading the strings.
8. **A centre of symmetry.** A centrosymmetric crystal gives
   a total of zero or half a quantum along each direction.
9. **Mesh convergence.** The total settles as the mesh is
   refined. The coherence of 15.9 need not rise toward one:
   the strings of a direction can genuinely differ from one
   another (in zincblende SiC their standard deviation stays
   near 0.037 radians at every mesh), and the coherence then
   settles at the value that spread implies.
10. **A displacement.** In cubic KNbO3, moving the Nb atom a
    small distance along one axis changes the total along that
    axis in proportion to the distance, with a slope of the
    size of the known Born effective charge of Nb, and leaves
    the other two directions unchanged. This is the first
    check against physics rather than against mathematics, and
    it comes last.
11. **Rounding of the three accumulations** (15.8). On strings
    of increasing length and systems of increasing size, the
    phases from A, B and C are compared with one another and,
    where it can be afforded, with the same calculation
    repeated in extended precision. The result is a statement
    of how many digits each form keeps and how that changes
    with the number of links and the number of occupied
    states. Only then is one form chosen and the other two
    removed. This check has been run; its numbers and the
    choice it led to are in 15.8. Repeating it needs the link
    matrices outside the engine, since the engine now
    computes one form only.
12. **The projection at zero step** (15.7). With the step set
    to zero, the projected k-overlap filed under each k-point
    equals the orthogonalized overlap matrix the engine
    already computes for that k-point. This tests the
    assembly of all four blocks and the projection together,
    against a matrix produced by code that is not being
    changed. It is numbered last because it was added last;
    in the order of work it follows checks 1, 2 and 4.

### 15.16 Known Limits and Open Questions

- **Memory at the integral stage** (15.12): accepted for the
  first version.
- **The one-k-point projection** (15.7): available as an
  approximation, unmeasured.
- **Spin channels**: walked together, holding two sets of
  eigenvectors per k-point, or one after the other. The first
  version walks them together.
- **A coherence below which the run warns** (15.9): no value
  is chosen here. The number is printed, and a threshold
  should come from experience with real systems.
- **Parallel execution**: none in the first version. The
  order in which it should be added, and the undecided choice
  between dealing atom pairs and dealing k-points for the
  k-overlap, are in 9.9 and ARCHITECTURE 14.6.
