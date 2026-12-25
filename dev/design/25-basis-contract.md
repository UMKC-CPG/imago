## 25. `basisContract`: Solving the Atom in a List of Gaussians

Written 2026-12-20 before any code existed. The programmer ruled
the same day on the three points gathered in 25.12: the `scalar`
equation is offered (25.2), the integrals are computed inside the
program (25.6), and the first version has a point nucleus (25.5).
He then READ the section as a whole, with PSEUDOCODE 51, asked for
no change, and directed that coding begin.

Governs: the program `basisContract`, to be created in
`src/atomicBasis/`. Parent: ARCHITECTURE 17 (17.3 above all). Serves
VISION Goal 9 ("the atomic functions are made at the level of the
layer") under VISION Principle 17.

Nothing here changes `contract`, `atomSCF`, `gaussFit`, `makeBDB.py`,
`makeinput.py` or the engine. The program reads one file that an
existing program writes (`gauss.fit`) and writes one file in a form
an existing program reads (the body of a `.wf` basis file). Both
seams are inventoried in 25.10.

### 25.1 Problem

`contract` makes the basis in use today: for each orbital angular
momentum it builds the matrix of the non-relativistic one-electron
equation of the atom in a list of Gaussians, in a fitted atomic
potential, and diagonalizes it. Its matrix elements are four closed
formulas for each of s, p, d and f, written by hand into
`matrixElements.f90` (the factors 3, 5, 7, 9 of the kinetic energy;
3, 7.5, 17.5 of the nuclear term).

A relativistic basis needs the same procedure for the Dirac equation.
That requires functions for the small component, one more kind of
matrix element, a matrix of twice the size for each angular momentum
block, and a rule for telling the wanted solutions from the unwanted
ones. Extending the hand-written formulas to cover that would mean
several dozen more of them, each a place for an error that no test of
the others would find.

### 25.2 The Three Equations

`basisContract` solves one of three equations, named in its input.
All three use the same Gaussians and the same integrals (25.5). A
fourth name asks for the Dirac equation with only one of its two
blocks for each l.

| Name | Blocks | Solutions in a block of N Gaussians |
| --- | --- | --- |
| `schroedinger` | one for each l | N |
| `scalar` | one for each l | 2N, of which N are kept |
| `dirac` | one for each (l, j) | 2N, of which N are kept |
| `dirac_high_j` | j = l + 1/2 for each l | 2N, of which N are kept |

- **`schroedinger`** is what `contract` solves.
- **`dirac`** is the Dirac equation of one electron in the atom's
  potential. Each solution has a large and a small component, and
  the two j values of an orbital (j = l - 1/2 and j = l + 1/2) are
  separate solutions with separate shapes and energies.
- **`scalar`** is the Dirac equation with its dependence on the
  direction of the spin averaged out (25.4). It keeps the
  contraction of the inner orbitals and the change of all orbital
  energies, and gives one shape for each (n, l), as the Schroedinger
  equation does. It is the equation whose solutions fit the engine as
  it is today, with the scalar-relativistic layer switched on.
- **`dirac_high_j`** is `dirac` restricted to the j = l + 1/2 block
  of each l, with the solutions written as a one-component basis.
  Each is a true solution of the Dirac equation and they are
  orthogonal to one another, so the result has neither defect of an
  average (25.4). It is the relativistic solution closest to the
  non-relativistic one: it carries the contraction of the s
  orbitals, since s has no other j, and almost none of the
  contraction of p, d and f, which belongs mostly to j = l - 1/2.
  It is offered so that the tests can compare it with `scalar`; the
  programmer asked for it on 2026-12-20. `scalar` remains the source
  of the one-component basis that is to be released.

*ARCHITECTURE 17.3 first named two equations; the programmer added
`scalar` on 2026-12-20 and 17.3 now names three. The ruling also
answers the question 17.10 held as item 2 (how the two j partners
are to be combined into one function): they are not combined after
the solve; the averaged equation is solved instead. The reasons are
in 25.4.*

**Units.** Hartree atomic units throughout. The speed of light is
c = 1 / alpha = 137.035999..., taken from `fineStructure` in
`constants.f90`. An energy E is measured from the rest energy of the
electron, so that a bound state has a small negative E in all three
equations and the three can be compared directly.

### 25.3 The Functions

Each block has an orbital angular momentum l and, for `dirac`, the
quantum number kappa that carries l and j together:

    j = l + 1/2 :  kappa = -(l + 1)      (s1/2: -1, p3/2: -2, ...)
    j = l - 1/2 :  kappa = +l            (p1/2: +1, d3/2: +2, ...)

Write a radial function as P(r) = r R(r), so that the probability of
finding the electron between r and r + dr is P(r)^2 dr.

**The large component** is expanded in the Gaussians the element's
list assigns to this l, exactly as in `contract`:

    P_m(r) = r^(l+1) exp(-a_m r^2)            m = 1 ... N

**The small component** is expanded in N functions made from those,
one from each, by the rule

    F_m(r) = dP_m/dr + (kappa / r) P_m
           = [ (l + 1 + kappa) r^l  -  2 a_m r^(l+2) ] exp(-a_m r^2)

divided by 2c. This is the rule called kinetic balance. It is not a
choice: it is what the Dirac equation itself gives for the small
component of a slowly moving electron whose large component is P_m.
A small-component set that cannot represent these functions lets the
solve reach energies far below the true ones.

The two cases of kappa:

    j = l + 1/2 :  F_m = -2 a_m r^(l+2) exp(-a_m r^2)
    j = l - 1/2 :  F_m = [ (2l+1) r^l - 2 a_m r^(l+2) ] exp(-a_m r^2)

The first is a Gaussian of orbital angular momentum l + 1 with the
same exponent. The second has orbital angular momentum l - 1 and two
terms, which is the function ARCHITECTURE 17.3 says the present basis
file cannot hold.

Every function in the program is therefore **a short sum of terms,
each a number times a power of r times one Gaussian.** 25.6 builds
on that.

### 25.4 The Matrices

For one block, with the large component A_m P_m summed over m and the
small component (1/2c) B_m F_m summed over m, four N x N matrices are
needed. Each is an integral over r from zero to infinity:

    S_mn = integral of  P_m P_n                       overlap
    T_mn = (1/2) integral of  F_m F_n                 kinetic energy
    V_mn = integral of  P_m V(r) P_n                  potential
    W_mn = integral of  F_m V(r) F_n                  potential, small

**T does not depend on j.** Although F_m contains kappa, the
integral of F_m F_n depends on it only through kappa (kappa + 1),
which equals l (l + 1) for both values. T is the same matrix that
`contract` builds for this l. **W is the only matrix that differs
between the two j values of an l.**

**`schroedinger`:**

    (T + V) A = E S A

**`dirac`**, for each kappa, a symmetric problem of size 2N:

    | V        T             | |A|       | S    0          | |A|
    |                        | | |  =  E |                 | | |
    | T    W/(4c^2) - T      | |B|       | 0    T/(2c^2)   | |B|

The matrix on the right is positive definite, so the same LAPACK
routine `contract` uses (`dsygv`) solves it. As c grows the second
row forces B = A and the first row becomes the Schroedinger problem;
that limit is the second check of ARCHITECTURE 17.8.

**`scalar`**, for each l: the same 2N problem with W replaced by the
average of the two W matrices of that l, weighted by the number of
states each j holds:

    W(l) = [ l W(kappa = l)  +  (l+1) W(kappa = -(l+1)) ] / (2l+1)

For l = 0 there is one kappa and `scalar` and `dirac` coincide. The
average removes exactly the part of W that depends on the direction
of the spin relative to the orbital motion and keeps the rest. In the
literature this is the spin-free form of the Dirac equation (Dyall,
J. Chem. Phys. 100, 2118, 1994). Solving it gives, for each l, one
set of functions that are solutions of one stated equation and are
orthogonal to one another. Averaging the two j solutions afterwards,
which is what the parser of DESIGN 19 does with Grasp2K's orbitals,
gives functions that solve no equation and are not orthogonal.

**Which solutions are kept.** A 2N problem has 2N solutions. N of
them have energies near -2c^2 (about -37558 Hartree); they belong to
the negative-energy branch of the Dirac equation and are not
electron states. The other N are the wanted ones. The program sorts
the energies, discards the lowest N, and **stops with a message
unless exactly N energies lie below -c^2**. That test is cheap and
is the direct sign that the small-component functions have done
their work.

**Normalization.** A kept solution is normalized so that the large
and small components together hold one electron:

    A^T S A  +  B^T T B / (2c^2)  =  1

The second term is the weight of the small component. It is reported
for every orbital (25.8); it is of order (Z/137)^2 for the innermost
orbital and far smaller for valence orbitals.

### 25.5 The Potential

    V(r) = -Z exp(-alpha_nuc r^2) / r  +  sum over k of
           c_k exp(-g_k r^2)

This is the form `contract` uses and the form the engine uses. The
first term is the attraction of **a point nucleus**, cut off at long
range by a Gaussian factor; the long-range remainder of -Z/r, which
is smooth, was added to the electrons' potential before that was
fitted, and is inside the sum. Z and alpha_nuc come from the input,
the c_k and g_k from `gauss.fit`.

*On the nucleus.* The Gaussian in the engine's nuclear integral is
this cut-off factor and not a nucleus of finite size. The integrand
of `nuclear3CIntg` is the two basis Gaussians times
exp(-a3 r_C^2) / r_C: the 1/r_C is that of a point charge, which is
why the integral needs the Boys function. `atomSCF` likewise uses
-2Z/r in Rydberg units (`computeIonicPot.f90`), and
`printConvgPot` subtracts exactly the cut-off term before the fit.
So the chain has a point nucleus from end to end, and the first
version of `basisContract` keeps it: `NUCLEUS_MODEL` has the one
value `point`.

A point nucleus is sound for the Schroedinger equation and workable
for the Dirac equation in light elements. Near a point nucleus the
Dirac s and p (j = 1/2) orbitals vary as r to a small negative power:
-0.005 for silicon, -0.018 for iron, but -0.19 for mercury. Gaussians
cannot follow that power, and the heavier the element the more the
result depends on the narrowest Gaussians of the list. A nucleus with
its charge spread as a Gaussian removes the difficulty; its potential
is -Z erf(sqrt(xi) r) / r, and its integrals with the functions of
25.3 are again closed formulas. It is a second value of
`NUCLEUS_MODEL`, to be designed when heavy elements are taken up, and
it then raises the question of the engine's own nuclear integral
(ARCHITECTURE 17.10 item 3). *ARCHITECTURE 17.5 said the Dirac branch
has a finite nucleus from the start; it is corrected to agree with
this.*

### 25.6 Where the Integrals Come From

**Every integral of 25.4 is a sum of integrals of one kind.** The
functions are sums of terms (number) r^(power) exp(-a r^2). The
potential is a sum of Gaussians, one of them divided by r. A product
of two functions and one potential term is therefore a sum of terms
(number) r^n exp(-p r^2), and

    M(n, p) = integral from 0 to infinity of r^n exp(-p r^2) dr

    n even, n = 2k :    M = (2k-1)!! sqrt(pi/p) / (2^(k+1) p^k)
    n odd,  n = 2k+1 :  M = k! / (2 p^(k+1))

Here p is the sum of the exponents present, and n runs from 1 (the
nuclear term between two p1/2 small functions) to 2l + 4. The powers
are even for a Gaussian potential term and odd for the nuclear term.

**The design: no integral is written out for any particular l or
kappa.** The program holds

- one routine for M(n, p);
- one routine that returns the terms of P_m, and one that returns
  the terms of F_m, for a given l, kappa and exponent (two or three
  lines each, from the formulas of 25.3);
- one routine that takes two lists of terms and one potential term
  and returns the integral, by summing M over every pair of terms.

S, T, V and W for every l and both kappa come from those. Adding g
functions, or a small-component function of another form, adds no
formula. A student reading the code meets the physics of 25.3 and
25.4 and nothing else.

**Why not the engine's generated integrals.** The programmer asked
whether the integrals could be made by `osrecurintg.py`, as the
engine's are, either by a run with all three centres placed at one
point or by a reduction of its output. Read against the generator:

- *What it can supply.* `overlap2CIntg`, `kinetic2CIntg`,
  `nuclear3CIntg` and `electron3CIntg`, called with A = B = C, give
  S, T and V for s, p, d and f. Each returns a 16 x 16 table over
  the angular functions; the radial integral is one diagonal entry
  divided by a constant for that angular function.
- *What it cannot supply.* W for j = l + 1/2 is a potential integral
  between functions of angular momentum l + 1, so f orbitals need g
  functions, and the generator stops at f
  (`osrecurintg.py`, `create_data_aids`: "Need to add conversions.
  FIX!"). W for j = l - 1/2 needs the term with two more powers of r,
  which is not one of the angular functions the generated routines
  return. And the kernels exist for the point nucleus only.

So the generated kernels cover the three matrices `contract` already
has and none of what is new.

**They are used as a check instead.** A test program calls the four
engine kernels with A = B = C for a set of exponents and compares
them with S, T and V from the routines above (25.9, check B). The
atom's integrals and the engine's are then shown to be the same
numbers by a test that either side could fail, which is a stronger
statement than sharing code would be, and it tests the engine's
kernels in passing.

**The alternative that was not taken.** A one-centre mode of the
generator would do in Python what the third routine above does in
Fortran: multiply out the term lists for each l, kappa and kind of
potential term, and print one Fortran formula for each (about
thirty), with a test program beside it as the generator has today.
It gives the same numbers. It is more machinery (a generator mode,
generated source to keep in step with it) for integrals whose whole
derivation is the two lines of M(n, p). The programmer chose the
routines above on 2026-12-20.

**When the engine needs W.** The spin-orbit and four-component
layers will need W between functions on different atoms, and those
kernels do belong in `osrecurintg.py`. When they are written, their
values with all centres at one point are checked against this
program, as S, T and V are checked now in the other direction.

### 25.7 Input

Two files in the directory the program is started in.

**`basisContract.dat`**, in the labelled form `contract.dat` has,
read with the shared reader (`O_ReadDataSubs`). The first group of
labels is `contract`'s own and means the same:

| Label | Holds |
| --- | --- |
| `ELEMENT_NAME` | the element's symbol |
| `NUM_CORE_ORBITALS` | four integers: core orbitals of s, p, d, f |
| `NUM_VALE_ORBITALS_MB` | four integers: valence, minimal basis |
| `NUM_VALE_ORBITALS_FB` | four integers: those added by the full |
| `NUM_VALE_ORBITALS_EB` | four integers: those added by the extended |
| `MAX_NUM_GAUSSIANS` | the length of the Gaussian list |
| `MIN_MAX_ALPHAS` | its smallest and largest exponent |
| `ATOMIC_NUMBER` | Z |
| `NUCLEAR_ALPHA` | alpha_nuc of 25.5 |
| `S_GAUSSIAN_LIST` ... `F_GAUSSIAN_LIST` | which exponents each l uses |

The exponents are spaced by a constant ratio between the smallest
and the largest, as in `contract`.

New labels:

| Label | Holds |
| --- | --- |
| `EQUATION` | `schroedinger`, `scalar`, `dirac` or `dirac_high_j` |
| `NUCLEUS_MODEL` | `point` (25.5) |
| `LIGHT_SPEED_FACTOR` | a multiplier on c; 1.0 in every real use |

`LIGHT_SPEED_FACTOR` exists for the second check of ARCHITECTURE
17.8 and for nothing else. With a value other than 1.0 the program
writes its record and its log, each with a note of the value at its
head, and writes no basis file: a basis made with a changed speed of
light is a test result and must not be mistaken for a basis.

**The orbital counts stay per l.** An orbital (n, l) of an atom is
core or valence as a whole; its two j partners are never split
between the two. So in `dirac` a count of k orbitals for l means the
lowest k kept solutions of each of the two kappa blocks of that l.
The element data that the driver reads needs no new counts, which
settles the question ARCHITECTURE 17.3 left to this section.

**Not carried over from `contract`:** the command-line argument that
asks for plots and POV-Ray scenes, and `CALCULATE_CHARGE` with the
grid and occupations that follow it. Neither is needed to make a
basis. The comparison of densities returns with `atomRSCF`
(ARCHITECTURE 17.8, fourth check).

**`gauss.fit`**, as `gaussFit` writes it: a count, then one line for
each term holding c_k and g_k in that order.

### 25.8 Output

**`waveFn.dat`**: the body of a `.wf` basis file, written for
`schroedinger`, `scalar` and `dirac_high_j`, in the layout
`contract` writes
(`printWaveFns`) and the engine reads (`readRadialFns`):

- the number of exponents used by s, p, d, f; the exponents;
- the core functions, then the valence functions with the tag that
  says which of the three basis sizes each first appears in;
- for each function: one component; n, l, twice j written as twice l,
  the number of states 2 (2l + 1), component number 1; then its
  coefficients.

A coefficient multiplies r^l exp(-a r^2), and each function is
scaled so that the integral of R^2 r^2 is one. For `scalar` and
`dirac_high_j` the function written is the large component, scaled
up to that norm; the weight that the small component held is in the
record. The energy ordering within an l gives n, as in `contract`.
For `dirac_high_j` the file still gives twice l and 2 (2l + 1)
states for each function, because the one function stands for every
state of its orbital in the engine; the record gives its true j.

**The sign of each function is fixed:** the function is positive
next to the nucleus. There R(r) = P(r)/r behaves as r^l times the
plain sum of the function's coefficients, so the rule is that this
sum is positive. `contract` leaves the sign to the eigenvalue
routine in `waveFn.dat` and applies this same rule only to its
plots. The engine is indifferent to the sign, but a file that is the
same on every machine can be compared with a plain difference.

The rule is taken at the nucleus and not at large r because the
value there is never small: no solution of angular momentum l has
R(r)/r^l equal to zero at the origin. The opposite choice, a positive
coefficient on the smallest exponent, was specified first and failed
in the first silicon run (2026-12-20,
`jobs/claude/basis_contract/si_schroedinger`): the 1s orbital has
died away long before that Gaussian matters, its coefficient there
is 2e-6 against coefficients of order 10, and its sign is left to
rounding.

**For `dirac`, no basis file is written.** The engine has no reader
for a function of two components, and a file layout specified with no
reader on the other side would be specified from imagination. The
complete solutions go to the record, from which a two-component or
four-component file can be written when its reader is designed. The
programmer confirmed this on 2026-12-20: no such file now, and
nothing in the program is to be built in a way that would make one
hard to add (TODO R28). In this section that means two things: the
`solution` record keeps the large and the small coefficients of
every block with their l and j, whatever the equation, and the
routine that writes the basis file takes its functions from those
records and not from the solver's arrays.

**`basisContract.toml`**, the record, for every equation. It
holds the input as it was read; the speed of light used; and for
every kept solution its block (l, and twice j for `dirac`), n,
energy, mean radius, the weight of its small component, and whether
it is core or belongs to the minimal, full or extended basis. For
`dirac` it also holds the coefficients A and B of every kept
solution. It is TOML so that the test scripts read it with `tomllib`
and nothing in it can be executed (ARCHITECTURE 13).

*The mean radius is recorded twice* (ruled 2026-12-25). The one
entry is the mean of r over the whole solution, large and small
parts together, which is 1 electron. The other is the mean of r
over the large part alone, divided by the large part's share so
that it too is the mean of a distribution of 1. They are the same
number for `schroedinger`. The second is the one decisions are made
with for the time being, and the one to compare with `atomRSCF` for
`scalar`: the basis file holds the large part alone, the density of
a `scalar` atom is made from it alone (DESIGN 28.20), and
`basisQuality.py` measures it alone (DESIGN 26.4).

**`basisContract.out`**: what the program did, for a person to read.

The program refuses to overwrite any of the three, as `contract`
does.

### 25.9 Checks

Each is a test the program could fail. A to C need no relativistic
atom program and are run before the first basis is made.

- **A. Quadrature.** A test program evaluates every integral of 25.4
  for every l and kappa, for exponents spanning the range of the
  lists, by numerical integration over r, and compares with the
  routines of 25.6. This is the test the generator's own test mode
  performs for the engine's integrals.
- **B. The engine's kernels.** S, T and V against `overlap2CIntg`,
  `kinetic2CIntg`, `nuclear3CIntg` and `electron3CIntg` with all
  centres at one point (25.6).
- **C. `contract`.** `EQUATION schroedinger`, with the input of each
  first-wave element (H, C, N, O, Si, Fe), against `contract`: the
  same energies and, up to sign, the same coefficients, to the
  precision of the printed files. First check of ARCHITECTURE 17.8.
- **D. The limit of slow electrons.** `dirac` and `scalar` with
  `LIGHT_SPEED_FACTOR` raised in steps of two, from 1 to 16, against
  `schroedinger`: the differences in energy must fall as the inverse
  square of the factor, that is, by four at each step. Second check
  of 17.8.

  The factor cannot be raised much further, and the reason is worth
  knowing. The 2N problem holds the negative-energy solutions near
  -2c^2 beside the wanted ones near zero, and an eigenvalue routine
  finds every energy to about 1e-16 of the largest in size. At the
  true speed of light that is 4e-12 Hartree, which is harmless. At a
  factor of 100 it is 4e-8, and at 1000 it is 4e-6, larger than the
  difference being measured. The first silicon run showed exactly
  this (2026-12-20, `jobs/claude/basis_contract/r2_si_dirac_c*`): the
  ratio was 100.2 to 100.8 from factor 1 to 10, then 76 to 118 from
  10 to 100, then noise. In steps of two up to 16 it was 4.02, 4.005,
  4.001, 4.000 for every core and minimal-basis orbital.
- **E. One electron and a bare nucleus.** With `NUCLEAR_ALPHA` zero
  and a `gauss.fit` of no terms, V is -Z/r exactly, and the Dirac
  energies are known in closed form:

      E = c^2 [ 1 / sqrt(1 + (Z/c)^2 / (n - |kappa| + g)^2)  -  1 ]
      g = sqrt(kappa^2 - (Z/c)^2)

  Run for Z = 1, 14, 26 and 80 with a long list. The program must
  approach these as the list is lengthened, and Z = 80 shows how
  slowly a point nucleus lets it (25.5). Third check of
  17.8. The program must therefore accept a zero `NUCLEAR_ALPHA` and
  an empty potential.
- **F. Splitting.** For `dirac`, the energy difference between the
  two j partners of the silicon and iron 2p orbitals against the
  values from the Grasp2K runs already made (ARCHITECTURE 17.9).
  Agreement is expected to a few percent only, since the two
  programs differ in their treatment of exchange.

### 25.10 Seam Inventory

Every quantity the program takes from, or hands to, existing code.

Consumed:

- **c_k and g_k, the fitted potential.** Made by `gaussFit`, which
  `makeBDB.py` runs (step `fit`) on the `numericalPot.dat` that
  `atomSCF` wrote. They reach this program as `gauss.fit` in the run
  directory. `contract` reads the same file the same way
  (`parseInput.f90`: a count, then `read (44,*) potCoeffs(i),
  potAlphas(i)`).
- **Their unit.** `printConvgPot` (`atomSCF/checkConvg.f90`) halves
  the potential from Rydberg to Hartree before it is fitted, so the
  coefficients arrive in Hartree.
- **alpha_nuc.** Chosen in `makeBDB.py`, which writes it both to
  `atomSCF.dat` and to the contraction input. It reaches this
  program as `NUCLEAR_ALPHA`. `printConvgPot` subtracts the cut-off
  nuclear term with the same value before the fit.
- **Z, the orbital counts and the Gaussian list.** From the element
  data, through the driver, as the labels of 25.7. `contract` reads
  the same labels (`parseInput.f90`).
- **c.** From `fineStructure` in `constants.f90`, which holds the
  fine-structure constant in units of 0.001. The engine's
  `pauliPrefactor` is built from the same constant.

Produced:

- **The basis functions.** Written as `waveFn.dat`, which the driver
  stores as `<element>.wf`. The engine reads them in `readRadialFns`
  (`atomicTypes.f90`) and afterwards scales each by its angular
  factor only (`renormalizeBasis`, `basis.f90`).

Three points at these seams where an error would be silent:

1. **alpha_nuc must be the same number in three places:** the
   `atomSCF` input, the fit (through `numericalPot.dat`), and this
   program's input. If the last differs, the potential is wrong by
   a smooth function and nothing fails. The driver writes all three
   from one value. The record holds the value used. The silicon
   files in the present database agree (20.0 in both).
2. **`gauss.fit` holds coefficient then exponent** on each line,
   the reverse of the order in which this section writes them.
3. **`readRadialFns` uses n and l only** and takes one component. A
   file with more than one component per function would be misread
   without complaint, which is the second reason 25.8 writes no
   basis file for `dirac`.

The driver that writes `basisContract.dat` and stores the results
(ARCHITECTURE 17.7) is not designed here. Until it is, the checks of
25.9 are run from input files written by hand under `jobs/claude/`.

### 25.11 What This Section Does Not Settle

1. The Gaussian list for each element (ARCHITECTURE 17.10 item 1).
   The checks use the present lists.
2. The nucleus of finite size (25.5).
3. The two-component and four-component basis files (25.8).
4. Whether `scalar` solutions are the right partner of the engine's
   scalar layer in practice. That layer adds the mass-velocity and
   Darwin terms to first order; `scalar` here includes them to all
   orders. The orbitals near a heavy nucleus are steeper than
   non-relativistic ones, and the engine's mass-velocity integral
   has not been tried with such functions. A calculation on the
   reference systems decides it.
5. Near linear dependence. `contract` has no guard against a nearly
   singular S, and the 2N problem adds T / (2c^2) on the right,
   whose entries are small. Whether the solve needs the functions
   scaled, or a threshold on S, is found by checks D and E.
6. The module layout inside `src/atomicBasis/` and the build. They
   belong to PSEUDOCODE and to ARCHITECTURE 1, 2 and 4.

### 25.12 For the Programmer's Ruling

1. **The third equation, `scalar`** (25.2, 25.4). It changes
   ARCHITECTURE 17.3 and replaces the after-the-fact averaging of j
   partners as the source of the one-component basis.
   RULED 2026-12-20: accepted; 17.3 edited the same day.
2. **How the integrals are obtained** (25.6): computed in the
   program from term lists and M(n, p), with the engine's generated
   kernels as a check; or printed as Fortran by a one-centre mode of
   `osrecurintg.py`. RULED 2026-12-20: computed in the program.
3. **The point nucleus in the first version** (25.5), with the
   nucleus of finite size designed when heavy elements are taken up.
   RULED 2026-12-20: accepted.
4. **A one-component basis from the j = l + 1/2 solutions alone**
   (25.2). Asked for by the programmer on 2026-12-20, after the
   three points above, as a case to compare with `scalar`.

### 25.13 Sources, and What Here Is Not New

**The method of this section is published and standard.** Solving
the Dirac equation of an atom in Gaussian functions has been done
this way since the 1980s, and several programs in general use do it
(DIRAC, BERTHA, ReSpect, BAGEL and PySCF among them). A publication
that uses `basisContract` cites the method; it does not claim it.
The full entries are in `references.md`.

- **The small-component functions** (25.3): Stanton and Havriliak
  1984; Dyall and Faegri 1990.
- **The matrices V, T and W, the problem of size 2N, and the
  `scalar` equation** (25.4): Dyall 1994.
- **The exact energies of check E** (25.9): the texts of Dyall and
  Faegri 2007 and of Grant 2007.
- **The nucleus of finite size** (25.5): Visscher and Dyall 1997.
- **The Dirac equation with a local-density potential:** Rajagopal
  and Callaway 1973; MacDonald and Vosko 1979.
- **The moment M(n, p)** (25.6): elementary calculus.

**What belongs to this project** is the use the method is put to:
the atom solved in a fitted local-density potential, in one shared
list of Gaussians, to give the core and the three sizes of valence
basis that the OLCAO method uses; the comparison of the resulting
bases in the engine; and the observation that a core from a
Dirac-Fock atom costs tens of millihartree in a local-density
Hamiltonian (TODO AB22). Holding the functions as lists of terms
(25.6) is a way of writing the program and not a method.

**How this section was written.** Its equations were worked through
from the Dirac equation by Claude on 2026-12-20, not copied from a
source, and they agree with the published forms as they must. The
citations were checked against bibliographic records the same day;
the equations were not compared with the text of the papers. No
source code of any other program was consulted. A language model
cannot trace where its knowledge of a standard method came from, so
none of this is a guarantee that a routine, once written, resembles
no routine elsewhere; for the code, the safeguard is that it is
written from PSEUDOCODE 51 in this project's own structure.
