## 51. `basisContract`: Solving the Atom in a List of Gaussians
## (DESIGN 25)

Written 2026-12-20 before any code existed. READ by the programmer
the same day, together with DESIGN 25, with no change asked for; he
then directed that coding begin (TODO R18 closed, R19 and R20
opened).

Symbols are those of DESIGN 25: l, kappa, the exponents a_m, the
large-component function P_m and the small-component function F_m
(25.3); the matrices S, T, V, W (25.4); the potential (25.5); the
moment M(n, p) (25.6).

### 51.1 What this codes

A new directory `src/atomicBasis/` holding one program and one test
program, and the entries that build them.

    src/atomicBasis/
      CMakeLists.txt
      atomicLabels.f90      orbital labels: l, kappa, j     (51.2)
      radialMoments.f90     the moment M(n, p)              (51.3)
      radialTerms.f90       term lists and their integrals  (51.4)
      contractData.f90      the data modules                (51.5)
      contractInput.f90     reading and checking the input  (51.6)
      contractMatrices.f90  S, T, V, W, R for one block     (51.7)
      contractSolve.f90     the blocks and their solution   (51.8)
      contractResults.f90   norm, sign, radius, file form   (51.9)
      contractOutput.f90    the three output files          (51.10)
      basisContract.f90     the main program                (51.11)
      radialIntegralTest.f90  the test program              (51.12)
    src/tests/test_basis_contract.py                        (51.12)

Also: one line in `src/CMakeLists.txt` (`add_subdirectory`), and in
the same edit the entries of ARCHITECTURE 1, 2 and 4 that 17.11
names.

`atomicLabels.f90` and `radialMoments.f90` are written to be
compiled by `atomRSCF` as well, when that program exists; nothing
in them refers to a Gaussian list or to this program's input.

No existing source file other than `src/CMakeLists.txt` is changed.

### 51.2 Orbital labels (`atomicLabels.f90`)

    function kappaOf (l, twoJ)
       # twoJ is twice j, so that it is a whole number.
       if twoJ == 2*l + 1:  return -(l + 1)     # j = l + 1/2
       if twoJ == 2*l - 1 and l > 0:  return l   # j = l - 1/2
       stop "no such j for this l"

    function numStatesOfKappa (kappa)
       return 2 * abs(kappa)                    # this is 2j + 1

    function numKappaOf (l)
       return 1 if l == 0 else 2

    function kappaList (l)
       # The j = l - 1/2 partner first, as the engine's basis file
       #   numbers the components of an orbital (DESIGN 25.8).
       return [-1] if l == 0 else [l, -(l + 1)]

    function twoJOfKappa (kappa)
       # Twice j, for the record file (51.10).
       return 2 * abs(kappa) - 1

### 51.3 The moment (`radialMoments.f90`)

    function gaussMoment (power, expSum)
       # Integral from 0 to infinity of r^power exp(-expSum r^2) dr.
       if power < 0 or expSum <= 0:  stop with a message
       if power is even, power = 2k:
          return doubleFactorial(2k - 1) * sqrt(pi / expSum)
                 / (2^(k+1) * expSum^k)
       else, power = 2k + 1:
          return factorial(k) / (2 * expSum^(k+1))

`doubleFactorial(-1)` is 1. The largest power the program asks for
is 2 * 3 + 5 = 11 (the mean radius between two small-component
functions of an f orbital), so both factorials are small whole
numbers and are computed by a loop in double precision.

### 51.4 Term lists (`radialTerms.f90`)

A radial function is held as a list of terms and one exponent. Each
term is a coefficient and a power of r; the function is the sum of
the terms times exp(-alpha r^2). No list has more than two terms.

    maxNumTerms = 2

    subroutine largeTerms (l, numTerms, coeff, power)
       # P = r^(l+1) exp(-alpha r^2)
       numTerms = 1
       coeff(1) = 1;  power(1) = l + 1

    subroutine smallTerms (l, kappa, alpha, numTerms, coeff, power)
       # F = dP/dr + (kappa/r) P
       #   = (l + 1 + kappa) r^l  -  2 alpha r^(l+2),
       #   times exp(-alpha r^2).
       numTerms = 0
       if l + 1 + kappa != 0:       # zero when j = l + 1/2
          numTerms += 1
          coeff(numTerms) = l + 1 + kappa;  power(numTerms) = l
       numTerms += 1
       coeff(numTerms) = -2 * alpha;  power(numTerms) = l + 2

A weight is what stands between two functions in an integral:
weightCoeff * r^weightPower * exp(-weightAlpha r^2).

    function termIntegral (num1, coeff1, power1, alpha1,
                           num2, coeff2, power2, alpha2,
                           weightCoeff, weightPower, weightAlpha)
       total = 0
       for i in 1..num1:
          for j in 1..num2:
             total += coeff1(i) * coeff2(j) * weightCoeff
                      * gaussMoment (power1(i) + power2(j)
                                     + weightPower,
                                     alpha1 + alpha2 + weightAlpha)
       return total

The weights the program uses:

    purpose                    weightCoeff  weightPower  weightAlpha
    overlap, kinetic energy    1            0            0
    one Gaussian of V          c_k          0            g_k
    the nuclear term of V      -Z           -1           alpha_nuc
    mean radius                1            +1           0

One more routine exists for the test program alone (51.12), which
must build its numerical integrand from the same term lists:

    function evaluateTerms (numTerms, coeff, power, alpha, r)
       return (sum over i of coeff(i) * r^power(i)) * exp(-alpha r^2)

### 51.5 Data (`contractData.f90`)

Named as in `contract/dataModules.f90` where the meaning is the
same, so that the two programs can be read side by side.

    # Input.
    elementName
    equation               # "schroedinger", "scalar", "dirac" or
                           #   "dirac_high_j"
    nucleusModel           # "point"
    lightSpeedFactor
    numCoreOrbitals(4)                  # s, p, d, f
    numValeOrbitalsPerBasis(4, 3)       # minimal, full, extended
    numValeOrbitals(4), numTotalOrbitals(4)
    maxNumBasisGaussians, minBasisAlpha, maxBasisAlpha
    atomicNumber, nuclearAlpha
    selectGaussians(maxNumBasisGaussians, 4)     # 1 or 0
    numPotGaussians, potCoeffs(:), potAlphas(:)  # from gauss.fit

    # Derived from the input (51.6).
    basisAlphas(maxNumBasisGaussians)
    numBasisGaussians(4)   # how many exponents each l uses
    numBasisTerms(4)       # index of the last exponent each l uses
    basisID(:, 4)          # 1, 2 or 3 for each valence orbital
    lightSpeed             # in atomic units, times the factor

    # One entry for each kept solution (51.8, 51.9).
    type solution
       l, kappa            # kappa is 0 when the equation has no j
       n
       role                # 0 core; 1, 2, 3 minimal, full, extended
                           #   (basisID of the valence orbital)
       energy
       meanRadius
       meanRadiusLarge
       smallWeight
       largeCoeffs(maxNumBasisGaussians)   # A, see 51.9
       smallCoeffs(maxNumBasisGaussians)   # B, zero if none
       fileCoeffs(maxNumBasisGaussians)    # as written to waveFn.dat
    solutions(:)

### 51.6 Reading the input (`contractInput.f90`)

Open `basisContract.dat` and `gauss.fit` as old files, and
`basisContract.out` as a new one (the program stops if it exists).
The labelled values are read with `readData` of `O_ReadDataSubs`,
which echoes each to the output file and stops if a label is not the
one expected. The labels are therefore all required and in this
order:

    ELEMENT_NAME
    EQUATION
    NUCLEUS_MODEL
    LIGHT_SPEED_FACTOR
    NUM_CORE_ORBITALS
    NUM_VALE_ORBITALS_MB
    NUM_VALE_ORBITALS_FB
    NUM_VALE_ORBITALS_EB
    MAX_NUM_GAUSSIANS
    MIN_MAX_ALPHAS
    ATOMIC_NUMBER
    NUCLEAR_ALPHA
    S_GAUSSIAN_LIST   (read only if numTotalOrbitals(1) > 0)
    P_GAUSSIAN_LIST   (read only if numTotalOrbitals(2) > 0)
    D_GAUSSIAN_LIST   (read only if numTotalOrbitals(3) > 0)
    F_GAUSSIAN_LIST   (read only if numTotalOrbitals(4) > 0)

With the three new labels taken out this is the order of
`contract.dat` up to its last label (`CALCULATE_CHARGE`, which is
not read here), and a Gaussian list is skipped under the same
condition as in `contract` (`readOrbitalSelection`).

Then `gauss.fit`: a count, and that many lines of coefficient and
exponent, in that order on the line.

Every value is checked after it is read, and the program stops with
a message naming the label when a check fails:

    equation is one of the four names
    nucleusModel is "point"
    lightSpeedFactor > 0
    every orbital count >= 0
    maxNumBasisGaussians >= 2
    0 < minBasisAlpha < maxBasisAlpha
    atomicNumber > 0;  nuclearAlpha >= 0
    every entry of a Gaussian list is 0 or 1
    no Gaussian list has a gap: its ones come first, as one unbroken
       run from the smallest exponent, and only zeros follow
    numTotalOrbitals(l) <= numBasisGaussians(l) for every l
    the count in gauss.fit >= 0;  every potential exponent > 0

The refusal of a gap (the programmer's ruling of 2026-12-21, DESIGN
26.12 item 5; it may be relaxed later) guards the basis file. The
engine reads, for a function of angular momentum l, as many
coefficients as l has exponents (the entry of `NUM_ALPHA_S_P_D_F`)
and takes them to belong to the FIRST that many exponents of the
list (`readRadialFns`, `src/imago/atomicTypes.f90`). A list such as
`1 0 1 1` uses three exponents that are not the first three, and its
function would be read wrongly with no message. With no gap,
numBasisTerms(l) equals numBasisGaussians(l) and the file means what
the engine takes it to mean. The check is made with those two
numbers, once they are derived: the program stops if they differ for
any l, naming the list. `contract` has no such check.

Derived values:

    numValeOrbitals(l)  = sum of numValeOrbitalsPerBasis(l, :)
    numTotalOrbitals(l) = numCoreOrbitals(l) + numValeOrbitals(l)
    ratio = (maxBasisAlpha / minBasisAlpha)
            ^ (1 / (maxNumBasisGaussians - 1))
    basisAlphas(i) = minBasisAlpha * ratio^(i-1)
    numBasisGaussians(l) = number of ones in selectGaussians(:, l)
    numBasisTerms(l) = index of the last one in selectGaussians(:, l)
    basisID: the valence orbitals of each l are numbered in order;
       the first numValeOrbitalsPerBasis(l,1) get 1, the next
       numValeOrbitalsPerBasis(l,2) get 2, the rest 3
    lightSpeed = lightSpeedFactor * 1000 / fineStructure

`fineStructure` in `constants.f90` holds the fine-structure constant
in units of 0.001, hence the 1000.

*Amended 2026-12-23 for `atomRSCF` (PSEUDOCODE 54.2); not yet
coded.* The names of the four equations, the name of the nucleus
model and this expression for the speed of light move to
`atomicPhysics.f90` (module `O_AtomicPhysics`), which `atomRSCF`
also compiles. `O_ContractData` uses that module and no longer
declares the five names; the line above becomes
`lightSpeed = lightSpeedOf(lightSpeedFactor)`. Nothing else in this
section changes, and the program's results must not.

### 51.7 The matrices of one block (`contractMatrices.f90`)

    subroutine blockMatrices (l, kappa, S, T, V, W, RL, RS)

Let m and n run over the N = numBasisGaussians(l) exponents that l
uses, in increasing order of exponent. For each m:

    largeTerms (l, ...)                       -> termsLarge(m)
    smallTerms (l, kappa, a_m, ...)           -> termsSmall(m)
    norm(m) = 1 / sqrt( termIntegral(termsLarge(m), a_m,
                                     termsLarge(m), a_m,
                                     weight 1, 0, 0) )

`norm(m)` makes the large-component function of each exponent hold
one electron, so that S has ones on its diagonal whatever the
exponent. The small-component function of m is scaled by the same
`norm(m)`, which keeps F_m the function that the rule of DESIGN 25.3
derives from the scaled P_m.

For each pair (m, n), with f = norm(m) * norm(n):

    S(m,n)  = f * termIntegral(large m, large n, weight 1, 0, 0)
    T(m,n)  = f * termIntegral(small m, small n, weight 1, 0, 0) / 2
    RL(m,n) = f * termIntegral(large m, large n, weight 1, +1, 0)
    RS(m,n) = f * termIntegral(small m, small n, weight 1, +1, 0)

    V(m,n) = f * termIntegral(large m, large n,
                              weight -Z, -1, nuclearAlpha)
    W(m,n) = f * termIntegral(small m, small n,
                              weight -Z, -1, nuclearAlpha)
    for each potential Gaussian k:
       V(m,n) += f * termIntegral(large m, large n,
                                  weight potCoeffs(k), 0, potAlphas(k))
       W(m,n) += f * termIntegral(small m, small n,
                                  weight potCoeffs(k), 0, potAlphas(k))

RL and RS are the matrices of r between large and between small
functions; they give the mean radius (51.9).

T comes out the same for the two kappa of an l (DESIGN 25.4). The
program does not rely on that: it computes T with the kappa it is
given.

### 51.8 The blocks and their solution (`contractSolve.f90`)

    for l in 0..3 with numTotalOrbitals(l) > 0:

       if equation == "schroedinger":
          blockMatrices (l, -(l+1), ...)
          solve  (T + V) x = E S x              # size N
          kept = all N solutions, in order of energy
          A = x;  B = 0;  kappa of the solutions = 0

       if equation == "scalar":
          blockMatrices for each kappa in kappaList(l)
          # Average W and RS over the kappa of this l, weighting
          #   each by its number of states.
          W  = sum over kappa of numStatesOfKappa(kappa) * W(kappa)
               / (2 * (2l + 1))
          RS = the same average of RS(kappa)
          solveRelativistic (S, T, V, W) -> kept solutions
          kappa of the solutions = 0

       if equation == "dirac":
          for kappa in kappaList(l):
             blockMatrices (l, kappa, ...)
             solveRelativistic (S, T, V, W) -> kept solutions
             kappa of the solutions = kappa

       if equation == "dirac_high_j":
          kappa = -(l + 1)                      # j = l + 1/2 only
          blockMatrices (l, kappa, ...)
          solveRelativistic (S, T, V, W) -> kept solutions
          kappa of the solutions = kappa

       from the kept solutions of each block, take the lowest
       numTotalOrbitals(l) in energy and store each as a `solution`
       with n = (its place in that order) + l

For l = 0 there is one kappa, and the average is that one matrix.
In `dirac`, numTotalOrbitals(l) solutions are taken from each of
the two kappa blocks of l (DESIGN 25.7).

    subroutine solveRelativistic (S, T, V, W)
       c2 = lightSpeed^2
       build the 2N x 2N matrices

              | V        T            |          | S     0        |
          H = |                       |      G = |                |
              | T    W/(4 c2) - T     |          | 0   T/(2 c2)   |

       solve  H x = E G x  with dsygv (ITYPE = 1, JOBZ = 'V')
       if dsygv reports failure:  stop, naming l and kappa

       numNegative = number of energies below -c2
       if numNegative != N:
          stop "the solve for l, kappa gave numNegative solutions
                on the negative-energy branch where N were
                expected"

       kept = solutions N+1 .. 2N, in order of energy
       for each:  A = x(1..N);  B = x(N+1..2N)

`dsygv` returns the energies in increasing order and scales each
solution so that x^T G x = 1, which is the normalization of
DESIGN 25.4. The Schroedinger solve uses the same routine with G = S.

### 51.9 Finishing a solution (`contractResults.f90`)

For each stored solution, with the matrices of its block:

    c2 = lightSpeed^2
    largeNorm   = A^T S A                  # 1 for "schroedinger"
    smallWeight = B^T T B / (2 c2)         # 0 for "schroedinger"
    meanRadius  = A^T RL A  +  B^T RS B / (4 c2)
    meanRadiusLarge = A^T RL A / largeNorm
    #   (Added 2026-12-25, DESIGN 25.8's record: the mean of r over
    #   the large part alone. largeNorm is the large part's share of
    #   the one electron, so the division makes it the mean of a
    #   distribution of 1. Equal to meanRadius for "schroedinger".)

    # Fix the sign: positive next to the nucleus (DESIGN 25.8).
    originValue = sum over m of A(m) * norm(m)
    if originValue < 0:  A = -A;  B = -B

`originValue` is the limit of P(r) / r^(l+1) as r goes to zero: every
Gaussian is 1 there, so only the coefficients on the plain functions
remain. It is never small for a solution, which is why the sign is
taken there and not from A(1), the coefficient of the smallest
exponent: for a core orbital A(1) is rounding noise.

    # The coefficients for waveFn.dat (DESIGN 25.8): on the plain
    #   functions r^l exp(-a r^2), with the large component alone
    #   scaled to hold one electron.
    for m in 1..N:
       packed(m) = A(m) * norm(m) / sqrt(largeNorm)

    # Spread onto the positions of the full Gaussian list, with a
    #   zero wherever l does not use an exponent.
    fileCoeffs(:) = 0
    count = 0
    for i in 1..maxNumBasisGaussians:
       if selectGaussians(i, l) == 1:
          count += 1
          fileCoeffs(i) = packed(count)

`largeCoeffs` and `smallCoeffs` are spread onto the full list the
same way, holding A(m) * norm(m) and B(m) * norm(m), so that the
record states them on the plain functions of DESIGN 25.3 with no
scaling for a reader to undo.

### 51.10 Output (`contractOutput.f90`)

**`waveFn.dat`**, for every equation but "dirac". Opened as a
new file. Written with `writeLabel` and `writeData` of
`O_WriteDataSubs`, in the order of `contract`'s `printWaveFns`:

    NUM_ALPHA_S_P_D_F     numBasisGaussians(1..4)
    ALPHAS                basisAlphas(1..maxNumBasisGaussians)
    NUM_CORE_RADIAL_FNS   the total number of core orbitals, three
                          times
    NL_RADIAL_FUNCTIONS   (written only if there is a core orbital)
       for l in 0..3, for each core orbital of l in order of energy:
          1, 1                         # one component; in all bases
          n, l, 2*l, 2*(2*l+1), 1
          fileCoeffs(1..numBasisTerms(l))
    NUM_VALE_RADIAL_FNS   the number of valence orbitals in the
                          minimal, the full and the extended basis
    NL_RADIAL_FUNCTIONS
       for l in 0..3, for each valence orbital of l in order of
       energy:
          1, basisID
          n, l, 2*l, 2*(2*l+1), 1
          fileCoeffs(1..numBasisTerms(l))

`writeData` prints a real number with eight digits after the first.

**`basisContract.toml`**, for every equation. Opened as a new
file and written with plain formatted writes: real numbers with
sixteen digits, text values in double quotes.

    program = "basisContract"
    element = "si"
    equation = "scalar"
    nucleus_model = "point"
    light_speed_factor = 1.0
    light_speed = 137.035999...
    atomic_number = 14.0
    nuclear_alpha = 20.0
    num_potential_gaussians = 30
    max_num_gaussians = 21
    min_alpha = 0.12
    max_alpha = 200000.0
    alphas = [ ... ]
    num_core_orbitals = [2, 1, 0, 0]
    num_vale_orbitals_mb = [1, 1, 0, 0]
    num_vale_orbitals_fb = [1, 1, 1, 0]
    num_vale_orbitals_eb = [1, 1, 1, 0]

    [[solution]]
    n = 2
    l = 1
    two_j = 0                # twice j; 0 when the equation has no j
                             #   ("schroedinger" and "scalar")
    role = "core"            # or "minimal", "full", "extended"
    energy = ...
    mean_radius = ...        # large and small parts together
    mean_radius_large = ...  # the large part alone
    small_weight = ...
    large_coeffs = [ ... ]   # dirac only
    small_coeffs = [ ... ]   # dirac only

with one `[[solution]]` table for each stored solution, in the order
l, then kappa as `kappaList` gives it, then energy.

**`basisContract.out`** holds the echo of the input from `readData`,
then for each block its l, kappa, size, the number of solutions on
the negative-energy branch, and the energies of the kept solutions.

If `lightSpeedFactor` is not 1, the first line of `waveFn.dat` cannot
carry a note (the engine reads that file from its first line), so
the note goes at the head of the other two files, and **`waveFn.dat`
is not written at all**: a basis made with a changed speed of light
is a test result and must not be mistaken for a basis.

### 51.11 The main program (`basisContract.f90`)

    read and check the input                       (51.6)
    solve the blocks                               (51.8)
       finishing each stored solution as its block is solved,
       while the matrices of that block still exist (51.9)
    write basisContract.toml                       (51.10)
    if equation != "dirac" and lightSpeedFactor == 1:
       write waveFn.dat                            (51.10)
    close basisContract.out

The program takes no command-line argument.

### 51.12 Tests

**`radialIntegralTest.f90`** is built in `src/atomicBasis/` and
linked with the engine's Gaussian integral library
(`imagoGaussIntegrals`), in the way `massVelKernelTest` is in
`src/imago/auxiliary/CMakeLists.txt`. It reads nothing and prints
one line for each comparison: what was compared, the two values and
their relative difference. It makes checks A and B of DESIGN 25.9.

*Check A, quadrature.* For l in 0..3, each kappa of l, and each pair
drawn from the exponents 0.12, 1, 30, 1000 and 200000: every
`termIntegral` that `blockMatrices` makes (S, T, RL, RS; V and W
with the nuclear weight at alpha_nuc = 20 and with one Gaussian
weight of exponent 0.5), against the same integral done numerically.
The numerical integral uses the substitution r = t / sqrt(p), with p
the sum of the exponents, and Simpson's rule in t from 0 to 12 with
24000 steps; the integrand is built by evaluating the two functions
from their term lists and the weight from its definition, so the
test shares the term lists with the program and nothing else.

*Check B, the engine's kernels.* For l in 0..3 and each pair of the
same exponents, with all positions at the origin:

    kernel            call                        compares with
    overlap2CIntg     (a1, a2, A, B, sw, sh)      S integral
    kinetic2CIntg     (a1, a2, A, B, sw, sh)      T integral
    electron3CIntg    (a1, a2, 0.5, A, B, C, ..)  Gaussian weight
    nuclear3CIntg     (a1, a2, 20, A, B, C, ..)   nuclear weight,
                                                  with coefficient 1

    l    switch sw    entry of sh    angular constant
    0    17           (1, 1)         4 pi
    1    34           (2, 2)         4 pi / 3
    2    68           (5, 5)         4 pi / 15
    3    136          (10, 10)       4 pi / 105

The engine's value is the entry of `sh` divided by the angular
constant; the program's value is the `termIntegral` between two
large-component functions without `norm`. The switch is 2^l for the
first function plus 16 * 2^l for the second, as `integrals.F90`
forms it. The angular constant is the integral over all directions
of the square of the angular function of that entry (1; x/r; xy/r^2;
xyz/r^3).

**`src/tests/test_basis_contract.py`** runs the test program and
`basisContract` itself. It is skipped when the executables are not
installed.

- Checks A and B: the four summary lines that `radialIntegralTest`
  prints last are below these limits, set from the first run
  (2026-12-20, `jobs/claude/basis_contract/build`), which gave the
  values in the last column:

      summary line                            limit     first run
      MAX_RELATIVE_DIFFERENCE_A               1e-8      5.7e-10
      MAX_RELATIVE_DIFFERENCE_A_ONE_TERM      1e-12     3.3e-14
      MAX_RELATIVE_DIFFERENCE_KINETIC_KAPPA   1e-8      1.2e-10
      MAX_RELATIVE_DIFFERENCE_B               1e-13     6.1e-16

  The first line covers every comparison of check A. The second
  covers those in which each function has one term. The gap between
  them is not an error in either method: a small-component function
  of two terms changes sign, and between exponents as far apart as
  0.12 and 200000 the positive and negative parts of the integral
  cancel to about six digits, so ten remain. The third line settles
  which side loses them. It compares T made from the two-term
  functions (j = l - 1/2) with T made from the one-term functions
  (j = l + 1/2), which DESIGN 25.4 says are equal, and it involves
  no numerical integration; the lines of this comparison begin with
  K. Those matrix entries are themselves very small beside the
  diagonal, since the two functions hardly overlap.
- Check C: for silicon, the input of `share/atomicBDB/si/contract1_si`
  rewritten with `EQUATION schroedinger`, run beside `contract` on
  the same `gauss.fit`; the energies in the two output files agree
  to the digits printed, and the coefficients in the two
  `waveFn.dat` files agree up to the sign of each function.
- Check D: the same input with "scalar", "dirac" and "dirac_high_j",
  at `LIGHT_SPEED_FACTOR` 1, 2, 4, 8 and 16; the difference of each
  core and minimal-basis energy from the "schroedinger" energy falls
  by a factor between 3.9 and 4.1 at each step. Larger factors are
  not used: rounding in the 2N problem grows as the square of the
  factor and swamps the difference from about 100 on (DESIGN 25.9).
- Check E: Z = 1 and Z = 26, `EQUATION dirac`, `NUCLEAR_ALPHA` 0, an
  empty `gauss.fit`, a list of 40 exponents from 0.01 to 1e8, and
  one orbital asked for from each of s, p, d and f, so that the
  lowest energy of each of the seven kappa blocks is returned. Each
  is compared with the closed formula of DESIGN 25.9, as a fraction
  of the energy. The limits are set from the first run (2026-12-20,
  `jobs/claude/basis_contract/r2_hydrogenic_z*`):

      Z     blocks judged    limit     first run, largest
      26    s, p, d, f       1e-6      1.1e-7  (4f)
      1     s                1e-10     3.3e-12 (1s)
      1     p                1e-6      1.4e-8  (2p)

  The d and f blocks of Z = 1 are run but not judged. The 3d and 4f
  orbitals of hydrogen reach out to tens of Bohr, and the smallest
  exponent of this list, 0.01, cannot follow them: the first run
  gave 2e-3 and 8e-2 there. That measures the list, not the program,
  and Z = 26 judges the same blocks with a list that fits them.

  The test also requires of every one of these solutions that the
  two j of one l come out in the right order (j = l - 1/2 lower), a
  check that needs no formula.

How the test file is to be built:

- It starts three programs and no others: `radialIntegralTest`,
  `basisContract` and `contract`. Their names are constants of the
  module, and a name is checked against that set before it is joined
  to the directory of installed programs ($IMAGO_BIN, or
  $IMAGO_DIR/bin), as ARCHITECTURE 13 requires. Each is started with
  a list of arguments and `shell=False` written out. A test whose
  program is not installed is skipped, with a reason that says which.
- `basisContract` and `contract` read files of fixed names from the
  directory they are started in, so each run gets a directory of its
  own from pytest (`tmp_path_factory`), and nothing is written into
  the source tree or the installed database.
- The silicon input comes from `$IMAGO_DATA/atomicBDB/si/`
  (`contract1_si` and `gauss.fit`), `$IMAGO_DATA` being the variable
  the rest of the suite finds the database by; the checks that need
  it are
  skipped if it is absent. `contract1_si` is read as label and value
  lines, and `basisContract.dat` is written from the values after
  each has been rebuilt as a number, never by copying its text.
  `contract` is given the copied `contract1_si` as `contract.dat`
  and the one argument "0" (no plots).
- Check C compares energies to 1e-6 Hartree, since `contract.out`
  prints six decimal places, and each function of `waveFn.dat` to
  1e-7 of its largest coefficient, since the file prints eight
  digits; the sign of a whole function may differ, and every other
  number of the two files must be equal.
- The runs of check D are shared: one fixture runs each equation at
  each factor once.
- The closed formula of check E is not computed as DESIGN 25.9
  writes it. Its bracket is the difference of two nearly equal
  numbers, and c^2 multiplies the rounding that is left. With
  x = (Z/c)^2 / (n - |kappa| + g)^2 and s = sqrt(1 + x) the bracket
  is -x / (s (1 + s)), in which nothing cancels. A test of the
  formula itself (a very large c must give -Z^2 / (2 n^2)) failed
  with the first form and passes with the second.

The silicon runs that checks C and D already make also serve these
tests, which need no outside reference:

- every function of every `waveFn.dat` written is positive next to
  the nucleus (51.9);
- `waveFn.dat` is written for every equation but "dirac" at a factor
  of 1 and for no other run, and the record holds `large_coeffs` and
  `small_coeffs` for "dirac" only (51.10);
- a second run in a directory that holds results ends with a return
  code that is not zero and leaves the record as it was (51.6);
- the silicon input with one entry of its d list changed, so that
  the list has a gap, ends with a return code that is not zero,
  writes no `waveFn.dat` and no record, and says "gap" (51.6);
- the "scalar" energy of the 2p and 3p orbitals lies within a
  hundredth of the splitting of the weighted average of the two
  "dirac" energies (the first run gave 1.4 thousandths for 2p; the
  agreement is not exact, since the equation is averaged and not its
  solutions);
- the s energies of "scalar", "dirac" and "dirac_high_j" are equal;
- for 2p and 3p, j = l - 1/2 has the lower energy and the smaller
  mean radius, and the small-component weight lies between 0 and
  0.01.

First run of the whole file: 2026-12-21, 19 tests, all passing, with
the programs in `jobs/claude/basis_contract/bin`; 20 with the test
of a list with a gap, added the same day.

Checks C to E for the other first-wave elements, the runs at Z = 14
and Z = 80 of check E, and check F are made by hand under
`jobs/claude/basis_contract/` and their results recorded in
DESIGN 25.

### 51.13 Things a coder could get wrong

1. **The order within a line of `gauss.fit`** is coefficient, then
   exponent.
2. **`termIntegral` for the nuclear weight has weightPower -1.**
   The lowest total power is then 2l + 1 between large functions and
   2l - 1 between small functions of j = l - 1/2, which is 1 for
   p (j = 1/2). It is never negative; `gaussMoment` stops if it is.
3. **The kept solutions are the upper N, not the lower N.** `dsygv`
   returns the negative-energy solutions first.
4. **W enters as W / (4 c^2) and the right-hand matrix as
   T / (2 c^2).** A factor of two misplaced in either still gives a
   plausible spectrum for light atoms; check D catches it, because
   the differences then fail to fall as the inverse square.
5. **`scalar` averages W and RS, never the solutions.**
6. **`norm(m)` appears twice:** inside the matrices, and again when
   the coefficients are converted for the files (51.9).
