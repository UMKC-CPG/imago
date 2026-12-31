## 73. The Force on the Atoms: the Terms of the Basis Functions

**Status: coded 2026-12-30 on the root process only; since
2026-12-31 its two walks over pairs of atoms are dealt among
the processes by PSEUDOCODE 76. The checks of 73.11
hold, with one result that needs a ruling: the total force on
the reference water is 6 percent above the finite difference of
the energy (check 7), and the whole of that gap is measured to
be the piece that task F1 is about. The three points of 73.10
were ruled on 2026-12-30. Committed `79e0713`; not installed.**

Implements DESIGN 42.6 (from the engine's functions to all basis
functions), 42.7 (the density matrices by pair and cell), 42.8
(the loop over pairs of atoms, terms 1 to 4) and 42.9 (the core
blocks of the Hamiltonian). Parent architecture: ARCHITECTURE
20.3, stages 2 and 3, and 20.5: this code is in `forces.F90`,
module `O_Force`. The stage of PSEUDOCODE 70 calls it.

Lengths are in bohr and energies in hartree throughout.

### 73.1 What the Section Adds and Changes

- **New, in `O_Force`:** `formCoreBlocks` (73.5),
  `formAllFunctionDensities` (73.6), `basisFunctionForce` (73.7),
  and the walk they share, `walkAtomPair` (73.4).
- **Changed, in `setupSCF`:** three releases at the end of the
  setup are not made in a run that asked for a force (73.3).
- **New, in the generator of the integrals:** the overlap
  derivative under its own name (73.9; task F4).

### 73.2 What the Section Takes from the Running Program

Read from the code on 2026-12-30 at commit `4c25018`:
`gaussOverlapKE` in full, and `gaussOverlapNP` and
`gaussOverlapEP` by comparison with it, `nuclearPE`,
`electronicPE`, `elecPotGaussOverlap`, `dealPairRange`
(`integrals.F90`); `multWithBasisFn1`, `applyPhaseFactors`,
`kPointLatticeOriginShift`, `saveCurrentPair` and the saving
routines it calls (`intgSaving.F90`); `initializeAtomSite`,
`initializePotSite` (`basis.f90`); the end of `setupSCF`
(`imago.F90`); the interfaces of the derivative routines
(`gaussIntegrals.f90`).

**Three things DESIGN 42.15 says are held are in fact
released,** all by `setupSCF` when the integrals are done, on
every process:

- `secondCleanUpIntegrals` releases `coreValeOL`
  (`coreValeOLGamma`), the overlap of the core functions with
  the valence functions at each k-point. DESIGN 42.15 says it is
  left in memory. It is not.
- `cleanUpGaussRelations` releases the four tables of ranges:
  `alphaDist`, `alphaCenter`, `alphaNucDist`, `alphaPotDist`.
- `cleanUpBasis` releases the contraction coefficients and the
  angular tables that `initializeAtomSite` copies from (unless
  the run is a field job).

73.3 keeps all three in a force run. DESIGN 42.15 is corrected
with this section.

**The functions of an atom, and where each sits in a matrix.**

- `initializeAtomSite (atom, slot, ...)` fills, for slot 1 or
  2: the number of primitive Gaussians (`currentNumAlphas`) and
  their exponents (`currentAlphas`, rising); for each primitive
  the number of angular components it carries
  (`currentlmAlphaIndex`: 1, 4, 9 or 16); for each basis
  function its angular component (`currentlmIndex`, 1 to 16) and
  its contraction coefficients (`currentBasisFns (primitive,
  function, slot)`); the numbers of valence and core functions;
  the element; the position.
- Within an atom the VALENCE functions come first and the core
  functions after them: function m of atom a is valence function
  `atomSites (a)%cumulValeStates + m` for `m <= numValeStates`,
  and core function `atomSites (a)%cumulCoreStates + (m -
  numValeStates)` beyond.
- An integral routine returns a block `(16, 16)` over the
  angular components of two primitives, or `(16, 16, 3)` for a
  derivative. `l1l2Switch` tells it which components to fill and
  is formed from the two values of `currentlmAlphaIndex` as the
  setup forms it.
- The setup contracts a block to basis functions in two steps:
  with the functions m2 of the second atom whose component does
  not exceed what the primitive carries (`currentlmIndex (m2, 2)
  <= currentlmAlphaIndex (a2, 2)`), then with all functions m1
  of the first atom over the primitives used.

**The matrix at a k-point** (`applyPhaseFactors`,
`kPointLatticeOriginShift`, `saveCurrentPair`). For atoms `i <=
j`, with `latticeVector` from `findLatticeVector (tau_i -
tau_j)` and the second atom placed at `tau_j + latticeVector +
cellDimsReal (:, cell)`:

    M_k (mu on i, nu on j) = sum over cells of
          phaseFactor (k, cell) * exp (i k . latticeVector)
          * I (mu at tau_i, nu at the placed second atom)

`phaseFactor (k, cell)` of `O_KPoints` is `exp (i k .
cellDimsReal (:, cell))`. The blocks are stored as
`valeVale (vale of i, vale of j)`, `coreVale (core of i, vale of
j)` with its other half `coreVale (core of j, vale of i)` taken
from the conjugate transpose, and `coreCore` likewise. For `i ==
j` the block is stored once.

**The walk over the cells and the primitives of a pair**
(`gaussOverlapKE`; `gaussOverlapNP` is the same text with
another integral call):

    sep2 = |tau_i - tau_j - latticeVector|^2
    limit = alphaDist (1, 1, element of i, element of j)
    if sep2 > limit: the pair contributes nothing
    maxRadius2 = sep2 + limit + 2 sqrt (sep2 limit)
    for cell = 1 .. numCellsReal:
       if cellSizesReal (cell) > maxRadius2: leave
       B = tau_j + latticeVector + cellDimsReal (:, cell)
       d2 = |tau_i - B|^2
       if d2 > limit: next cell
       for l = 1 .. min (n1, n2):
          if alphaDist (l, l, e1, e2) < d2: leave this loop
          the pair (l, l)
          the pairs (a, l), a = l + 1 .. n1, until the first with
             alphaDist (a, l, e1, e2) < d2
          the pairs (l, b), b = l + 1 .. n2, until the first with
             alphaDist (l, b, e1, e2) < d2

Every pair of primitives is tested by its own entry of
`alphaDist`.

**The third centre of the nuclear term** (`nuclearPE`), for one
pair of primitives `(a, b)` at squared distance `d2`:

    centre = alphaCenter (a, b, e1, e2) * (tau_i - B) + B
    for each potential site m with nucCharge >= smallThresh:
       range = (1 - d2 / alphaDist (a, b, e1, e2))
               * alphaNucDist (a, b, element of m, e1, e2)
       vector = centre - cartPos (m), less its nearest lattice
                vector (latticeVector2)
       if |vector|^2 > range: next site
       for each cell n, leaving when cellSizesReal (n) exceeds
             |vector|^2 + range + 2 sqrt (|vector|^2 range):
          if |vector - cellDimsReal (:, n)|^2 > range: next cell
          C = cartPos (m) + latticeVector2 + cellDimsReal (:, n)
          the integral with the screened nucleus (exponent
             nucAlpha of the type) at C, entering the matrix
             multiplied by MINUS the nuclear charge

**The third centre of the potential term** (`electronicPE`):
the same, for each potential Gaussian of each site, with `range
= (1 - d2 / alphaDist (a, b, e1, e2)) * alphaPotDist (a, b,
number of the Gaussian within its type, e1, e2, element of the
site)`, and entering the matrix with the factor one. The setup
visits the sites of a type as `potTypes`' first site and the
`multiplicity - 1` after it.

**A shortcut of the setup that the force does not copy.**
`gaussOverlapEP` keeps, for each pair of atoms and each cell, a
bit that it clears when a potential Gaussian of the type in hand
finds no site in range, and later (sharper) Gaussians of the
same type skip that pair and cell. That removes only integrals
that the test of `electronicPE` would also remove, provided the
range does not grow with the exponent of the potential Gaussian.
The force applies the tests of `electronicPE` themselves. The
reference runs on one and on two processes give the same
energies although the bits are inherited differently there,
which is evidence that the shortcut removes nothing else; test 4
of DESIGN 42.14 would show a difference if it did.

**The derivative routines** (`O_GaussianIntegrals`): 
`dkinetic2CIntg (a1, a2, A, B, l1l2switch, sh)`,
`dnuclear3CIntgCB (a1, a2, a3, A, B, C, l1l2switch, sh)`,
`delectron3CIntgCB (a1, a2, a3, A, B, C, l1l2switch, sh)`, each
returning `sh (16, 16, 3)`, the derivative with respect to B
(DESIGN 42.8; note 2). The ordinary routines `overlap2CIntg`,
`kinetic2CIntg`, `nuclear3CIntg`, `electron3CIntg` return `sh
(16, 16)`.

**From the stage:** `valeRho` and `valeEnergyRho` (PSEUDOCODE
70.7); `vhat` (`forceInputs%modifiedPot`); `forceByTerm`.
**Sites and atoms:** site s is atom s (checked in PSEUDOCODE
70.6). **Lattice and k-points:** `numCellsReal`, `cellDimsReal`,
`cellSizesReal`, `findLatticeVector`, `numKPoints`, `kPoints`,
`phaseFactor`, all held until `cleanUpSCF`.

### 73.3 The Change to `setupSCF`

```
keepForForce = (doForce_SCF == 1) and (mpiRank == 0)

if not keepForForce:
   call secondCleanUpIntegrals
   call cleanUpGaussRelations
if (doField_SCF /= 1) and (not keepForForce):
   call cleanUpBasis
```

**Only the root process keeps them,** because only the root runs
the stage in the first version (73.10, item 2). A worker process
releases all three at the end of the setup as it does today, so
nothing is left allocated on a process that has no stage to
release it. When the loops are dealt (task F26) the workers will
need the three sets too, and the condition and the release change
together in that section.

**PSEUDOCODE 76.3 replaces this condition** (2026-12-31): in a
force run every process keeps the basis and the range tables,
and only the root keeps the core-valence overlap. What is said
below about the root holds as written.

The root releases all three in `computeForce`, by the same three
calls (`cleanUpBasis` only if `doField_SCF /= 1`, as in the
setup), on both paths by which the stage can end: its last step,
and the early return of a run whose cycle did not converge
(PSEUDOCODE 70.6, steps 1 and 8). A refusal stops the run and
releases nothing. The comment in `setupSCF` says what is kept and
why: the force is made of the same integrals as the matrices,
with the same ranges and the same contraction, after the cycle.
A run without a force is unchanged.

The memory this keeps through the cycle is one matrix of
`coreDim` by `valeDim` for each k-point and the four range
tables, of which `alphaPotDist` is the largest.

### 73.4 `walkAtomPair`: One Statement of the Walk

The walk of 73.2 over the cells and pairs of primitives is
needed twice here (73.5, 73.7). It is written once, as a routine
that calls a procedure given to it for every pair of primitives
it reaches:

```
subroutine walkAtomPair (i, j, onCellStart, onPrimitivePair,
      onCellDone)
   call initializeAtomSite for the two atoms (slots 1 and 2)
   the tests and loops of 73.2
   for each cell that passes the test on its distance:
      call onCellStart (cell)
      for each pair of primitives (a, b) of the cell:
         call onPrimitivePair (a, b, B, d2)
      call onCellDone (cell)
```

The atom data of the two slots and the lattice vector of the
pair are module variables of `O_Force` that the three procedures
read.

**The third centres are found by two helpers** that both 73.5
and 73.7 call, so that the tests of `nuclearPE` and
`electronicPE` (73.2) are stated once:

```
subroutine nearestImageOfSite (centre, m, vector, imagePosition)
   latticeVector2 = findLatticeVector (centre - cartPos (m))
   vector = centre - cartPos (m) - latticeVector2
   imagePosition = cartPos (m) + latticeVector2

subroutine listThirdCentres (vector, imagePosition, range,
      numCentres, centres)
   numCentres = 0
   if |vector|^2 > range: return
   for each cell n, leaving when cellSizesReal (n) exceeds
         |vector|^2 + range + 2 sqrt (|vector|^2 range):
      if |vector - cellDimsReal (:, n)|^2 > range: next cell
      numCentres += 1
      centres (:, numCentres) = imagePosition + cellDimsReal (:, n)
```

The first is called once for a pair of primitives and a site;
the second once for the nucleus of the site and once for each
potential Gaussian of its type, each with its own range. The
setup stages are NOT changed to call it: they are four tested
copies, and making them share one walk is a
change to the setup that this section does not need (it is noted
as task F27). What guards the force against a difference between
this walk and theirs is the test of 73.5.

### 73.5 `formCoreBlocks`: the Hamiltonian over All Functions

Called before the pair loop when `coreDim > 0` (DESIGN 42.9).

```
subroutine formCoreBlocks (modifiedPot)

   allocate hamAll (allDim, allDim, k) and overlapAll likewise,
      allDim = valeDim + coreDim, the valence functions first and
      the core functions after them (the order of 73.6), zero

   for each pair of atoms i <= j of which at least one has core
         functions:
      pairHam (:, :, k) = 0;  pairOverlap (:, :, k) = 0
      call walkAtomPair (i, j, startCellOfBlocks,
            addPrimitiveToBlocks, addCellToPair)
      apply the origin shift exp (i k . latticeVector) by
         kPointLatticeOriginShift itself
      store the block at (functions of i, functions of j), and
         for i /= j its conjugate transpose at (functions of j,
         functions of i)
```

The three blocks that 73.6 reads are parts of the two arrays:
`H_vc = hamAll (valence, core)`, `H_cc = hamAll (core, core)`,
`S_cc = overlapAll (core, core)`. The valence-valence block is
filled only for the pairs the loop visits and is read only by the
test below. Function m of atom a is at `cumulValeStates (a) + m`
for a valence function and at `valeDim + cumulCoreStates (a) + (m
- numValeStates)` for a core function (73.2).

`startCellOfBlocks (cell)` sets to zero the two half-contracted
accumulators of the cell. `addPrimitiveToBlocks (a, b, B, d2)`
forms, for the pair of primitives, one block `(16, 16)`:

```
   block = kinetic2CIntg (a, b)
   block += the sum of nuclearPE's walk over the third centres,
            each nuclear3CIntg times minus the nuclear charge
   block += for every potential Gaussian k of every site, by
            electronicPE's walk: electron3CIntg * modifiedPot (k, 1)
   overlapBlock = overlap2CIntg (a, b)
   contract both with the functions of the second atom, as the
      setup does (73.2)
```

`addCellToPair (cell)` contracts with the functions of the first
atom (`multWithBasisFn1`) and adds the result into `pairHam (:,
:, k)` and `pairOverlap (:, :, k)` times `phaseFactor (k, cell)`
(`applyPhaseFactors`). The three routines named in this
subsection are those of `O_IntgSaving` that the setup calls; they
are called, not copied.

**The test this pass carries** (DESIGN 42.9). A switch, used by
the test and not by a production run (the module parameter
`testCoreBlocks`, `.false.` in the source; the test build sets
it), makes the routine form the blocks for ALL pairs, with the
fitted potential v (`potCoeffs` of `O_Potential`) in place of
`vhat`, and then the Hamiltonian and overlap in the
orthogonalized functions,

    H' = H_vv - O^H H_cv - H_vc O + O^H H_cc O

and `S'` by the same expression with the blocks of the overlap,
whose eigenvalues must be those of the converged run. Because v
is the output potential and the run solved with the potential it
started from, the agreement is to the convergence of the run and
no closer; the test is made on a run converged to 1e-10.

**The printed summary** (DESIGN 42.9): over all k-points, the
largest element in magnitude and the root-mean-square element of
`H_vc - O^H H_cc`, and the core function and atom of the
largest. They are printed by 73.6, which is where that matrix is
formed. The fourth line, the size of term 8 on the atom that
feels it most, is filled by 73.7.

### 73.6 `formAllFunctionDensities`

For each k-point (DESIGN 42.6), with `P' = valeRho`, `W' =
valeEnergyRho`, `O = coreValeOL (:, :, k)`:

```
allocate rhoAll (allDim, allDim, k) and energyRhoAll likewise,
   allDim = valeDim + coreDim, valence functions first

P_vv = P'            P_cv = -O P'
P_vc = -P' O^H       P_cc =  O P' O^H        -> rhoAll

the same four blocks from W'                 -> energyRhoAll

if coreDim > 0:
   G = P' (H_vc - O^H H_cc) - W' O^H (1 - S_cc)
   energyRhoAll_vc += G;   energyRhoAll_cv += G^H

release valeRho, valeEnergyRho, and the two arrays of 73.5
```

`energyRhoAll` is `Wtilde` of DESIGN 42.6. The products are
formed with `zgemm` (`dgemm`). In the build for the zone centre
there is one k-point and every array is real.

**Term 8 apart, for the summary.** The pair loop adds the part
of term 2 that comes from G into a slot of its own when asked
(73.7), so that its size on each atom can be printed.

### 73.7 `basisFunctionForce`: the Loop over Pairs of Atoms

```
subroutine basisFunctionForce (firstAtom, lastAtom, modifiedPot)

   for each pair of atoms i <= j with i in the range given (the
         stage passes every atom; a deal would pass a part):
      pairFactor = 2 if i < j, 1 if i == j        (DESIGN 42.7)
      call walkAtomPair (i, j, startCellOfForce, addPrimitiveForce,
            noCellWork)
```

with, at the start of each cell (`startCellOfForce`, before its
primitives):

```
   -- The density matrices of this pair and cell (DESIGN 42.7):
   for mu on i, nu on j:
      D  (mu, nu) = Re sum_k phaseFactor (k, cell)
            * exp (i k . latticeVector) * rhoAll (nu, mu, k)
      Dw (mu, nu) = the same with energyRhoAll
   -- Half-way to the primitives (DESIGN 42.8): for each
   --   primitive a of atom i, component lm1, function nu of j:
      halfD (lm1, a, nu) = sum over mu on i with
            currentlmIndex (mu, 1) == lm1 of
            currentBasisFns (a, mu, 1) * D (mu, nu)
      halfDw likewise
```

and for each pair of primitives `(a, b)`:

```
subroutine addPrimitiveForce (a, b, B, d2)

   -- The density matrices on this pair of primitives:
   for lm1 <= currentlmAlphaIndex (a, 1),
       lm2 <= currentlmAlphaIndex (b, 2):
      Dprim (lm1, lm2) = pairFactor * sum over nu on j with
            currentlmIndex (nu, 2) == lm2 of
            halfD (lm1, a, nu) * currentBasisFns (b, nu, 2)
      Dwprim likewise

   contract (block3) = for each direction x:
         sum over lm1, lm2 of Dprim (lm1, lm2) * block3 (lm1, lm2, x)

   -- Term 1. One call gives the derivative with respect to B.
   call dkinetic2CIntg (alpha_a, alpha_b, tau_i, B, l1l2Switch, dB)
   g = contract (dB)
   derivative (:, j, termKinetic) += g
   derivative (:, i, termKinetic) -= g

   -- Term 2, with the weight -Wtilde.
   call doverlap2CIntg (alpha_a, alpha_b, tau_i, B, l1l2Switch, dB)
   g = the same contraction with Dwprim
   derivative (:, j, termOverlap) -= g
   derivative (:, i, termOverlap) += g

   -- Terms 3 and 4: the third centres.
   for each potential site m and cell that nuclearPE's walk
         reaches, with C the placed nucleus:
      call dnuclear3CIntgCB (alpha_a, alpha_b, nucAlpha, tau_i, B, C,
            l1l2Switch, dB)
      call dnuclear3CIntgCB (alpha_b, alpha_a, nucAlpha, B, tau_i, C,
            the switch with the two atoms exchanged, dAtransposed)
      dA (lm1, lm2, x) = dAtransposed (lm2, lm1, x)
      gB = -nucCharge * contract (dB)
      gA = -nucCharge * contract (dA)
      derivative (:, j, termNuclear) += gB
      derivative (:, i, termNuclear) += gA
      derivative (:, m, termNuclear) -= gA + gB

   for each potential site m, each Gaussian k of its type, and
         each cell that electronicPE's walk reaches for that
         Gaussian, with C the placed site:
      the same two calls of delectron3CIntgCB with alpha_k
      gB = modifiedPot (k, 1) * contract (dB);  gA likewise
      derivative (:, j, termPotential) += gB
      derivative (:, i, termPotential) += gA
      derivative (:, m, termPotential) -= gA + gB
```

After the loop `forceByTerm (:, s, t) -= derivative (:, s, t)`.

**Notes.**

1. **A pair with `i == j`** is walked like any other: its cells
   other than the zero cell are images, and for the two-centre
   terms the two contributions fall on the same atom and cancel,
   as DESIGN 42.8 says. The three-centre terms of such a pair do
   not cancel, because the third centre is another atom.
2. **The other half of the matrix** (`j < i`) is carried by
   `pairFactor` and by taking the real part in D (DESIGN 42.7).
3. **The exchanged call** for the derivative with respect to A
   passes the primitives and centres in the other order and
   forms `l1l2Switch` with the two values of
   `currentlmAlphaIndex` exchanged; the block it returns is
   indexed (component of j, component of i) and is transposed
   before the contraction.
4. **Term 8 apart.** When the summary is wanted, the overlap
   contraction is made a second time with only the part of
   `Dwprim` that comes from G (a third matrix carried beside
   `energyRhoAll`), into a slot that is printed and not added.
5. **Which integrals are skipped:** those the walks of 73.2
   skip, and no others (DESIGN 42.8).

### 73.8 How the Stage Calls the Section

In step 6 of `computeForce` (PSEUDOCODE 70.6):

```
if coreDim > 0: call formCoreBlocks (forceInputs%modifiedPot)
call formAllFunctionDensities
call basisFunctionForce (1, numAtomSites, forceInputs%modifiedPot)
release rhoAll, energyRhoAll
```

`basisFunctionForce` marks its four parts present itself, as the
routines of PSEUDOCODE 71 and 72 do. The test build (73.5) calls
`formCoreBlocks` also when `coreDim == 0`.

### 73.9 The Overlap Derivative in the Generator (Task F4)

`doverlap2CIntg (a1, a2, A, B, l1l2switch, sh)` with `sh (16,
16, 3)`: the derivative of `overlap2CIntg` with respect to B,
with the sign convention of `dkinetic2CIntg`. DESIGN 42.8 and
the ruling of 2026-12-29 require it to be a routine of the
generator under its own name, and `momentum2CIntg` to stay as it
is for the optical code.

**What the generator is, read from its source on 2026-12-30.**
`src/imago/gaussIntegrals.f90` is written by
`src/scripts/osrecurintg.py`, which takes the list of integrals
to write from its command line and calls, for each, a function
of `osrecurintgana.py` that builds the recurrence as text and a
second that prints the Fortran routine. The file in the
repository is reproduced byte for byte by the generator as
committed, with the command that DEBUG records
(`jobs/claude/force_basis_functions/regen_head/`):

    osrecurintg.py -p -o -k -e -n -m -mv -d -dk -dncb -decb -ko

So a routine is added by adding it to the generator and running
that command with one more option; the file is never edited by
hand. The engine compiles only `gaussIntegrals.f90`; the
vectorized file `gaussIntegrals.vec.f90` is not built and is not
changed.

**The mathematics.** A Gaussian basis function centred on B
depends on the electron's position r only through `r - B`, so
its derivative with respect to B is minus its derivative with
respect to r. The generator already makes the integral of one
function against the gradient of another with respect to r:
`momentum2CIntg` returns `<a| d/dr |b>` (the factor `-i hbar`
left out, as its option says). Therefore

    d<a|b>/dB = - <a| d/dr |b>

for every pair of angular components, and the new routine is the
momentum recurrence with every sign reversed. The recurrence
(`momentum` in `osrecurintgana.py`) has three kinds of term: the
starting element for two s functions, `preFactorMM (x) = 2 a1 PA
(x) * (s-s overlap)`; terms that multiply lower elements of the
same matrix, which keep their form when the whole matrix changes
sign; and one term that brings in an overlap element with the
factor `- a2/zeta` (when the first function is raised) or `+
a1/zeta` (when the second is). So reversing the sign of the
whole matrix means reversing the starting element and those two
overlap terms, and nothing else.

**The changes to the generator.**

```
osrecurintgrc.py:
   one more entry, "2CDOL": False      (two-centre derivative of
                                        the overlap)

osrecurintg.py:
   one more option, -do / --doverlap, default from "2CDOL", read
   as the other options are. It is NOT added to the list that
   the option -a / --all sets, because that list is the record
   of a path that does not run (BUG-013) and is not changed
   here.
   In main, after the block for dkinetic:
      if settings.doverlap:
         if settings.vectorize:
            stop with the message that this routine is not
            written in the vectorized form
         matrix_ol  = ana.overlap (triads, True, False, False)
         matrix_dol = ana.momentum (triads, False,
                                    reverse_sign = True)
         if settings.production:
            ana.print_production_doverlap (conversion, triads,
                  matrix_dol, matrix_ol, lam_sh_list, lam_pc_list,
                  f)
         else:
            ana.print_test_momentum_ana (conversion, triads,
                  matrix_dol, matrix_ol, f, reverse_sign = True)
            num.print_test_momentum_num (conversion, triads, f,
                  reverse_sign = True)
   The block stands after the one for dkinetic, so that the new
   routine follows dkinetic2CIntg in the file when the command
   lists the options in the order of the file.
   In the test program that the script writes (its main loop),
   after the block for dkinetic and under the same condition:
      call doverlap2CIntgAna (alphas (1), alphas (2), pos (:, 1),
            pos (:, 2), pc (:, :, :, 1), sh (:, :, :, 1))
      call doverlap2CIntgNum (the same, pc (:, :, :, 2),
            sh (:, :, :, 2), cell_size, step_size)
      print_pc_sh for x, y, z into DOverlx.dat, DOverly.dat,
            DOverlz.dat, on units of their own (13, 14, 15 past
            the base), which no other integral uses

osrecurintgana.py:
   add_momentum_overlap_terms (a, b, do_a, vectorize,
                               reverse_sign = False):
      the prefix " - zeta_b_zeta" / " + zeta_a_zeta" becomes
      " + zeta_b_zeta" / " - zeta_a_zeta" when reverse_sign
   momentum (triads, vectorize, reverse_sign = False):
      passes reverse_sign on to the two calls above; otherwise
      unchanged. With the default it returns what it returns now.
   print_production_doverlap (...):
      as print_production_momentum, with the name
      doverlap2CIntg, a head comment that says what the routine
      returns and why it is the momentum recurrence reversed, and
         preFactorMM (x) = -preFactorOL * 2 a1 * PA (x)
      for x = 1, 2, 3.
   print_test_momentum_ana (..., reverse_sign = False):
      with reverse_sign the routine it writes is named
      doverlap2CIntgAna and its three preFactorMM are negated;
      with the default it writes what it writes now.

osrecurintgnum.py:
   print_test_momentum_num (..., reverse_sign = False):
      with reverse_sign the routine it writes is named
      doverlap2CIntgNum, and its two helper functions are named
      noPrimeDOL and primeDOL, so that a test program may hold
      both this routine and the momentum one. primeDOL
      integrates, in one dimension, the first function times the
      derivative of the second WITH RESPECT TO ITS CENTRE B:
         d/dB [(x - B)^l2 exp (-a2 (x - B)^2)]
            = [2 a2 (x - B)^(l2 + 1) - l2 (x - B)^(l2 - 1)]
              exp (-a2 (x - B)^2)
      (the second term only for l2 >= 1). That is the
      derivative of the function itself, written out, and not
      the momentum result with its sign changed afterwards: the
      numerical side of the test does not lean on the relation
      d/dB = -d/dr that the analytic side is built on.
      With the default it writes what it writes now.
```

**The test mode.** The generator's own test (the option list
without `-p`) writes a program that holds, for each integral
asked for, the analytic recurrence and an integration on a mesh,
and prints the difference for every pair of components at chosen
exponents and positions. With `-do` in that list the new routine
is tested as every other routine of the file is.

The interface of the routine is that of `momentum2CIntg` and of
`dkinetic2CIntg`: `doverlap2CIntg (a1, a2, A, B, l1l2switch,
sh)`, `sh (16, 16, 3)`.

**Checks of this subsection** (they are 73.11, item 0):

- The generator run WITHOUT the new option still reproduces the
  committed file byte for byte.
- Run with it, the new file differs from the committed one only
  by the added routine.
- `doverlap2CIntg` equals minus `momentum2CIntg` in every
  element, and agrees with a five-point difference of
  `overlap2CIntg` in B, for all 256 pairs of components, in the
  program of task F8 (`derivativeIntegralTest`).
- The generator's test program, written with `-do` and without
  `-p`, compiles, and the analytic and numerical routines agree
  as closely as they do for the momentum integral in the same
  run.
- The generator's test program written with `-m` alone is what
  the committed generator writes: the two printers are unchanged
  at their defaults.

### 73.10 For the Programmer's Ruling

All three were DECIDED on 2026-12-30 as recommended: (1) the
three sets of arrays are kept through the cycle in a run that
asked for a force; (2) the first version runs on the root
process, since the first tests are on systems of modest size,
and the loops must be dealt before larger systems are run (task
F26); (3) the four setup stages keep their own copies of the
walk. The points as they were put:

1. **Keeping the three sets of arrays through the cycle**
   (73.3). DESIGN 42.15 assumed they were held. The alternative
   is to form them again in the stage: the range tables by the
   three `makeAlpha...` routines, the basis by reading it again,
   and `coreValeOL` by a pass over the pairs like 73.5. Keeping
   is recommended: it is three conditions in `setupSCF` and no
   second statement of anything.
2. **The first version runs these loops on the root process.**
   DESIGN 42.7 has the density matrices sent to every process
   and the pairs dealt, and the routines here take a range of
   pairs so that they can be. But the setup stages are dealt by
   every process walking the same code, whereas during the cycle
   the other processes wait in `solveServerLoop` for a task, so
   dealing the force needs a new task there and the sending of
   `rhoAll` and `energyRhoAll`. The loop of 73.7 costs about
   what all the integral stages of the setup cost together, so
   on the root alone a large run would wait long for its force.
   Recommended: code and test on one process first
   (ARCHITECTURE 20.12 puts correctness first), then write the
   dealing as its own pseudocode section before any large run
   (task F26).
3. **The setup stages keep their own copies of the walk**
   (73.4). Recommended for now; task F27 records the option of
   one walk for all.

### 73.11 Checks

Under `jobs/claude/force_basis_functions/`.

1. **A run that asks for no force is unchanged** after 73.3: the
   24 reference runs byte for byte.
2. **The core blocks** (73.5): the eigenvalues of the converged
   run reproduced, on `16_water_100` and on `07_knbo3_100`.
3. **The identity of DESIGN 42.6** on random matrices (DESIGN
   42.14, item 5), as a stand-alone program in the test suite.
4. **The free check of 73.6:** `Tr (rhoAll S_all)` summed over
   k-points equals the number of valence electrons, with
   `S_all` from the switch of 73.5.
5. **Terms 1 to 4** (DESIGN 42.14, item 4): against a five-point
   difference of `Tr(P' T') + Tr(P' U') + vhat . rho - Tr(W'
   S')` with the matrices of displaced setups and `P'`, `W'`,
   `vhat` fixed; hydrogen 2 moved, then oxygen moved, the only
   atom of water with a core function.
6. **The sums over the atoms** of each of terms 1 to 4: zero to
   rounding.
7. **The total** (DESIGN 42.14, item 7), once PSEUDOCODE 71 and
   72 are coded too: against the finite difference of the
   energy, +0.10641 on hydrogen 2 along x. The shortfall
   expected is that of DESIGN 42.4.

**Results, 2026-12-30.** Three engines were built from the same
source in the kept tree: the normal one (`bin`, and `bin_mpi`),
one with `testCoreBlocks` set (`bin_test`), and one that also
writes `P'`, `W'` and `vhat` to a file for the difference check
(`bin_probe`). The force of the engine with `testCoreBlocks` set
is NOT the force: that switch forms the core blocks with the
fitted potential in place of the modified one, so that the
eigenvalues can be compared with the run's.

0. **The generator (73.9).** Without `-do` it writes the
   committed `gaussIntegrals.f90` byte for byte; with `-do` the
   file differs by the added routine alone (16045 lines).
   `derivativeIntegralTest`, check 9: `doverlap2CIntg` against a
   five-point difference of `overlap2CIntg` in B, worst error
   3.3e-11 over the 256 pairs; taken with the opposite sign the
   error is 2.0. The generator's own test program, written with
   `-m -do` (`testmode_m_do/`): analytic against integration on
   a mesh, 656 pairs of components at two sets of exponents and
   positions, worst difference 9e-16 and 4e-13, the same figures
   as the momentum integral gives in that run. With the two
   signs of `primeDOL` reversed in a copy (`testmode_control/`)
   the worst difference is 1.3 and 680, so the test does tell.
   The test program written with `-m` alone differs from the one
   the committed generator writes in one place: an empty line of
   the Fortran text lost six trailing blanks.
1. **No force asked for: unchanged.** The 24 reference runs
   (`runs_setup/`, log `rerun_setup.log`) reproduce the three
   data files byte for byte. The main output differs from the
   baseline by one line in each run, "Point group operations
   kept", which is BUG-039 and was there before this section.
   The three iron runs end with return code 1, as they did
   before.
2. **The core blocks.** Water: the overlap between core and
   valence functions from the new walk equals the one the setup
   keeps to 1.5e-16, and the eigenvalues equal the run's to
   1.2e-7. KNbO3 (six k-points, complex matrices): 1.6e-15 at
   every k-point, and 6e-6 to 8e-6 for the eigenvalues. Both
   decks are converged only to about 1e-4 in the potential,
   which is what the eigenvalue figures show.
   **That last sentence was wrong** (found 2026-12-31, item 9):
   the eigenvalue figures do not fall when the decks are
   converged to 1e-9. They come from the setup, which sets
   every stored matrix element below 1e-10 to zero.
3. **The identity of DESIGN 42.6.**
   `src/tests/test_force_core_identity.py`, two tests, both
   pass; the second shows that the identity fails without the
   coupling term.
4. **Electrons from the density over all functions.** Water
   8.000000000000; KNbO3 36.000000000000.
5. **Terms 1 to 4 against a five-point difference** (step
   0.0005 bohr, `slope_basis_s*.txt`), coded minus difference,
   on `16_water_100_h2x_minus0p003`: hydrogen 2 along x 7e-10,
   y 3e-9, z 4e-16; the oxygen along y 5e-9; hydrogen 3 along x
   -2e-8, y -4e-9.
6. **Sums over the atoms.** Each of the four parts sums to less
   than 1e-14 on water, 2e-15 on KNbO3 and 2e-13 on quartz
   (`force_serial/`).
7. **The total, on hydrogen 2 along x, reference water
   converged tightly** (`total/16_water_100_s2x_h0.002/`):
   coded +0.112799; five-point difference of the total energy
   of four converged runs, step 0.002 bohr, +0.106412. The
   coded force is 0.0064 above the difference, 6 percent. That
   is inside the upper estimate of DESIGN 42.14 (0.021) and is
   the kind of gap DESIGN 42.4 expects while the Hamiltonian is
   built with the fitted potential and the energy is stationary
   only for the modified one (task F1). THIS IS THE CAUSE, AND
   IT IS NOW MEASURED (`gap_runs.sh`, `gap_check.py`, result in
   `gap_check.txt`, runs in `gap/`). The piece DESIGN 42.4 says
   is left out is `Tr[dP'/dR (H'[vhat] - H'[v])]`. Each factor
   was taken from the runs, none estimated: `dP'/dR` as the
   five-point difference of the density matrices of the five
   converged runs, the two Hamiltonians from the potential
   matrices, `vhat` and `v` of the middle run. The piece is
   +0.00638501; the gap is +0.00638750; they differ by 2.5e-6,
   which is what the eight printed decimals of the energy allow
   at this step. Two controls on the same data hold: `Tr(P' S')`
   is 8.000000000000 in all five runs, and `Tr(dP'/dR H'[v]) +
   Tr(W' dS'/dR)` is 4e-9. So the coded force is the derivative
   of the energy but for the choice of task F1, and nothing else
   is missing at the level of 3e-6. The parts, in hartree/bohr: kinetic
   +0.291234, overlap +0.029393, nuclear -0.021899, potential
   -0.995172, fit-overlap +0.841941, electrostatic +0.031559,
   xc-overlap -0.405564, xc-mesh +0.341308.
8. **Two processes.** Water on two processes (`force_mpi/`)
   gives the force of the serial engine to 1.2e-14.
9. **The walk of the force against the walks of the setup,
   2026-12-31** (asked for with the ruling on task F27; runs
   `force_walk_*` in `jobs/claude/force_basis_functions/`, the
   test engine with the additions of `walk_patch.py` in the
   scratch source only). Water, silicon (216 k-points), KNbO3
   (125 k-points) and quartz, converged to 1e-9. The matrices
   in the orthogonalized valence functions that the force walk
   gives were compared element by element with the ones the
   cycle assembles from what the setup stored:
   - overlap: equal to 3e-14 at worst;
   - kinetic energy plus attraction to the nuclei (water,
     silicon): equal to 1.5e-14;
   - with the fitted potential: different by 2e-9 (water,
     silicon), 5e-9 (quartz) and 1.6e-8 (KNbO3), and the
     eigenvalues by 1e-7 to 1e-5 in the highest unoccupied
     states (about 1e-9 in the occupied states of water).

   The difference is not in the walks. For one potential
   Gaussian at a time on water, the two matrices agree to
   rounding for every Gaussian but the sharpest ones, and there
   the setup's matrix holds an exact zero wherever the force
   walk has a value below 1e-10 (the largest difference found
   is 9.99e-11). For the oxygen atom with itself, and each
   hydrogen with itself, the 912 pairs of primitives give the
   same integrals in both walks. The zeros are made by
   `makeValeVale` and `makeValeValeGamma` (`intgOrtho.F90`),
   which set every element of a packed matrix below 1e-10 to
   zero when there are core functions. Each potential Gaussian
   has a matrix of its own, cut separately and then multiplied
   by a coefficient of up to about 100, which gives the figures
   above. The rule of the setup that lets a later potential
   Gaussian skip a cell an earlier one did not reach
   (`checkElecPotInteraction`) was switched off in a scratch
   engine and changes no stored element. Gold was not tested:
   the force stage refuses partly filled states. Whether the
   cut should stay is task F32.

**Cost.** On one core the force stage takes 10 seconds on KNbO3
(5 atoms, 6 k-points) and on quartz (9 atoms), against 17 and
45 seconds for the whole run.
