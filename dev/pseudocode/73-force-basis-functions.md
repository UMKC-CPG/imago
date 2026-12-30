## 73. The Force on the Atoms: the Terms of the Basis Functions

**Status: drafted 2026-12-30; the three points of 73.10 were
ruled on the same day. Nothing is coded. One thing stands
between this section and code: the generator routine of 73.9,
which has no pseudocode yet.**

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
subroutine walkAtomPair (i, j, onPrimitivePair, onCellDone)
   call initializeAtomSite for the two atoms (slots 1 and 2)
   the tests and loops of 73.2
   for each pair of primitives (a, b) at cell `cell`:
      call onPrimitivePair (a, b, cell, B, d2)
   after the primitives of a cell: call onCellDone (cell)
```

The atom data of the two slots, the lattice vector of the pair
and the cell are module variables of `O_Force` that the two
procedures read. The setup stages are NOT changed to call it:
they are four tested copies, and making them share one walk is a
change to the setup that this section does not need (it is noted
as task F27). What guards the force against a difference between
this walk and theirs is the test of 73.5.

### 73.5 `formCoreBlocks`: the Hamiltonian over All Functions

Called before the pair loop when `coreDim > 0` (DESIGN 42.9).

```
subroutine formCoreBlocks (modifiedPot)

   allocate, each k-point: hamAll and overlapAll over all basis
      functions of the pair in hand (one pair at a time), and
      the three results
         hamValeCore (valeDim, coreDim, k)       H_vc
         hamCoreCore (coreDim, coreDim, k)       H_cc
         overlapCoreCore (coreDim, coreDim, k)   S_cc

   for each pair of atoms i <= j of which at least one has core
         functions:
      pairHam (:, :, k) = 0;  pairOverlap (:, :, k) = 0
      call walkAtomPair (i, j, addPrimitiveToBlocks, addCellToPair)
      apply the origin shift exp (i k . latticeVector) as
         kPointLatticeOriginShift does
      store the blocks, and their conjugate transposes for the
         other half, at the places of 73.2
```

`addPrimitiveToBlocks (a, b, cell, B, d2)` forms, for the pair
of primitives, one block `(16, 16)`:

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
atom and adds the result into `pairHam (:, :, k)` and
`pairOverlap (:, :, k)` times `phaseFactor (k, cell)`.

**The test this pass carries** (DESIGN 42.9). A switch of the
routine, used by the test and not by a production run, makes it
form the blocks for ALL pairs, with the fitted potential v in
place of `vhat`, and then the Hamiltonian and overlap in the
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
largest. The fourth line, the size of term 8 on the atom that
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

release valeRho, valeEnergyRho, and the three arrays of 73.5
```

`energyRhoAll` is `Wtilde` of DESIGN 42.6. The products are
formed with `zgemm` (`dgemm`). In the build for the zone centre
there is one k-point and every array is real.

**Term 8 apart, for the summary.** The pair loop adds the part
of term 2 that comes from G into a slot of its own when asked
(73.7), so that its size on each atom can be printed.

### 73.7 `basisFunctionForce`: the Loop over Pairs of Atoms

```
subroutine basisFunctionForce (firstPair .. lastPair, modifiedPot)

   for each pair of atoms i <= j in the range:
      pairFactor = 2 if i < j, 1 if i == j        (DESIGN 42.7)
      call walkAtomPair (i, j, addPrimitiveForce, noCellWork)
```

with, at the start of each cell (before its primitives):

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
subroutine addPrimitiveForce (a, b, cell, B, d2)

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
call basisFunctionForce (all pairs, forceInputs%modifiedPot)
termPresent (termKinetic .. termPotential) = .true.
release rhoAll, energyRhoAll
```

### 73.9 The Overlap Derivative in the Generator (Task F4)

`doverlap2CIntg (a1, a2, A, B, l1l2switch, sh)` with `sh (16,
16, 3)`: the derivative of `overlap2CIntg` with respect to B,
with the sign convention of `dkinetic2CIntg`. DESIGN 42.8 and
the ruling of 2026-12-29 require it to be a routine of the
generator under its own name, and `momentum2CIntg` to stay as it
is for the optical code.

**This subsection is a contract, not yet pseudocode.** The
generator (`osrecurintgana.py`, with `osrecurintg.py` and its
library) has not been read for this section beyond its list of
functions, so how the routine is produced there is not specified
here. It needs a section of its own, written from the generator,
before term 2 is coded. Its test exists already in outline: the
routine against a five-point difference of `overlap2CIntg`, in
the program of task F8.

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
