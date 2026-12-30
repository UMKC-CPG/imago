## 70. The Force on the Atoms: the Frame of the Stage

**Status: coded 2026-12-30; the five checks of 70.10 hold.**

Implements DESIGN 42.1 (what a run refuses), 42.6 (the two free
checks), 42.12 (what the cycle hands over, and when) and 42.13
(finishing and output). Parent architecture: ARCHITECTURE 20.

Lengths are in bohr and energies in hartree throughout.

### 70.1 How the Pseudocode of the Force Is Divided

DESIGN 42 and 44 together are the plain case. Their pseudocode is
four sections, one for each place in the source where code is
added, and in the order in which they are coded and tested
(ARCHITECTURE 20.12, step 3: one term at a time, each with its
comparison at fixed coefficients):

- **70 (this section): the stage itself.** What it refuses, what
  the cycle hands it, the density matrices `P'` and `W'`, the
  adding up, the output. Code in `forces.F90` (rewritten),
  `potentialUpdate.F90`, `scfData.F90`, `imago.F90`. Brings the
  tests of DESIGN 42.14, items 1 and 6.
- **71: terms 5 and 6,** and the two weights that the
  exchange-correlation term puts on the same overlap derivative.
  Code in `elecStat.f90`. Tests of DESIGN 42.14, items 2 and 3,
  and of 44.11, item 4.
- **72: term 7 on the mesh.** The pass with derivatives and the
  fit at the core density. Code in `exchCorr.f90`. Tests of
  DESIGN 44.11, items 1, 2 and 5 to 9.
- **73: terms 1 to 4,** the core blocks of the Hamiltonian, and
  the density matrices over all basis functions. Code in
  `forces.F90`. Tests of DESIGN 42.14, items 4, 5 and 7.

Each of sections 71 to 73 is one routine that the stage of this
section calls and whose result it adds. The stage is written so
that it runs, and prints a force made of the terms that exist,
after each section is coded: a term whose section is not yet
coded is absent, and the output names the terms that are present
(70.8).

### 70.2 What the Stage Takes from the Running Program

Read from the code on 2026-12-30 at commit `4c25018`. For each
quantity: where it comes from, who allocates it, who loads it,
and when.

- **The request for a force.** `doForce_SCF` of `O_CommandLine`,
  set to 1 by job 109 and to -1 otherwise (`commandLine.f90`).
  `doForce_PSCF` (job 209) is not used: ARCHITECTURE 20.2 keeps
  only the force of the self-consistent phase.
- **The loop of the cycle.** `mainSCF` of `imago.F90`. Each pass:
  `secularEqnSCF` for each spin, `populateStates`,
  `makeValenceRho(1)`, `makeSCFPot(totalEnergy)`; it leaves when
  `converged == 1` or the iterations are used up or a stop was
  asked for. After the loop: `cleanUpValenceIntegralCache`, the
  printing of the density of states if asked, and one more
  `secularEqnSCF` for each spin, which overwrites the
  eigenvectors and eigenvalues on file. `mainSCF` runs on the
  root process alone; the other processes wait in
  `solveServerLoop` for a task.
- **The charges, the fitted lists, the output potential.**
  Variables of `makeSCFPot` (`potentialUpdate.F90`), of the types
  of `O_SCFData`:
  - `charges%total`, `%valence`, `%core`, `%neutral`,
    `%residualByTerm`, `%nuclear` (`potDim` numbers each) and
    `%residualByType` (`numPotTypes`): allocated by
    `fitValenceCharge` (step 1), set by it and by `divideCharge`
    (step 2), released by `releaseUpdateArrays` (step 16);
  - `exchCorr%potential (potDim, spin)`, `%energyTotal (potDim)`,
    `%energyCore (potDim)`: allocated and set by `makeExchCorrPot`
    (step 6), released by `formOutputPot` (step 9);
  - `outputPot (potDim, spin)`: allocated and set by
    `formOutputPot`, released by `releaseUpdateArrays`;
  - `electronDiff`: the electrons that the uncorrected fit
    missed, returned by `fitValenceCharge`;
  - `iterationConverged`: set by `measureConvergence` (step 11);
    `decideConvergence` (step 15) sets `converged` from it.
- **S and n.** `potAlphaOverlap (potDim, potDim)` of
  `O_ElectroStatics`: allocated and read from the setup file by
  `fitValenceCharge` in every iteration, released by
  `releaseUpdateArrays`. It is the full symmetric matrix.
  `intgConsts (potDim)` of `O_Potential`: held for the whole run.
- **The solver for the fit.** `solveDPOSVX (N, NRHS, A, LD, B,
  INFO)` of `O_LAPACKDPOSVX`. `fitValenceCharge` gives it a copy
  of the upper triangle of S, not S itself.
- **The number of electrons the cycle found.**
  `chargeDensityTrace (spin)` of `O_ValeCharge`: `Tr(P' S')`
  summed over k-points, set by `makeValenceRho`, released by
  `releaseUpdateArrays`.
- **The sum of the occupied eigenvalues as the cycle has it.**
  Held nowhere as a variable. `makeValenceRho` forms it as a
  local, `sum (potCoeffs (:, 1) * potRho (:, 1)) +
  kineticEnergyTrace (1) + nucPotTrace (1)` with `rel == 0`, and
  prints it as "Electron Sum". Its three ingredients (`potRho`,
  `kineticEnergyTrace`, `nucPotTrace` of `O_ValeCharge`) are
  released by `releaseUpdateArrays` (step 16), and the potential
  it was formed with is `usedPot (potDim, spin)` of `makeSCFPot`
  from step 9 onward (`formOutputPot` copies `potCoeffs` into it
  before the mixing of step 12 replaces `potCoeffs`; released by
  step 16). So the hand-over step can form the same number.
- **Eigenvalues.** On the setup file, one dataset for each
  k-point and spin (`eigenValues_did (kPoint, spin)` of
  `O_SCFEigValHDF5`, dimensions `states`), written by each
  `secularEqnSCF`. The array `energyEigenValues (numStates,
  numKPoints, spin)` of `O_SecularEquation` is allocated by
  `secularEqnSCF` and released by `cleanUpSecularEqn`, which
  `makeValenceRho` calls when it finishes. So when the loop
  leaves, the array does not exist and the file holds the
  eigenvalues of the last solve inside the loop.
- **Eigenvectors.** On the setup file, for each k-point and
  spin: `eigenVectors_did (1, kPoint, spin)` for the real part
  and `(2, kPoint, spin)` for the imaginary part (the second
  only in the build for many k-points), dimensions `valeStates`,
  that is `valeDim` by `numStates`. Written by each
  `secularEqnSCF` in BOTH builds. The array `valeVale (valeDim,
  valeDim, spin)` (`valeValeGamma` in the build for the zone
  centre) has the lifetime of `energyEigenValues`.
  `readDataSCF (spin, kPoint, numStates, 0)` reads one k-point
  into `valeVale (:, :numStates, spin)` in the build for many
  k-points and requires the array to exist. In the build for the
  zone centre it reads nothing (DESIGN 42.15); the stage reads
  the dataset itself there.
- **Occupations.** `populateStates` of `O_Populate`. It reads
  `energyEigenValues`, allocates `electronPopulation
  (numStates * numKPoints * spin)` and two sorting arrays, and
  under tetrahedron integration (`kPointIntgCode == 1`) also
  `electronPopulation_LAT (numStates, numKPoints, spin)`;
  `cleanUpPopulation` releases them. A call outside the cycle
  finds nothing allocated and so is safe. Read line by line for
  this section, as DESIGN 42.15 asked: besides its arrays the
  routine sets `occupiedEnergy` and its companions in the module
  (to the values they already have), writes one line "Highest
  Occupied Energy" to the main output, and counts toward time
  stamp 16. With an excited core electron (`excitedQN_n /= 0`)
  it changes and restores `numElectrons`; the plain case refuses
  such a run. The two conventions of the occupations are those
  `makeValenceRho` converts between: `electronPopulation` is
  ordered k-point, spin, state and carries the weight of the
  k-point (the weights sum to 2); `electronPopulation_LAT` sums
  to 1 for a full band and is multiplied by `2 / spin`.
- **The overlap in the orthogonalized functions,** for the two
  free checks: `atomOverlap_did (kPoint)` of
  `O_SCFIntegralsHDF5`, read with `readPackedMatrix (datasetID,
  packedMatrix, packedVVDims, dim1, valeDim)` and contracted with
  `matrixElementMult` (`matrixElementMultGamma`), as
  `makeValenceRho` does for `chargeDensityTrace`. `dim1` is 2 in
  the build for many k-points and 1 otherwise.
- **The k-points.** `numKPoints`, `kPointStyleCode`,
  `numFullMeshKP` and `numPointOps` of `O_KPoints`. For a mesh
  (style codes 1 and 2) `numFullMeshKP` is the number of points
  before reduction; for an explicit list (style code 0) the
  program cannot know whether the list is a whole mesh.
- **The atoms.** `numAtomSites`, `atomSites (a)%cartPos`,
  `%atomTypeAssn` of `O_AtomicSites`; `atomTypes (t)%elementName`
  of `O_AtomicTypes`. `numPotSites`, `potSites (s)%cartPos` of
  `O_PotSites`. All are released by `cleanUpSCF`, after `mainSCF`
  returns.
- **The other settings that decide a refusal:** `rel`, `spin` and
  `numPlusUJAtoms` of `O_Potential`; `excitedQN_n` of
  `O_CommandLine`; `numElectrons` of `O_Input`.
- **Output.** Unit 20 is the main output, open throughout. Unit
  98 (`fort.98`) is the file `imago.py` collects for a force job
  (`_manage_force_output`; unit 99 as well when spin-polarized).
  Nothing opens unit 98 today. `isVerbose (VERB_DETAIL)` of
  `O_Verboseness` says whether the run asked for the parts a
  result is built from.
- **Time stamps.** `timeStamps.f90` has 34 labelled stages
  (`numOpCodes = 34`, and arrays of that length), none of them
  for the force. The stage takes number 35: the label is added,
  `numOpCodes` becomes 35, and the arrays dimensioned 34 are
  dimensioned 35.

**What the present force code attaches to, all of which goes**
(70.9): `mainSCF` imports `computeForceIntg` and never calls it;
`makeValenceRho` imports `computeForce` (`computeForceGamma`) and
calls it in a block that can run only when `converged == 1`
inside the loop, which never happens, since the loop leaves as
soon as `converged` is set; the same test keeps the density
build off the dealt path; and `cleanUpSCF` skips
`cleanUpSecularEqn` when a force was asked for.

### 70.3 The Variable the Cycle Fills

A sixth derived type in `O_SCFData` (`scfData.F90`), beside the
five that `makeSCFPot` already uses:

```
type scfForceInputs
   logical :: filled                    ! .false. until the hand-over
                                        ! step has run
   -- the fitted charges (potDim each, residualByType numPotTypes)
   real, allocatable :: total (:), valence (:), core (:),
                        neutral (:), nuclear (:), residualByType (:)
   -- the potential of every explicit term (DESIGN 42.4)
   real, allocatable :: modifiedPot (:,:)       ! vhat (potDim, spin)
   real, allocatable :: potAverage (:)          ! (n.v)/(n.u), (spin)
   -- the lists fitted on the mesh (DESIGN 44.7, step 1)
   real, allocatable :: xcPotential (:,:)       ! v_tot (potDim, spin)
   real, allocatable :: xcEnergyTotal (:)       ! e_tot (potDim)
   real, allocatable :: xcEnergyCore (:)        ! e_core (potDim)
   -- numbers for the checks and the output
   real :: electronDiff          ! electrons the uncorrected fit missed
   real :: electronCount         ! chargeDensityTrace (1)
   real :: occupiedEnergy        ! Tr(P' H') with the potential the
                                 ! iteration solved with: the sum of
                                 ! its occupied eigenvalues
   real :: totalEnergy
end type scfForceInputs
```

The comment on the type says, for a student: these are the
quantities of the converged iteration that the force is the
derivative with respect to, or is weighted by; they are copied
out because every one of them is released when `makeSCFPot`
returns; and the two members with a spin index have extent one
until a spin-polarized force exists.

The variable is a local of `mainSCF`. No module holds one.

### 70.4 `makeSCFPot`: the Hand-Over Step

`makeSCFPot` gains one optional argument and one step. Its other
steps are unchanged but for one release that moves.

```
subroutine makeSCFPot (totalEnergy, forceInputs)
   real, intent (out) :: totalEnergy
   type (scfForceInputs), intent (inout), optional :: forceInputs

   steps 1 to 15 as now, except in step 9 (formOutputPot):
      the three lines that release exchCorr%potential,
      exchCorr%energyTotal and exchCorr%energyCore are removed

   step 15a (new):
   if present (forceInputs) and iterationConverged:
      call handOverToForce

   step 16 (releaseUpdateArrays) as now, and at its start:
      deallocate exchCorr%potential, %energyTotal, %energyCore
```

The comment at the moved release says what DESIGN 44.14, point
4, requires: the three lists are no longer needed by the cycle
after step 9; they are kept until here so that the hand-over
step can copy them on the iteration that converges, which is not
known until step 11; and holding them costs three lists of
`potDim` numbers.

`mainSCF` passes `forceInputs` only in a run that asked for a
force (70.5), so in every other run the step is not reached and
the only change is the place of one release.

```
subroutine handOverToForce        (contained in makeSCFPot)

   allocate the members of forceInputs

   forceInputs%total          = charges%total
   forceInputs%valence        = charges%valence
   forceInputs%core           = charges%core
   forceInputs%neutral        = charges%neutral
   forceInputs%nuclear        = charges%nuclear
   forceInputs%residualByType = charges%residualByType
   forceInputs%xcPotential    = exchCorr%potential
   forceInputs%xcEnergyTotal  = exchCorr%energyTotal
   forceInputs%xcEnergyCore   = exchCorr%energyCore
   forceInputs%electronDiff   = electronDiff
   forceInputs%electronCount  = chargeDensityTrace (1)
   forceInputs%totalEnergy    = totalEnergy

   -- The sum of the occupied eigenvalues as the cycle has it: the
   --   trace of the density matrix with the Hamiltonian that this
   --   iteration solved. It is the number makeValenceRho prints
   --   as "Electron Sum", formed here with usedPot because
   --   potCoeffs has been mixed forward by step 12.
   forceInputs%occupiedEnergy = sum (usedPot (:, 1) * potRho (:, 1))
         + kineticEnergyTrace (1) + nucPotTrace (1)

   -- vhat (DESIGN 42.4). u is the fit of a constant: S u = n.
   --   The solver is given the upper triangle of a copy of S, as
   --   fitValenceCharge gives it, and returns u in place of n.
   upperOfS (1:i, i) = potAlphaOverlap (1:i, i)   for i = 1 .. potDim
   fitOfConstant (:, 1) = intgConsts (:)
   call solveDPOSVX (potDim, 1, upperOfS, potDim, fitOfConstant, info)
   if 1 <= info <= potDim:    stop with a message naming this step
                              (S is not positive definite)
   if info == potDim + 1:     write a warning to unit 20 and go on
                              (see below)
   for each spin direction h (one, in the plain case):
      forceInputs%potAverage (h)
            = sum (intgConsts * outputPot (:, h))
            / sum (intgConsts * fitOfConstant (:, 1))
      forceInputs%modifiedPot (:, h) = outputPot (:, h)
            - fitOfConstant (:, 1) * forceInputs%potAverage (h)

   forceInputs%filled = .true.
```

**The two values of `info`.** `solveDPOSVX` wraps the LAPACK
routine `dposvx`. A value from 1 to `potDim` means the matrix is
not positive definite and no solution was found. The value
`potDim + 1` means only that the matrix is poorly conditioned to
working precision; the solution is still returned. The fits of
the cycle (`fitValenceCharge`, `fitElecStatPot`,
`makeExchCorrPot`) use the same solver on the same matrix and do
not look at `info` at all, so a force that stopped on the second
value would stop where the cycle itself goes on. It warns
instead.

`outputPot` and not `potCoeffs`: by the time this step runs,
`mixPotential` (step 12) has already put the mixed potential of
the next iteration in `potCoeffs`. `outputPot` is the potential
that this iteration's own charge produced, which is the v of
DESIGN 42.4.

The step is a contained routine of `makeSCFPot` like the steps
beside it, with nothing added inside an existing step, which is
the shape ARCHITECTURE 19 gave the routine.

**Older sections that this change makes out of date,** to be
corrected in the commit that codes it. DESIGN 36 (the line "
`exchCorrPot` ... released by `formOutputPot`") and PSEUDOCODE
62.6 ("`formOutputPot` ... becomes the release of the members of
`exchCorr`") record the release at step 9; each gains a sentence
that PSEUDOCODE 70.4 moved it to step 16 for the force. The list
of sixteen steps in the header of `makeSCFPot` gains step 15a.

### 70.5 `mainSCF`: Where the Stage Is Called

```
subroutine mainSCF
   type (scfForceInputs) :: forceInputs
   logical :: forceWanted

   forceWanted = (doForce_SCF == 1)
   forceInputs%filled = .false.
   ...
   loop:
      secularEqnSCF, populateStates, makeValenceRho as now
      if forceWanted:  call makeSCFPot (totalEnergy, forceInputs)
      else:            call makeSCFPot (totalEnergy)
      leave as now
   end loop

   call cleanUpValenceIntegralCache        (as now)

   if forceWanted:
      call computeForce (forceInputs)      (O_Force; 70.6)

   the printing of the density of states, and the last solve, as now
```

The stage stands after the release of the integral cache, so
that it has that memory, and before the last solve, which would
replace the eigenvectors on file with those of the mixed
potential (DESIGN 42.12).

### 70.6 `computeForce`: the Stage

`O_Force` in `forces.F90`, rewritten (ARCHITECTURE 20.5). The
module holds the accumulators and the density matrices for the
length of one call of `computeForce` and nothing between calls.

```
module O_Force
   -- One array for each term, so that the terms can be printed
   --   apart and their sums checked apart (dim3, numAtomSites):
   real, allocatable :: forceByTerm (:,:,:)   ! (dim3, numAtomSites,
                                              !  numForceTerms)
   integer, parameter :: termKinetic = 1, termOverlap = 2,
         termNuclear = 3, termPotential = 4, termFitOverlap = 5,
         termElectrostatic = 6, termXCOverlap = 7,
         termXCMesh = 8, termXCExact = 9, numForceTerms = 9
   logical :: termPresent (numForceTerms)
   -- The density matrices in the engine's orthogonalized valence
   --   functions, every k-point (70.7):
   complex or real, allocatable :: valeRho (:,:,:,:)
   complex or real, allocatable :: valeEnergyRho (:,:,:,:)
         ! (valeDim, valeDim, numKPoints, spin); the kPoint
         ! dimension is absent in the build for the zone centre
```

Term 7 of DESIGN 42.5 has three slots. `termXCOverlap` and
`termXCMesh` together are form 1, the mesh followed: part A of
DESIGN 44.4, which PSEUDOCODE 71 computes, and parts B and C,
which PSEUDOCODE 72 computes. They are kept apart because they
are coded and tested apart. `termXCExact` is form 2 (DESIGN
44.6). The two forms are alternatives: the total uses one of
them (70.8).

```
subroutine computeForce (forceInputs)
   type (scfForceInputs), intent (inout) :: forceInputs

   call timeStampStart (35)

   1. if not forceInputs%filled:
         write to unit 20:
            "No force was computed: the self-consistent cycle did
             not converge."
         call releaseKeptSetupData                         (below)
         call timeStampEnd (35); return

   2. call refuseOutsidePlainCase         (below; stops the run)

   3. call checkSitesAreAtoms             (below; stops the run)

   4. allocate forceByTerm, set it to zero; termPresent = .false.

   5. call formValenceDensityMatrices (forceInputs)        (70.7)

   6. the terms, each a call whose result is added to its own
      slice of forceByTerm, and each marking termPresent:
         PSEUDOCODE 73: terms 1 to 4          (stage 2, then 3)
         PSEUDOCODE 71: terms 5 and 6, with part A of term 7 and
                        form 2 of term 7
         PSEUDOCODE 72: parts B and C of term 7
      A section that is not yet coded has no call here.

   7. call writeForce (forceInputs)                        (70.8)

   8. release forceByTerm, valeRho, valeEnergyRho, and the
      members of forceInputs; forceInputs%filled = .false.
      call releaseKeptSetupData

   call timeStampEnd (35)
```

```
subroutine releaseKeptSetupData
   -- What setupSCF kept on the root process for this stage
   --   (PSEUDOCODE 73.3), released by the calls the setup makes
   --   in every other run:
   call secondCleanUpIntegrals        (coreValeOL)
   call cleanUpGaussRelations         (the four range tables)
   if doField_SCF /= 1: call cleanUpBasis
```

The routine is called on both paths by which the stage ends, so
that a run that asked for a force holds nothing more at the end
of `mainSCF` than a run that did not. The routine and its two
calls are one change with the change to `setupSCF` of PSEUDOCODE
73.3 and enter the code with it, not before: until then the
setup has already released the three sets.

The order within step 6 is fixed by two dependencies only: the
routine of PSEUDOCODE 72 returns the fit at the core density,
which the routine of PSEUDOCODE 71 needs for form 2, so 72 is
called before 71 once both exist; and the terms of PSEUDOCODE 73
need the density matrices of step 5.

```
subroutine refuseOutsidePlainCase
   -- DESIGN 42.1. Each refusal names the condition and stops.

   if rel /= 0:            "a force with the relativistic layer"
   if numPlusUJAtoms > 0:  "a force with a Hubbard U correction"
   if spin /= 1:           "a force for a spin-polarized run"
   if excitedQN_n /= 0:    "a force with an excited core electron"

   -- every k-point of the mesh, or no symmetry:
   if kPointStyleCode is 1 or 2
         and numKPoints < numFullMeshKP and numPointOps > 1:
      "a force from k-points reduced by symmetry; run with the
       whole mesh"
   if kPointStyleCode == 0:
      write to unit 20, and go on:
         "The k-points were given as a list. The force is correct
          only if the list is a whole mesh, or the structure has
          no symmetry."
```

The message of each refusal has the form "Imago cannot compute
`<what>` yet." followed by one line saying what to change, and
is written to unit 20 before the stop. A mesh folded only by
inversion of k is accepted: the two points of such a pair carry
density matrices that are complex conjugates, and DESIGN 42.7
takes the real part.

Whole occupations are tested where the occupations are made
(70.7).

```
subroutine checkSitesAreAtoms
   -- DESIGN 42.8: site s of the potential list is atom s.
   if numPotSites /= numAtomSites: stop with a message
   for s = 1 .. numPotSites:
      if any (abs (potSites (s)%cartPos - atomSites (s)%cartPos)
              > smallThresh):
         stop: "potential site <s> and atom <s> are not at the
                same place; the force credits a site to the atom
                of the same number"
```

### 70.7 The Density Matrices `P'` and `W'`

```
subroutine formValenceDensityMatrices (forceInputs)

   allocate energyEigenValues (numStates, numKPoints, spin)
   allocate valeVale (valeDim, numStates, spin)
         (valeValeGamma in the build for the zone centre)
   allocate valeRho and valeEnergyRho; set them to zero

   -- The eigenvalues of the last solve inside the loop.
   for each k-point i, each spin h:
      read eigenValues_did (i, h) into energyEigenValues (:, i, h)
            (dimensions: states)

   -- The occupations, by the routine the cycle uses.
   call populateStates

   -- One list of occupations in the form (state, k-point, spin),
   --   weight of the k-point included, exactly as makeValenceRho
   --   forms its structuredElectronPopulation:
   if kPointIntgCode == 1:
      occupation (:,:,:) = electronPopulation_LAT (:,:,:) * 2 / spin
   else:
      counter = 0
      for i = 1 .. numKPoints, h = 1 .. spin, n = 1 .. numStates:
         counter = counter + 1
         occupation (n, i, h) = electronPopulation (counter)

   -- Whole occupations (DESIGN 42.1). A full state at k-point i
   --   holds kPointWeight (i) / spin electrons.
   for every state:
      fraction = occupation (n, i, h) * spin / kPointWeight (i)
      if fraction is farther than 1e-8 from both 0 and 1:
         refuse: "a force with partly filled states (state <n> at
                  k-point <i> is filled to <fraction>)"

   electronsFound = 0;  occupiedEnergySum = 0
   electronsByTrace = 0;  energyByTrace = 0

   for each k-point i:
      for each spin h:
         -- the eigenvectors of this k-point
         build for many k-points:
            call readDataSCF (h, i, numStates, 0)
         build for the zone centre:
            read eigenVectors_did (1, 1, h) into
               valeValeGamma (:, :numStates, h)
               (dimensions: valeStates)

         for each state n with abs (occupation (n, i, h)) >
               smallThresh:
            c = valeVale (:, n, h)
            valeRho (mu, nu, i, h)       += occupation * c (mu)
                                            * conjg (c (nu))
            valeEnergyRho (mu, nu, i, h) += occupation
                  * energyEigenValues (n, i, h)
                  * c (mu) * conjg (c (nu))
            electronsFound    += occupation
            occupiedEnergySum += occupation
                  * energyEigenValues (n, i, h)

      -- The two free checks of DESIGN 42.6, with the overlap in
      --   the orthogonalized functions from the setup file.
      read atomOverlap_did (i) into packedOverlap
      pack valeRho (:,:,i,1) and valeEnergyRho (:,:,i,1) as
            makeValenceRho packs its density matrix
      electronsByTrace += matrixElementMult of the two
      energyByTrace    += the same with valeEnergyRho

   call cleanUpPopulation
   deallocate energyEigenValues, valeVale   (cleanUpSecularEqn)

   -- Four numbers that must agree in pairs, and each pair with
   --   the cycle. Each failure stops the run with both numbers.
   electronsFound    against numElectrons               (1e-8)
   electronsByTrace  against electronsFound             (1e-8)
   electronsByTrace  against forceInputs%electronCount  (1e-8)
   energyByTrace     against occupiedEnergySum          (1e-8)
   occupiedEnergySum against forceInputs%occupiedEnergy (1e-8)
   write the four numbers, and the two of the cycle, to unit 20
```

The sums over states are written above one state at a time. The
code forms them as `makeValenceRho` forms its density matrix
(PSEUDOCODE 31): the occupied columns scaled by the square root
of the occupation and one rank-k update (`zherk`, `dsyrk`), and
for `valeEnergyRho` a second update whose columns are scaled by
the square root of occupation times the magnitude of the
eigenvalue, the columns with a negative product in a second
group that is subtracted. In the plain case no occupation is
negative; eigenvalues of both signs occur. The update fills the
upper triangle, and the lower is then filled from it, because
PSEUDOCODE 73 reads whole matrices.

**The convention of the indices.** `valeRho (mu, nu)` is
`sum_n f_n c_n(mu) conjg (c_n(nu))`: the matrix that the cycle
contracts with the matrices of the setup to form its traces.
PSEUDOCODE 73 states how it enters DESIGN 42.7.

**Memory.** Two arrays of `valeDim` squared for each k-point:
what the eigenvectors of every k-point would take if all states
were kept. PSEUDOCODE 73 replaces them by the matrices over all
basis functions and may release these as it goes.

**Processes.** The routine runs on the root process, as
`makeValenceRho` does when its build is not dealt (DESIGN 42.7;
task F10 for the dealt form).

### 70.8 `writeForce`: Adding Up and Writing

```
subroutine writeForce (forceInputs)

   -- Which form of term 7 enters the total. Until the two forms
   --   have been compared (DESIGN 44.1) it is form 1, the mesh
   --   followed, because that is the derivative of the energy the
   --   run reports.
   totalForce = sum of forceByTerm over terms 1 to 6 that are
                present, plus termXCOverlap and termXCMesh if
                present

   -- The sums over the atoms (DESIGN 42.13): one for each term
   --   and one for the total.
   sumByTerm (:, t) = sum over atoms of forceByTerm (:, a, t)
   sumOfTotal (:)   = sum over atoms of totalForce (:, a)

   to unit 20:
      a heading, "Force on each atom (hartree/bohr)", and under
         it the names of the terms that are present and of those
         that are absent, so that an incomplete force cannot be
         read as a complete one
      for each atom: its number, element, and three components
      "Sum over the atoms:" and the three components of
         sumOfTotal
      for each term present: its name and the three components
         of its sum. The sum of form 2 of term 7 is labelled as a
         measure of the error of the fit, not as a check (DESIGN
         44.6).
      "Average of the fitted potential:" potAverage (1)
      "Electrons missed by the uncorrected fit:" electronDiff
      "Integral of the modified potential:" potIntegral, and
         "(relative to its magnitude:" potIntegral / potMagnitude ")"
         where potIntegral  = sum (intgConsts * modifiedPot (:, 1))
               potMagnitude = sum (abs (intgConsts * modifiedPot (:, 1)))
         Every part of the force assumes potIntegral is zero (DESIGN
         42.4). It is zero by construction, so the relative number
         is rounding (1e-12 or less) unless the fit of the constant
         in 70.4 was poor. If its magnitude exceeds 1e-8 a line
         "WARNING (force): ..." follows it; the run goes on.
      the four-line summary of the coupling to the core (DESIGN
         42.9), which PSEUDOCODE 73 supplies
      if isVerbose (VERB_DETAIL): for each atom one line for each
         term present, with its three components

   to unit 98, opened here as 'fort.98', formatted:
      line 1:  "# force  units=hartree/bohr  level=exact
                terms=<present terms, by name>  atoms=<count>"
      then for each atom one line:
         atom number, element, three components (es24.16)
      close the unit
```

**The names of the terms,** in the heading of the main output and
in the header of the file, are those of DESIGN 42.13: `kinetic`,
`overlap`, `nuclear`, `potential`, `fit-overlap`,
`electrostatic`, `xc-overlap`, `xc-mesh`, `xc-exact`, in the
order of the nine slots of `forceByTerm`. Names and not numbers,
because the slots are not the terms of DESIGN 42.5 one for one:
term 7 has three slots and term 8 is inside the slot of term 2.

A force with terms absent is written with `level=partial` in
place of `level=exact`, so that no program reading the file can
mistake it. The level `exact` is the only level of the plain
case (ARCHITECTURE 20.7).

### 70.9 What Is Removed

With `forces.F90` rewritten its present routines
(`computeForceIntg`, `computeForce` with a matrix argument,
`computeForceGamma`) no longer exist. The places that named
them change in the same piece of work:

- `mainSCF`: the import of `computeForceIntg` becomes the import
  of the new `computeForce`.
- `makeValenceRho` (`valeCharge.F90`): the imports of
  `computeForce` and `computeForceGamma`, the block "If needed,
  compute the forces", and the two force conditions in the
  setting of `dealValence` are removed, and with them the import
  of `doForce_SCF` and `doForce_PSCF`. The density build is then
  dealt in a force run as in any other (the first half of task
  F10; PSEUDOCODE 29, 31 and 36 and DESIGN 9.6 lose their
  remarks about the force-computing iteration in the same
  commit).
- `cleanUpSCF`: the test before `cleanUpSecularEqn` loses its
  condition on `doForce_SCF`. The arrays of the last solve are
  then released in a force run as in any other.
- `intgSaving.F90`: `saveFull` and the two `...SavingFull`
  routines, whose last caller was `forces.F90` (task F11), with
  the two remarks in PSEUDOCODE 41.

`doForce_PSCF` and job 209 stay refused by `imago.py` and are
removed from the engine with the work on the path through
`imago.py` (task F12), not here.

### 70.10 Checks

1. **A run that asks for no force is unchanged.** The 24
   reference runs byte for byte against
   `jobs/claude/one_call/runs_baseline`, which tests the moved
   release in `makeSCFPot` and the removals of 70.9.
2. **The density matrices** (DESIGN 42.14, item 1): the four
   numbers of 70.7 on `16_water_100` and on KNbO3 with many
   k-points and core functions, each pair agreeing to 1e-8. The
   reference deck `07_knbo3_100` cannot serve as it stands: its
   mesh is reduced by symmetry, so the run is refused before the
   matrices are formed. The check uses a copy of it whose
   `kp-scf.dat` keeps only the identity among the point
   operations (`NUM_POINT_OPS` 1), which gives the whole mesh of
   125 k-points.
3. **`vhat`:** on water, `sum (intgConsts * modifiedPot)` is
   zero to rounding, and `potAverage` is the average that note 1
   measured (-0.33). `writeForce` prints the sum in every force
   run (70.8), so the check reads it from the output.
4. **Each refusal** by a deck that provokes it: a
   spin-polarized run, a run on a reduced mesh, and a run
   stopped before convergence, which must print that no force
   was computed and end normally. The reduced mesh is that of
   the reference decks `01_silicon_100` and `07_knbo3_100`. No
   spin-polarized deck of the reference set reaches the force
   stage and its spin test: `10_iron_150` does not converge in
   its 50 iterations and `13_iron_350` is refused first for its
   relativistic layer (a refusal that this run also shows). The
   spin check uses a copy of `10_iron_150` with the convergence
   test loosened to 0.005. The stopped run is a copy of
   `16_water_100` with `LAST_ITERATION` 3.
5. **The sum of the forces** (DESIGN 42.14, item 6) is printed
   from the first term coded onward.

The runs go under `jobs/claude/force_frame/`; the changed decks
are in its `decks/`, each described in `decks/README`.

**Results (2026-12-30).** All five hold. (1) 24 of 24 runs, the
three data files and the main output. (2) Water: 8.000000000000
electrons three ways and -4.109669660635 three ways. KNbO3:
35.999999999998, 36.000000000000, 36.000000000000 electrons and
-18.464839163861, -18.464839163860, -18.464839163861. Both also
on two processes. (3) -8.6e-15, which is 6.9e-17 of its
magnitude; `potAverage` -0.333660. (4) Each message as written
in 70.6. (5) Printed, zero, with every part listed as absent.
The runs are `runs_final`, `force_final` and `force_final_mpi`.

**How a refusal stops the run.** By `stopMPI`, not a bare
`stop`: in a run on several processes the others are waiting in
`solveServerLoop`, and only an abort ends them too.

**Found by check 4, for task F12.** When the cycle does not
converge, the engine ends normally and writes no `fort.98`.
`imago.py` then fails while collecting the outputs of the force
job ("Cannot copy fort.98"). The path through `imago.py` must
treat a missing force file after a normal end as "no force was
computed", not as a failure of the script.
