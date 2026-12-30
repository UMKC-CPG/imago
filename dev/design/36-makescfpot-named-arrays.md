## 36. Dividing `makeSCFPot`, Step 5: Named Arrays for the
## Numbered Columns

*Drafted and ruled on 2026-12-26 (36.9), and coded the same day
under PSEUDOCODE 62 (results in 36.10). Parent: ARCHITECTURE
19, of which this is step 5 of 19.6; 19.4 says what the step is
for. Line numbers are those of `src/imago/potentialUpdate.F90` at
commit `2a4e947`. 36.9 lists what the programmer is asked to rule
on.*

### 36.1 What This Step Is

`makeSCFPot` passes its main results from step to step in arrays
whose columns are known only by number. A reader meets
`generalRho(:,4)` and `elecStatPot(:,6)` and must find the legend
(lines 639-646 and 800-805) to learn that the first is the
neutral charge and the second the potential of the residual
charge. This step gives each column a name.

It is a change of names and of where numbers are kept. No
arithmetic changes, so the check is the one of steps 1 to 3 and
stage A of step 4: every reference run the same byte for byte.

It is done before step 6 because step 6 writes out, for each
routine that leaves `makeSCFPot`, the list of what it is handed.
A list that says "the neutral charge and the residual charge by
type" can be read; one that says "`generalRho`" cannot.

### 36.2 What Reading the Code Found: Columns Are Reused

ARCHITECTURE 19.4 describes the eight columns of `generalRho` as
eight quantities. That is true from the end of step 2 onward. It
is not true inside step 1, and it is not true of `elecStatPot`
after step 5. In three places a column holds one thing, is
handed to the linear solver, and comes back holding another; and
in two of them it is then overwritten with a third. These are
the places a renaming by search-and-replace would get wrong, so
they are set out in full.

**`generalRho` in `fitValenceCharge` (lines 426-539).**

- *Column 1.* Before the solve: the valence density integrated
  against each Gaussian (`potRho(:,1)`). After it: the fitted
  valence charge, not yet held to the number of electrons. At
  the end of the step: the total charge, valence plus core.
- *Column 2.* Before: the integral of each Gaussian
  (`intgConsts`). After: the vector by which a fit is corrected
  to change its total charge. At the end: the valence charge,
  held to the number of electrons.
- *Column 3.* Before (spin only): the integrals of the spin
  difference (`potRho(:,2)`). After: the fitted spin
  difference, not yet corrected. At the end: the core charge,
  read from the setup file.
- *Column 8* (spin only). Not set until after the solve; at the
  end, the corrected spin difference.

The solver (`solveDPOSVX`, line 459) is handed columns 1 to
`spin + 1` as one matrix of right-hand sides and returns the
solutions in the same place. The second column is not a charge
at all: it is the solution for a right-hand side of the
integrals, and it is what lets the fit be shifted to hold
exactly the right number of electrons (lines 520-521) and the
right spin difference (lines 485-486).

**`elecStatPot` in `fitElecStatPot` (lines 1132-1143).** Its six
columns are six pieces of the electrostatic potential, each
integrated against the potential's Gaussians. The step then
overwrites column 1 with a combination of columns 1 to 5 and
column 2 with column 6, hands those two to the solver, and gets
back the fitted coefficients of the real-space part and of the
residual part. From then on columns 3 to 6 hold nothing that is
used, and columns 1 and 2 mean something else than their legend
says. Every later step (`makeDarwinPot` line 1844,
`formOutputPot` line 2120) reads the sum of the two.

**`exchCorrPot` in `makeExchCorrPot` (lines 1230-1297).** The
same pattern with a further twist: which column is which
depends on whether the calculation is spin polarized. Without
spin: potential, energy at the total density, energy at the core
density. With spin: potential up, potential down, then the two
energies. So the code reads `exchCorrPot(:,1+spin)` for "the
energy at the total density" (line 1908). The columns are
running integrals over the meshes until the solver (line 1297)
turns them into fitted coefficients. ARCHITECTURE 19.4 does not
name this array; 36.9 item 1 asks whether it joins.

Two smaller facts:

- Column 6 of `generalRho` (the residual charge listed one for
  each type) uses only its first `numPotTypes` places; the rest
  of its `potDim` places are zeros that nothing reads (line
  919).
- `generalRho` has `6 + spin` columns (line 417), so column 8
  does not exist in a calculation without spin. Every read of it
  is inside a test of `spin == 2`.

### 36.3 The Proposal

**Three derived types, each with one array for each quantity,**
declared in a module of their own so that the modules of step 6
can use them (36.9 item 2 for the names):

```
type scfCharges                 ! fitted charges; one coefficient
                                ! for each potential Gaussian
   total            (potDim)    ! core + valence, both spins
   valence          (potDim)    ! held to the number of electrons
   core             (potDim)
   neutral          (potDim)    ! total less the residual
   residualByTerm   (potDim)    ! in the first term of each type
   residualByType   (numPotTypes)
   nuclear          (potDim)    ! in the last term of each type
   spinDifference   (potDim)    ! allocated only when spin == 2

type scfElecStatPot             ! the electrostatic potential
   neutralOtherSites  (potDim)  ! six pieces, each integrated
   valenceSameSite    (potDim)  ! against the Gaussians
   coreSameSite       (potDim)
   nucleiOtherSites   (potDim)
   nucleusSameSite    (potDim)
   residual           (potDim)
   fittedRealSpace    (potDim)  ! fitted coefficients of the
   fittedResidual     (potDim)  ! real-space and residual parts

type scfExchCorrPot             ! exchange and correlation
   potential        (potDim,spin)   ! one column for each spin
   energyTotal      (potDim)        ! energy for each electron
   energyCore       (potDim)        ! at the total, core density
```

The exchange-correlation type is used twice, because the same
three quantities exist in two forms: integrated against each
Gaussian over the meshes (host variable `exchCorrIntegrals`,
which `evaluateFunctionalOnMesh` adds to at every point), and as
fitted coefficients (host variable `exchCorr`, which every later
step reads). The first is released as soon as the second has
been solved for. The spin index of `potential` is a physical
index (1 up, 2 down), which is what a numbered column should be;
the energies no longer sit at a column that depends on `spin`.

The members are allocatable arrays. The host holds one variable
of each type (`charges`, `elecStat`, `exchCorr`), allocated where
the arrays are allocated today and released where they are
released today, so the high-water mark of memory is kept
(ARCHITECTURE 19.8).

**The solver is given a work matrix of its own.** Where a solve
needs several right-hand sides side by side, a local matrix
holds them, named for what it is (`fitWork`), and the named
arrays are filled from its columns afterwards. In
`fitValenceCharge` the three things that come out of the solve
get names of their own for the few lines in which they are used
(the unconstrained valence fit, the correction vector, the
uncorrected spin difference), so that the two corrections can be
read as what they are:

```
valence = unconstrainedValence
          + correctionVector * electronDiff
            / sum (intgConsts * correctionVector)
```

in place of line 520's `generalRho(:,2) = generalRho(:,1) +
generalRho(:,2) * ...`.

**The cost** is the work matrices: `potDim` by 3 at most for the
charge, by 2 for the electrostatic fit, by 4 at most for
exchange and correlation, each alive only inside its step.
`potDim` is the number of potential Gaussians of the cell, a few
thousand at most. Against this, `elecStat` no longer carries
four dead columns after its fit if the six pieces are released
there (36.9 item 4).

### 36.4 Why Byte-Identity Is Expected

Every sum and product keeps its operands and their order. What
changes is where an operand is stored: a column of a
two-dimensional array becomes a one-dimensional array, or a
column of a smaller matrix. Stage A of step 4 made the same kind
of change to the convergence measure (a section of `exchRhoOp`
handed to a routine as an array of its own) and every run stayed
identical. The solver receives the same numbers in the same
order in a matrix of the same leading dimension.

The two places with more than a change of storage, and so the
two to watch:

- `fitElecStatPot` forms its first right-hand side from five
  columns in one statement (line 1132). The statement keeps its
  five terms in their order.
- `residualByType`, if it is given `numPotTypes` places (36.9
  item 3): line 919 already reads only those places.

### 36.5 Seam Inventory

Where each array comes from, who allocates it, who fills it, who
reads it, who releases it.

**`generalRho (potDim, 6+spin)`**: host; allocated by
`fitValenceCharge` (line 417); released by `releaseUpdateArrays`
(line 2759). For each member, who sets it and who reads it:

- *total.* Set by `fitValenceCharge`. Read by `divideCharge`,
  `sumElecStatEnergy`, `formMeshDensities`, `sumTotalEnergy`,
  `writePotentialFile`; written to the SCF HDF5 file (line 574).
- *valence.* Set by `fitValenceCharge`. Read by
  `makeElecStatPot`, `sumElecStatEnergy`, `makeDarwinPot`,
  `measureConvergence`, `writePotentialFile`; written to the
  HDF5 file (line 579).
- *core.* Set by `fitValenceCharge` (read from the setup file,
  or zero). Read by `makeElecStatPot`, `formMeshDensities`,
  `makeDarwinPot`, `sumTotalEnergy`.
- *neutral.* Set by `divideCharge`. Read by `makeElecStatPot`.
- *residualByTerm.* Set by `divideCharge`. Read by
  `makeElecStatPot`, `sumElecStatEnergy`.
- *residualByType.* Set by `divideCharge`. Read by
  `makeElecStatPot`.
- *nuclear.* Set by `divideCharge`. Read by
  `sumElecStatEnergy`.
- *spinDifference.* Set by `fitValenceCharge`. Read by
  `formMeshDensities`, `sumTotalEnergy`, `sumMagneticMoments`,
  `writePotentialFile`; written to the HDF5 file (line 585).

Two reads hand a section to a routine of another module:
`makeDarwinPot` passes the terms of one type of the core and the
valence charge to `O_Darwin` (lines 1752, 1757), and
`measureConvergence` passes the whole valence charge to
`startMeasure` (line 2315). Both become sections of a
one-dimensional array; the routines receive the same numbers.

In the first iteration of a spin-polarized run the spin
difference is replaced by the valence charge times
`spinSplitFactor` (line 539). That statement keeps its place.

**`elecStatPot (potDim, 6)`**: host; allocated by
`makeElecStatPot` (line 818); released by `formOutputPot` (line
2139). The six pieces are set by `makeElecStatPot` (two of them
read from the setup file, lines 885 and 898) and read by
`sumElecStatEnergy` and `fitElecStatPot`. The fitted pair is set
by `fitElecStatPot` and read by `makeDarwinPot` (the "trace"
output only) and `formOutputPot`.

**`exchCorrPot (potDim, 2+spin)`**: host; allocated by
`makeExchCorrPot` (line 1230); released by `formOutputPot`.
(PSEUDOCODE 70.4 moved the release to `releaseUpdateArrays`,
step 16, because the hand-over to the force stage reads the
array after step 9.)
Added to at every mesh point by `evaluateFunctionalOnMesh`
(lines 1547-1662, where a loop index `k` runs over the columns
in three of the branches); solved at line 1297; read by
`makeDarwinPot`, `sumTotalEnergy` and `formOutputPot`.

**Outside the host.** No other compiled file uses either array.
`scfMixing.F90` names `elecStatPot(:,1) + elecStatPot(:,2)` in
its inactive section (lines 1207, 1228), in text that is not
compiled; its note on what the caller must supply is brought
into agreement.

**The new module** is compiled before `potentialUpdate.F90` in
the two engine lists.

Not examined, as before: whether `makeSCFPot` runs on every MPI
process or only the first. Nothing here changes that.

### 36.6 What Changes in a Run's Output

Nothing.

### 36.7 Order Within the Step

One array at a time, as ARCHITECTURE 19.6 says, each built,
checked on the reference runs and committed before the next:

- 5a. `generalRho`, the charges. The largest: 135 lines name it.
- 5b. `elecStatPot`. 55 lines.
- 5c. `exchCorrPot`, if it joins.

One PSEUDOCODE section covers the three, with the legend of old
column to new member as its core and each of the reuse sites of
36.2 written out statement by statement.

### 36.8 Checks

Builds are incremental in the trees of step 3
(`jobs/claude/makescfpot_step3/cmake_build`, `cmake_build_mpi`),
with `FC` set to the compiler of the tree, and the engine of
step 4 (`jobs/claude/makescfpot_step4b/bin`, `bin_mpi`) as the
baseline. For each of 5a, 5b, 5c:

- the build, with no new warning naming the file;
- no use of the old array's name is left in compiled text
  (a search);
- the 23 reference runs (nickel oxide is not run, TODO R56):
  the iteration, energy and potential files byte-identical to
  the baseline's. The baseline is the step 4 engine and not the
  first reference, because step 4 added columns to the
  iteration file; the decks are the ones of
  `makescfpot_step4b/runs`, which carry the new entries;
- the SCF HDF5 file's charge datasets compared for one run
  (they are written from the named arrays);
- the suite; the stage time.

The reference set does not reach the gradient functional with a
spin-polarized calculation or a +U term that converges
(ARCHITECTURE 19.14); those branches are renamed by reading
alone, and the PSEUDOCODE says so where it touches them.

### 36.9 For the Programmer's Ruling

*RULED 2026-12-26: all six as proposed. `exchCorrPot` joins as
5c; the names stand; `residualByType` has one place for each
type; the six pieces of the electrostatic potential are released
when they have been fitted; each solve has a work matrix of its
own; the members are allocatable arrays.*

1. **Does `exchCorrPot` join?** ARCHITECTURE 19.4 names two
   arrays. This one has the same defect and a worse one (the
   meaning of a column depends on `spin`), and step 6 will hand
   it between modules. Proposed: yes, as 5c.
2. **Names.** Types `scfCharges`, `scfElecStatPot`,
   `scfExchCorrPot`, in a module `O_SCFData` (`scfData.F90`);
   host variables `charges`, `elecStat`, `exchCorr`; members as
   in 36.3. All open to change.
3. **`residualByType` sized by the number of types,** not by
   `potDim`. It is the honest size, and the only reader already
   takes that many. Proposed: yes.
4. **The six pieces of the electrostatic potential released when
   they have been fitted,** in `fitElecStatPot`, and not kept to
   `formOutputPot` as dead columns are today. It lowers memory
   slightly and makes a late read of a piece an error at once.
   Proposed: yes. (It moves a release; it changes no number.)
5. **Work matrices for the solves** (36.3), with the solutions
   copied into the named arrays, in place of handing the solver
   a named array and reinterpreting it. Proposed: yes; it is the
   point of the step at the three places that need it most.
6. **Allocatable arrays as members of a derived type.** This is
   Fortran 2003, not Fortran 90. gfortran and ifort both accept
   it, and the engine already uses other features of that
   standard (`associate` in `elpaSolve.F90`). The alternative
   within Fortran 90 is pointer members, which are easier to
   misuse. Proposed: allocatable members.

### 36.10 Results

*Coded and checked 2026-12-26 under PSEUDOCODE 62, in three
commits (5a the charges, 5b the electrostatic potential, 5c
exchange and correlation); `jobs/claude/makescfpot_step5/`. The
baseline is the engine of step 4
(`jobs/claude/makescfpot_step4b`). The reference set was 23
runs: nickel oxide is not run (TODO R56).*

1. *Builds,* after each of the three: serial and MPI,
   incremental in the trees of step 3, a quarter of a minute
   each, without a warning.
2. *The old names.* `generalRho` and `exchCorrPot` appear
   nowhere in the compiled text of `src/imago`. `elecStatPot`
   appears only in the inactive statements of `scfMixing.F90`,
   which are kept as they were, with a note beside them saying
   what the name corresponds to.
3. *Reference runs,* after each of the three: in all 23 (20
   serial, 3 MPI) the iteration file, the energy file and the
   potential file are byte-identical to the baseline's.
4. *The SCF HDF5 file* compared whole with the baseline's
   (`h5diff`): no difference, in four runs after 5a (silicon,
   KNbO3, two of iron with spin) and in two after 5b and after
   5c (KNbO3, iron with spin). The only objects the tool could
   not compare are datasets that are empty in both files.
5. *Spoiled copies,* each run on silicon and on iron with spin
   (scalar relativistic Ceperley-Alder). Every one changes a
   file:
   - the total charge read where the neutral charge is meant:
     iron's iteration and potential files change. Silicon's do
     not, which is right: with one potential type the residual
     charge is zero and the two charges are the same;
   - the two exchange-correlation energies exchanged: the
     iteration and energy files of both change;
   - the fitted residual part left out of the output potential:
     iron's iteration and potential files change; silicon's
     iteration file changes only in the columns of the newer
     measures, for the same reason as above;
   - the unconstrained fit used where the correction vector is
     meant: all three files of both change;
   - the two energies exchanged in the adding of one spin
     branch: iron's iteration and energy files change; silicon
     does not enter that branch.
   The copies were compiled to objects of their own and linked
   to engines of their own; the kept tree was not touched.
6. *The suite.* 2088 passed, 1 xfailed, 1 failed (the
   Lennard-Jones test of `test_element_data.py`, as before).
7. *Stage time,* "Make SCF Potential", KNbO3, five alternating
   runs: step 4 engine 1.23, 1.22, 1.22, 1.22, 1.22 s; step 5
   engine 1.21, 1.22, 1.22, 1.22, 1.22 s. No difference.
8. *Where the work departs from what was first written.* The
   work arrays are declared in the host and not in the routine
   that uses them, by the rule of step 1 that a step declares
   only its loop indices; PSEUDOCODE 62 was corrected before
   the code was written. The loop index `k` of
   `evaluateFunctionalOnMesh` is gone with the loops it ran.
9. *What the reference set reaches.* Every branch of the
   adding in `evaluateFunctionalOnMesh` is entered by some run:
   the three functionals without spin, the three with spin
   (iron), and the gradient functional. What it does not hold
   is a run with a +U term (ARCHITECTURE 19.14); the lines
   that write the +U terms to the potential file were not
   changed by this step.
