## 59. Dividing `makeSCFPot`, Step 3: the Mixing Module
## (DESIGN 34; ARCHITECTURE 19.4, 19.6 step 3, 19.12; TODO R43)

*Written 2026-12-26 on the programmer's rulings of that day
(DESIGN 34.10), and coded the same day; the results are in
DESIGN 34.9. Two amendments made before or while coding are
marked where they stand (59.2 and 59.6).*

### 59.1 What This Codes

| File | Change |
| --- | --- |
| `src/imago/scfMixing.F90` | new: module `O_SCFMixing` |
| `src/imago/potentialUpdate.F90` | mixing and its history leave |
| `src/imago/imago.F90` | one `use`, one call, in `cleanUpSCF` |
| `src/imago/real/CMakeLists.txt` | the new source |
| `src/imago/complex/CMakeLists.txt` | the new source |
| `src/imago/auxiliary/scfMixingTest.f90` | new: test program |
| `src/imago/auxiliary/CMakeLists.txt` | the test program |
| `src/tests/test_scf_mixing.py` | new: judges the test program |

"Lines a-b" means lines of `src/imago/potentialUpdate.F90` at
commit `3469463`. The seam inventory is DESIGN 34.4.

### 59.2 The Module

```
module O_SCFMixing

   use O_Kinds
   implicit none
   private
   public :: mixPotential, cleanUpSCFMixing
   public :: mixingAnderson, spinSeparate, numFallBacks

   integer, parameter :: mixingAnderson = 1
   integer, parameter :: spinSeparate   = 1
   integer, parameter :: historyDepth   = 2
   real (kind=double), parameter :: determinantLimit = 0.01_double

   integer :: numFallBacks = 0

   real (kind=double), allocatable, dimension (:,:,:) :: usedHistory
   real (kind=double), allocatable, dimension (:,:,:) :: outputHistory
      ! (vectorLength, historyDepth+1, numChannels).  Place 1 of the
      ! middle index is the current iteration, place 2 the one before,
      ! place 3 the one before that.

contains
   mixPotential, mixChannelAnderson (private), cleanUpSCFMixing
   then, behind #if 0, the inactive section
end module
```

Each constant and each array carries its comment: for
`determinantLimit` the geometric reading and the history of the
number, as DESIGN 34.7 gives them, with the pointer "see the
project's task list, entry R54" left out of the code (a comment
says what the code is) and the substance kept: that the number
is empirical and that the cause of the failures it guards
against is not understood.

The head of the file, before the `module` line, is the
explanation of Anderson's paper (lines 2769-2927), under an
account of what the module is for, of the words it uses and of
the method as `mixChannelAnderson` codes it (the equations of
DESIGN 34.2). *(Amended 2026-12-26 while coding.)* The
explanation is unchanged but for two places where it says where
something is, which the move would make untrue:

- its last paragraph (lines 2921-2927, "This subroutine will
  take a parameter called the feedbackLevel ...") describes the
  arguments of `blendPotentialsSCF`, which it stood directly
  above. It stays directly above that routine, in the inactive
  section, and does not go to the head of the file;
- "the testableDelta variable that appears earlier in the
  potential update subroutine" becomes "the testableDelta
  variable of the potential update subroutine, makeSCFPot".

**`mixPotential`**

```
subroutine mixPotential (usedPot, outputPot, metric, iteration,
      mixingMethod, spinTreatment, feedbackLevel, relaxFactor,
      nextPot)

   real, intent(in)  :: usedPot(:,:), outputPot(:,:), metric(:,:)
   integer, intent(in) :: iteration, mixingMethod, spinTreatment,
                          feedbackLevel
   real, intent(in)  :: relaxFactor
   real, intent(out) :: nextPot(:,:)

   if (mixingMethod /= mixingAnderson)
      write to unit 20 and to standard output:
         "O_SCFMixing: unknown mixing method", mixingMethod
      stop
   if (spinTreatment /= spinSeparate)
      the same, "unknown spin treatment", spinTreatment
      stop

   vectorLength = size (usedPot, 1)
   numChannels  = size (usedPot, 2)

   ! First call (or first after a clean-up): make the history and
   !   fill every earlier place with this iteration's vectors.
   if (.not. allocated (usedHistory))
      allocate both (vectorLength, historyDepth+1, numChannels)
      numFallBacks = 0
      do place = 2, historyDepth+1
         usedHistory(:,place,:)   = usedPot(:,:)
         outputHistory(:,place,:) = outputPot(:,:)

   usedHistory(:,1,:)   = usedPot(:,:)
   outputHistory(:,1,:) = outputPot(:,:)

   do channel = 1, numChannels
      call mixChannelAnderson (usedHistory(:,:,channel),
            outputHistory(:,:,channel), metric, iteration,
            feedbackLevel, relaxFactor, nextPot(:,channel))

   ! Move the history along by one iteration, deepest place first.
   do place = historyDepth, 1, -1
      usedHistory(:,place+1,:)   = usedHistory(:,place,:)
      outputHistory(:,place+1,:) = outputHistory(:,place,:)
end
```

The comment that stood at lines 2111-2117 (the remembered output
potentials must include the Darwin correction) goes above the
first filling, reworded only as far as the module's ignorance of
physics requires: the caller must hand over the complete output
potential from the first call, because the method works with the
change between successive outputs; the engine's scalar
relativistic correction is given as the example.

The test for the first call is whether the history is allocated,
as today, and not whether `iteration` is 1.

**`mixChannelAnderson`** is lines 2311-2366 with the names
changed and nothing else. The correspondence:

| Today | In the module |
| --- | --- |
| `xl0(:,i)`, `xl1(:,i)`, `xl2(:,i)` | `used(:,1)`, `(:,2)`, `(:,3)` |
| `yl0(:,i)`, `yl1(:,i)`, `yl2(:,i)` | `output(:,1)`, `(:,2)`, `(:,3)` |
| `rl0`, `rl1`, `rl2` | `residual0`, `residual1`, `residual2` |
| `drl1`, `drl2` | `residualChange1`, `residualChange2` |
| `tempOverlap(:,j)` | `weightedColumn(:)` |
| `potAlphaOverlap` | `metric` |
| `currIteration` | `iteration` |
| `th1`, `th2` | `theta1`, `theta2` |
| `s11`, `s12`, `s22`, `t1`, `t2`, `det` | the same |
| `potCoeffs(:,i)` | `next(:)` |
| `potDim` | `vectorLength` |
| `0.01_double` | `determinantLimit` |

`used` and `output` are the dummy arguments `(:,:)` for one
channel. The five work vectors and `weightedColumn` are local
allocatable arrays, allocated on entry and released on exit.

```
theta1 = 0;  theta2 = 0
if (feedbackLevel /= 0) then
   if (iteration > 1) then
      residual0 = output(:,1) - used(:,1)
      residual1 = output(:,2) - used(:,2)
      residual2 = output(:,3) - used(:,3)
      residualChange1 = residual0 - residual1
      residualChange2 = residual0 - residual2
      s11 = s12 = s22 = t1 = t2 = 0
      do j = 1, vectorLength
         weightedColumn(:) = metric(:,j) * residualChange1(j)
         s11 = s11 + sum (weightedColumn(:) * residualChange1(:))
         t1  = t1  + sum (weightedColumn(:) * residual0(:))
      do j = 1, vectorLength
         weightedColumn(:) = metric(:,j) * residualChange2(j)
         s12 = s12 + sum (weightedColumn(:) * residualChange1(:))
         s22 = s22 + sum (weightedColumn(:) * residualChange2(:))
         t2  = t2  + sum (weightedColumn(:) * residual0(:))
      theta1 = t1 / s11
      if (feedbackLevel /= 1) then
         if (iteration > 2) then
            det = s11*s22 - s12*s12
            if (det/(s11*s22) >= determinantLimit) then
               theta1 = ( s22*t1 - s12*t2) / det
               theta2 = (-s12*t1 + s11*t2) / det
            else
               numFallBacks = numFallBacks + 1

next(:) = (1 - relaxFactor) *
             ((1-theta1-theta2)*used(:,1) + theta1*used(:,2)
                 + theta2*used(:,3))
        + relaxFactor *
             ((1-theta1-theta2)*output(:,1) + theta1*output(:,2)
                 + theta2*output(:,3))
```

The order of the two loops, of the statements in each, and the
grouping of the last statement are those of today (DESIGN 34.6).
The `else` that counts is the one statement with no counterpart
in the old code. The commented-out limit of 1e-8 (line 2351) is
not carried as a statement; the comment of `determinantLimit`
records it. The existing comments of lines 2287-2374 go with
their statements, the one at 2308-2309 ("basically copied from
the old code ... I don't know what they mean") replaced by the
account of DESIGN 34.2, as the programmer ruled for comments of
that kind when `atomRSCF` was designed (DESIGN 28, ruling 4).

**`cleanUpSCFMixing`** releases the two history arrays if they
are allocated, and does nothing otherwise.

**The inactive section** (lines 2740-3614 less the explanation,
which now heads the file) follows the last live routine, behind
its `#if 0`. Its heading changes in the sentences that say where
things are: `mixPotential` is "the live routines above", and
"once stood in makeSCFPot" names the file as well. The notes (b),
(d), (e) and (h) of "What the caller must supply", which say
where a piece belongs by naming `formOutputPot`, `mixPotential`
and `cleanUpPotentialUpdate`, are brought up to date in the same
way. The two routines and the pieces themselves do not change.

### 59.3 `potentialUpdate.F90`

1. **Module data.** Lines 19-25 (the comment, `xl0` to `yl2`)
   go. The banner "Begin list of module data" then heads an
   empty list; it stays, with one line saying the module keeps
   no data of its own between calls.
2. **`use`.** After line 122:
   `use O_SCFMixing, only: mixPotential, mixingAnderson,
   spinSeparate`, with a comment.
3. **Host declarations.** Line 205 becomes three: `usedPot`,
   `outputPot`, `potChange`, each `(:,:)` allocatable, each with
   a comment (the potential this iteration used; the one it
   produced; the second less the first). Lines 260-269 go.
4. **The call** (line 316):

   ```
   call mixPotential (usedPot, outputPot, potAlphaOverlap,
         currIteration, mixingAnderson, spinSeparate,
         feedbackLevel, relaxFactor, potCoeffs)
   ```

   Its comment says that the routine is in `O_SCFMixing`, that
   it keeps the history of earlier iterations itself, and that
   on return `potCoeffs` is the potential of the next iteration.
5. **`formOutputPot`** (lines 2079-2154) becomes:

   ```
   allocate (usedPot (potDim,spin), outputPot (potDim,spin),
             potChange (potDim,spin))
   do i = 1, spin
      usedPot(:,i)   = potCoeffs(:,i)
      outputPot(:,i) = elecStatPot(:,1) + elecStatPot(:,2)
                       + exchCorrPot(:,i)
      if (rel == 1) outputPot(:,i) = outputPot(:,i) + darwinPot(:,i)
      potChange(:,i) = outputPot(:,i) - usedPot(:,i)
   enddo
   the releases of lines 2142-2152, unchanged
   ```

   Lines 2097-2123 (the allocation and first filling of the
   history) go to the module in the form of 59.2. The comment of
   lines 2087-2093 goes with them, since it speaks of arrays
   kept across iterations. The comments of lines 2128-2129 and
   2133-2136 stay with their statements.
6. **`measureConvergence`**: `outputPot` becomes `potChange` at
   lines 2229 and 2248, and in the head comment.
7. **The internal routine `mixPotential`** (lines 2252-2374,
   head comment included) goes. What its head comment says of
   the method is in the module; the host's step list (line 58)
   says that step 11 is a routine of `O_SCFMixing`.
8. **`releaseUpdateArrays`**: lines 2730-2734 go; `deallocate
   (usedPot)` and `deallocate (outputPot)` are added; the head
   comment follows.
9. **`cleanUpPotentialUpdate`** (lines 4307-4320 and its
   comment) goes. Before it is removed the search is repeated:
   no file under `src/` calls it, and it releases nothing but
   the six arrays that have just left.
10. **Head comments** that name `xl0`, `yl0`, the history or the
    old `outputPot` (lines 2046-2078, 2156-2177, 2376-2395,
    2692-2706, and the host's at 32-84) are brought into
    agreement; the rule that a routine's head lists what it
    reads, sets, allocates and releases is kept.
11. **`tempOverlap`** stays: steps 1 and 5 use it.

### 59.4 `imago.F90`

In `cleanUpSCF`, where the cycle's arrays are released (the
calls of lines 1712-1720 of `imago.F90`): `use O_SCFMixing,
only: cleanUpSCFMixing` with the routine's other `use`
statements, and `call cleanUpSCFMixing` after `call
cleanUpPotential`. `mainSCF` is called once in a run and
`makeSCFPot` only inside it, so nothing mixes after this
release. If `cleanUpSCF` is entered by a process that never
mixed, the routine finds nothing allocated and returns.

### 59.5 The Build

`../scfMixing.F90` is added to the source list of `imagoG`
(`real/CMakeLists.txt`) and of `imago`
(`complex/CMakeLists.txt`), on the line before
`../potentialUpdate.F90`.

In `auxiliary/CMakeLists.txt`: a target `scfMixingTest` from
`../../kinds.f90`, `../scfMixing.F90`, `scfMixingTest.f90`, with
a comment like its neighbours'; its name added to the list of
programs that get their own module directory and to the
`install` list.

### 59.6 The Test Program and Its Tests

`scfMixingTest` reads its instructions from standard input, as
`xcFunctionalTest` does, so that the numbers of a case are
written once, in the Python that judges them. *(Amended
2026-12-26 before coding: the first draft had the program build
each case's vectors itself, which would have put every case in
two places.)* The input is a number of blocks, each of one of
three kinds:

```
sequence   vectorLength numChannels numCalls
           mixingMethod spinTreatment feedbackLevel relaxFactor
           the metric, row by row
           for each call:  iteration
                           for each channel: usedPot, then outputPot
linear     vectorLength numIterations
           mixingMethod spinTreatment feedbackLevel relaxFactor
           the metric; the matrix A; the vector b; the starting x
cleanup
```

A `sequence` block calls `mixPotential` once for each call with
exactly the vectors given and prints what came back. A `linear`
block closes the loop inside the program: `y = A x + b`, mix,
take the result as the next `x`, for the number of iterations
asked, printing each `x` (one channel). A `cleanup` block calls
`cleanUpSCFMixing`. After each of the first two kinds the
program prints `numFallBacks`. Every vector is printed with
seventeen figures on one labelled line. The program judges
nothing. Unit 20, which `mixPotential` writes to before
stopping, is opened on a scratch file by the test program.

`test_scf_mixing.py` runs it as `test_xc_functionals.py` runs
its program and as ARCHITECTURE 13 requires: `subprocess.run`
with a list for the command and `shell=False` written out, the
program's name a constant of the test file, found in
`$IMAGO_BIN` or `$IMAGO_DIR/bin`. It judges the nine cases of
DESIGN 34.8. Where a case
needs a number the module should have produced (`th1 = t1 /
s11`; `x + beta (y - x)`; the fixed point of the linear problem)
the Python works it out from the same formulas with `numpy`. The
fall-back case also reads the printed `numFallBacks`. The case
of an unknown method expects the message and no line of
results.

### 59.7 What Must Not Happen

- The module must not `use` any module but `O_Kinds`.
- No statement of `mixChannelAnderson` may be "simplified": not
  the two loops merged into one, not `matmul` or `dot_product`
  for the sums, not the last statement regrouped. Each would
  change the last bits of some run.
- The inactive routines do not change.
- `potCoeffs` is not passed as both `usedPot` and `nextPot`.

### 59.8 Order of Work

Everything under `jobs/claude/makescfpot_step3/`.

1. The module and the test program; build the test program
   alone; the tests of 59.6.
2. Each test shown to fail on a spoiled module, in a copy of the
   source tree under `jobs/claude/makescfpot_step3/`: `theta2`
   forced to zero; the metric replaced by the unit matrix; the
   history not moved along; the fall-back removed; channel 2
   given channel 1's history; the check of the method removed.
3. The edits of 59.3 to 59.5; builds, serial and MPI, in
   separate trees; warnings compared with step 2's logs.
4. The reference runs, all twenty-four; iteration, energy and
   potential files the same byte for byte.
5. The count of fall-backs in the reference runs, from the copy
   of the source tree with one print added there.
6. The suite; the stage time for KNbO3, five runs each.
7. Results into DESIGN 34.9; ARCHITECTURE 19.6; TODO R43.
8. Installing waits for the programmer's word.
