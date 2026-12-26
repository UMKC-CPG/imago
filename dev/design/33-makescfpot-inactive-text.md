## 33. Dividing `makeSCFPot`, Step 2: the Inactive Text

*Drafted, ruled on and coded 2026-12-25; PSEUDOCODE 58 is the
level below, and 33.9 holds the result of each check. Parent: ARCHITECTURE
19, of which this is step 2 of 19.6, and whose section 19.11
already rules on most of what follows. It rests on a reading of
every comment line of `src/imago/potentialUpdate.F90` at commit
`db40123`; line numbers throughout are those of that commit. 33.8
lists what the programmer is asked to rule on.*

### 33.1 What This Step Does

`makeSCFPot` and the text after it hold about 1,070 lines that
the compiler never sees: some 270 statements turned into comments
inside the routine, and four routines of 800 lines behind
`#if 0`. A student reading the routine meets them
in the middle of the live code and cannot tell an abandoned trial
from a note about what the code does. This step gives every such
line one of three fates, as 19.11 ruled:

- **removed**, where it is a print statement used once for
  debugging, or a trial that 19.11 judged not worth keeping;
- **recorded and removed**, where the idea is worth remembering
  and the text is not: 19.11 holds the idea, and 33.6 says where
  the text last stood;
- **gathered and kept**, where the text is wanted again: it
  leaves the live code and goes to one place, the inactive
  section that follows `makeSCFPot`, from which step 3 carries it
  to the mixing module.

Nothing is revived, repaired or reworded. No live statement
changes, with one exception that 33.5 describes: seven module
variables that only the inactive code uses.

After the step the body of `makeSCFPot` holds live statements and
comments about them, and nothing else, with the four exceptions
of 33.7.

### 33.2 What Counts as Inactive Text

A comment line whose content is a Fortran statement or part of
one, and every line between `#if 0` and `#endif`. A comment that
explains live code is not inactive text and is not touched, even
where it is laid out like code (the lists of what the columns of
`generalRho` and `elecStatPot` hold, the list of functional
codes, the table in `sumTotalEnergy`).

Out of scope, by 19.11 and by the ruling of 2026-12-25 on +U and
the gradient functional: everything after the inactive section,
that is, the routines `vonBarthHedin`, `oldEXCORR`, `pbe96`,
`GCOR2`, `g1`, `g2`. The older body that follows the `return` of
`vonBarthHedin` waits for that functional's move (R38).

### 33.3 Removed

Print statements written for one debugging session, and their
loops. None is guarded by a setting; each would have to be
edited to be used.

| Routine | Lines | What they printed |
| --- | --- | --- |
| `fitValenceCharge` | 437-445 | `potRho` |
| `divideCharge` | 662-670 | `generalRho` 1 to 4 |
| `divideCharge` | 751-759 | `generalRho` 5 to 8 |
| `formMeshDensities` | 1402-1405 | operator and charges |
| `evaluateFunctionalOnMesh` | 1653-1655 | densities at a point |
| `evaluateFunctionalOnMesh` | 1662-1669 | `exchCorrPot` |
| `formOutputPot` | 2299-2304 | the two potentials |
| `measureConvergence` | 2420-2421 | the two measures |
| `mixPotential` | 2501-2540 | the history, both forms |

That is 90 lines. Also removed, as 19.11 rules, the exchange of
"used" and "guessed" coefficients when the energy rises: in the
commented block of `formOutputPot` (lines 2261 to 2298), the note
that begins "NOT BEING USED NOW, DIDN'T WORK SO GREAT" and the
doubly commented lines that make the exchange (2264-2272,
2278-2284, 2288-2292). What is left of that block is in 33.5.

### 33.4 Recorded in ARCHITECTURE 19.11, and Removed

- **Mixing chosen by the total energy:** the routine
  `blendPotentialsTE`, lines 3502-3741, and its call, 2551-2557.
- **History kept by lowest energy:** the second half of
  `shiftPotentials`, lines 3769-3780.
- **Count of the mesh points where the spin difference exceeds
  the charge:** lines 158, 1287, 1313-1314, 1393-1400.
- **Gradient functional for unequal spins (code 250):** lines
  1720-1747.

33.6 adds to 19.11 the commit and the lines at which each stood,
so that the text can be had from the history of the repository
by anyone who wants it.

Two of these need a word.

*The history kept by lowest energy* also has fragments inside
`blendPotentialsSCF`, which is kept. They stay there, because
that routine is kept as it stands (33.5).

*The count of points* sits around a live repair. Where the spin
difference at a mesh point exceeds the total charge, the live
code cuts it back (`spinDiffSum = sign(totalSum,spinDiffSum) /
10`). The removed text counted and printed those points. The
repair stays; and since the measure of spin convergence that
ARCHITECTURE 19.13 asks for will want to know how often it acts,
19.11's record of the idea gains that pointer.

### 33.5 Gathered and Kept

The inactive section follows `makeSCFPot`. Today it holds a
heading, the long explanation of Anderson's paper, and four
routines behind `#if 0`. After this step it holds, in order:

1. **The heading,** rewritten (it now says four routines, tells
   the reader to "restore the call sites" in `makeSCFPot`, and
   cites a decision record by a path that no longer exists). The
   new one says what the section holds, that none of it is
   compiled, that ARCHITECTURE 19.11 is the record of why each
   piece is kept, and that it moves to the mixing module.
2. **The explanation of Anderson's paper,** lines 3057 to 3215,
   unchanged. It explains the live `mixPotential` as much as the
   inactive routines, and `mixPotential`'s head comment already
   points to it.
3. **`blendPotentialsSCF`,** lines 3217 to 3497, unchanged to the
   byte, with the commented-out lines it contains.
4. **`blendJointPotentials`,** lines 3784 to 4019, the same.
5. **"What the caller must supply",** a new sub-section holding
   the text that stood in the live code to serve these two
   routines. Each piece is moved as it is, comment marks and
   all, under a line saying where in the cycle it belongs:

   | Piece | From |
   | --- | --- |
   | The module's history arrays (declarations) | 21-40 |
   | Their allocation and first filling | 2204-2228 |
   | The record of the energy for each iteration | 2273-2277 |
   | The filling for the current iteration | 2285-2287 |
   | The comment that introduced the calls | 2494-2500 |
   | The call, one spin at a time | 2546-2550 |
   | The call on the sum and the difference of the spins | 2561-2591 |
   | The call on both spins as one vector | 2592-2608 |
   | The release of the arrays | 4717-4723 |

The whole section stays behind `#if 0`, so the comment marks of
item 5 are not needed to keep it from the compiler; they are
kept because removing them would be a change to text that
nobody has compiled, made without a way to check it.

**The one change to live code.** Lines 21 to 40 declare seven
module variables: `convergenceRecord`, `totalEnergyRecord`,
`usedPotCoeffs`, `guessedPotCoeffs`, `tempPotCoeffs`,
`tempGuessedPotCoeffs`, `tempUsedPotCoeffs`. They are live
declarations, and public, but no live statement in `src/` names
any of them (searched: every other file under `src/`, and every
uncommented line of this one). They are the history that
`blendPotentialsSCF` works on. Moving them to item 5 removes
seven unused variables from the compiled module and leaves the
live history, `xl0` to `yl2`, alone at the head of the file,
where a student will take it for what it is.

**The older call, not kept.** Lines 2542 to 2545 call
`blendPotentialsSCF` with the whole of `totalEnergyRecord`; lines
2546 to 2550 call it with one spin's column, which is what the
routine's argument (one dimension) accepts. The second is kept
and the first removed.

### 33.6 The Addition to ARCHITECTURE 19.11

One paragraph, saying that the text of each recorded idea and of
each removal stood last in commit `db40123`, at the lines DESIGN
33.3 and 33.4 give, and one sentence under "A count of the mesh
points" pointing to the spin measure of 19.13. The fates
themselves are not restated or changed there, except as the
programmer rules on 33.8.

### 33.7 What Stays in the Live Code, Though Commented

Four lines or groups, each for a reason:

1. **Line 529,** in `fitValenceCharge`: a second way of making
   the fitted charge hold the right number of electrons, by
   scaling every coefficient, where the live line adds a
   multiple of the integration constants' solution. See 33.8.
2. **Line 2654,** in `mixPotential`: the same test of the
   determinant with a limit of 1e-8 where the live limit is
   0.01. See 33.8.
3. **Line 2784,** in the +U block of `writePotentialFile`:
   `do k = 1, 7`, with a note that the choice between blocks of
   five and of seven is open. +U is carried through the division
   untouched.
4. **The older body of `vonBarthHedin`** and the commented lines
   of `pbe96`, outside the scope (33.2).

### 33.8 For the Programmer's Ruling

*All six RULED 2026-12-25 as proposed, and the checks of 33.9
accepted. Item 1 was ruled on condition that the loop be traced
first. It was: the live statements of `blendPotentialsSCF` end
with a loop, from `feedbackLevel` down to 1, that copies place
`i` of the used and of the guessed history to place `i+1`; and
`blendJointPotentials` ends with one that does the same and
moves the record of the energy as well. So each kept routine
moves its own history along, and a call of `shiftPotentials`
before either would move it twice. The one thing
`shiftPotentials` does that `blendPotentialsSCF` does not is to
move the record of the energy, which `blendPotentialsSCF` takes
as an argument and never reads; the reader of that record was
`blendPotentialsTE`. The proposal stands.*

ARCHITECTURE 19.11 was written from a reading that sorted the
inactive text into kinds. Going through it line by line found
six things it does not settle.

1. **`shiftPotentials`** (3743-3782) is not named in 19.11. Its
   live half moves the history along by one iteration, most
   recent first; its commented half is the history kept by
   lowest energy. `blendPotentialsSCF` has a loop of its own
   that moves the history along. *Proposed: removed, the
   commented half as the recorded idea, the live half as a
   duplicate, and its call (line 2559) with it.* The other
   course is to keep it in the section as a third routine.
2. **The older form of the convergence measure.** `potDifference`
   (declared in a comment at 283-290, formed at 2261-2262 and
   2294-2298, used at 2411, released at 2427) is what
   `outputPot` is now: the output potential less the used one,
   formed from the general-depth history. A comment at 283 says
   the declaration is kept so that the block can be brought back
   by removing one comment mark. *Proposed: removed, all of it.*
   The live `outputPot` does the same work, and a routine that
   is revived will be given its history by the mixing module,
   not by this block.
3. **Line 529,** the charge made right by scaling. It is one
   line, it is a real alternative, and it is nothing to do with
   mixing. *Proposed: it stays where it is, with one line of
   comment above it saying what it is,* so that it reads as a
   note and not as debris. The other course is to record it in
   19.11 and remove it.
4. **Line 2654,** the limit of 1e-8 on the determinant.
   *Proposed: it stays, and goes with `mixPotential` to the
   mixing module,* where step 3 makes the limit a named
   quantity; the old value is then a remark beside it.
5. **The seven module variables** of 33.5 leave the compiled
   module. *Proposed: as 33.5 says.* It is the one change the
   compiler sees, and the reference runs check it.
6. **The commented-out lines inside the two kept routines**
   (about 45 in `blendPotentialsSCF` and a few in
   `blendJointPotentials`: print statements, and fragments of
   the history kept by lowest energy). *Proposed: left alone in
   this step.* The routines are not compiled, so no check here
   could tell a careful removal from a careless one. They are
   cleaned when a DESIGN revives the routine and it can be run.

### 33.9 Checks

1. **Every line is accounted for.** A script takes the old file
   and the new one. Lines of the old that are not in the new
   must be exactly the lines 33.3, 33.4 and 33.8 remove, less
   those 33.5 moves; lines of the new that are not in the old
   must be exactly the new heading, the lines of the new
   sub-section that say where each piece belongs, and the one
   comment of ruling 3. Both lists are printed and read.
2. **The live code is the same.** With every comment line and
   everything behind `#if 0` taken out, the old file and the new
   differ in the seven declarations of 33.5 and in nothing else.
3. **The kept routines are the same** byte for byte.
4. **It builds,** serial and with MPI, and the warnings naming
   this file are those of the build of `db40123` or fewer.
5. **The reference runs** are the same byte for byte, as in
   DESIGN 32.8 check 3.
6. **The suite** passes as before.

There is no check of time: no executed statement changes.

**Results, 2026-12-25.** Everything is under
`jobs/claude/makescfpot_step2/`.

1. *Every line accounted for.* `accounted.py` passes. The lines
   written new are 68, all comments: the four of ruling 3, the
   heading of the section, and the banner and eight labels of
   the new sub-section. The script first failed, rightly, on one
   line: the release block is lines 4717 to 4723, and this
   document and PSEUDOCODE 58 had said 4716 to 4722. The
   documents were corrected, not the code. Before it was trusted
   the script was given four spoiled copies (a line changed in a
   kept routine; a live statement deleted; a debugging print put
   back; a line dropped from a moved piece). It reported three;
   the print it only listed among the new lines, so a test was
   added that fails on any line which was to be deleted and is
   still there, and it then reported all four.
2. *The live code.* 1,420 lines before, 1,413 after; the seven
   declarations and nothing else.
3. *The kept routines* (281 and 236 lines) and the explanation
   (159 lines) are the same.
4. *The builds.* Serial and MPI without error; no warning names
   this file, as in step 1, and the count of all warnings in the
   log is the same as step 1's (128) for both.
5. *The reference runs.* All twenty-four the same byte for byte
   in the iteration file, the energy file and the potential
   file; `rerun.log` has a line for each.
6. *The suite.* 2022 passed, 1 expected failure, and the one
   failure that is there before the change (`test_element_data`).

`makeSCFPot` went from 2,934 lines to 2,654, `mixPotential` from
208 to 90, and the file from 4,736 to 4,322. The commented-out
code left inside `makeSCFPot` is the three lines of 33.7.

### 33.10 What a Reader Gains

The body of `makeSCFPot` loses about 270 lines that are not
part of it. `mixPotential` loses 105 of its 200 and becomes what
its head comment says it is. The inactive section loses 280
lines (two routines) and gains about 120, and for the first time
holds in one place everything needed to bring Anderson's method
at general depth, or the joint mixing of the spins, back to
life.
