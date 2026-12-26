## 32. Dividing `makeSCFPot`, Step 1: Internal Routines

*Ruled on and coded 2026-12-25; PSEUDOCODE 57 is the level below,
and 32.8 holds the result of each check. Parent: ARCHITECTURE 19,
of which this is step 1 of 19.6. It rests on a reading of the
whole of `makeSCFPot` (lines 56 to 2269 of
`src/imago/potentialUpdate.F90` at commit `49868df`), every line;
line numbers throughout are those of that commit.*

### 32.1 What This Step Does

`makeSCFPot` is cut, where it stands, into routines that it
contains. Its body becomes a list of calls. No statement is
added, removed, or moved past another: every statement runs in
the order it runs today. No number the engine computes changes,
and no file it writes.

What a reader gains is the list. Today the order of the cycle's
potential update can be learned only by reading 2,000 lines; after
this step it is read in twenty.

What this step does not do: it does not name the columns of
`generalRho`, move anything to another file, sort the
commented-out code, repair anything, or give the routines
arguments. Those are steps 2 to 6 of ARCHITECTURE 19.6.

### 32.2 The Fortran Used

A subroutine may hold other subroutines after a `contains`
statement of its own. Such an *internal* routine sees every
variable of the routine that holds it (the *host*), and every
name the host takes from a module, without being passed them
(Fortran 2008, 16.5.1.4, host association). So the cut needs no
argument lists: the 80 or so locals of `makeSCFPot` stay declared
where they are and each internal routine uses the ones it needs.

That is the weakness of the step as well as its ease. An internal
routine does not say what it reads and what it sets; the sharing
that makes the routine hard to follow is all still there. 32.5
writes it down, so that a reader has it, and so that the later
steps which turn the sharing into arguments start from a list and
not from a search.

Three properties of the present code make the cut safe. Each was
checked by reading and by a search of the text:

- There is no `return`, `goto`, `exit` or statement label in the
  routine. A `return` inside an internal routine would leave only
  that routine, where today it leaves `makeSCFPot`.
- Every `cycle` belongs to a loop that the same routine will hold
  whole. No cut passes through a loop or an `if` block, with the
  one exception of 32.4, which is made on purpose.
- There is no preprocessor line in the routine. The real and the
  complex executable compile the same text.

### 32.3 The Cut

Line numbers are those of commit `49868df`. The names are the
names of ARCHITECTURE 19.12 where that section gives one, so that
a routine keeps its name when a later step moves it to a module.

| | Routine | Lines | What it is |
| --- | --- | --- | --- |
| 1 | `fitValenceCharge` | 252-439 | the charge fit and its stores |
| 2 | `divideCharge` | 441-557 | neutral, residual, nuclear charge |
| 3 | `makeElecStatPot` | 560-711 | six electrostatic potentials |
| 4 | `sumElecStatEnergy` | 713-838 | the electrostatic energy |
| 5 | `fitElecStatPot` | 840-879 | fit of the electrostatic potential |
| 6 | `makeExchCorrPot` | 881-1310 | exchange and correlation, and its fit |
| 7 | `makeDarwinPot` | 1312-1459 | the Darwin correction |
| 8 | `sumTotalEnergy` | 1461-1628 | the energies and their sum |
| 9 | `formOutputPot` | 1630-1766 | the potential that came out |
| 10 | `measureConvergence` | 1769-1835 | its change, on the meshes |
| 11 | `mixPotential` | 1837-2034 | the next iteration's potential |
| 12 | `writePotentialFile` | 2037-2127 | the potential file, with +U |
| 13 | `sumMagneticMoments` | 2129-2165 | magnetic moments, their file |
| 14 | `writeIterationRecords` | 2167-2229 | iteration line, energy file |
| 15 | `decideConvergence` | 2232-2239 | converged, or go on |
| 16 | `releaseUpdateArrays` | 2242-2264 | what is still allocated |

`fitValenceCharge` also scales the fitted charge to the number of
electrons, applies the spin kick of the first iteration, and
reads the core charge. `formOutputPot` also forms the difference
between the potential that came out and the one that was used.

The host keeps the declarations, the two time stamps, and the
sixteen calls between them.

There are sixteen and not the ten parts of ARCHITECTURE 19.2
because three of those parts hold two or three jobs of different
kinds (an energy and a fit; a file, a sum and a record), and the
list reads better with each named.

**Where memory is released.** Several arrays are released some
way after their last use: the densities on the mesh after the
energies (line 1625), the electrostatic and exchange-correlation
coefficients after the output potential (1757), the mesh operator
after the convergence measure (1833). Each release stays exactly
where it is in the order of execution, and so falls at the end of
the routine whose text it closes, which is not always the routine
that used the array. That is kept, because moving a release is a
change and this step makes none. Where each array ought to be
released is settled when the parts take arguments.

### 32.4 The One Cut Inside a Loop

`makeExchCorrPot` would be 430 lines, a fifth of the whole, and
most of it is two blocks inside the loop over potential sites:

- lines 953 to 1095, which turn the fitted charges into densities
  (and, for a gradient functional, derivatives) at the points of
  one site's mesh;
- lines 1097 to 1289, which evaluate the chosen functional at
  those points and add the result to the right-hand sides of the
  fit.

These two become internal routines of `makeSCFPot` as well,
`formMeshDensities` and `evaluateFunctionalOnMesh`, called from
inside the site loop of `makeExchCorrPot`. (Fortran does not allow
an internal routine inside an internal routine, so they stand
beside it and not within it; a routine of the host may call
another routine of the host.) `makeExchCorrPot` is then the
allocation, the loop with its three reads and two calls, and the
fit: about 100 lines.

Neither block uses the site number: it appears in them only in
commented-out `write` statements. So they need no argument. Their
lines are moved one level of indentation to the left; nothing else
about them changes.

This is where the one functional chosen by `xcCode` will be
called from when ARCHITECTURE 19.4 is carried out, and it is where
the gradient functional lives, which is to be carried through
unrepaired (ARCHITECTURE 19.14).

### 32.5 What Each Routine Reads and Sets

Only what crosses from one routine to another is listed. "Mesh
arrays" are `radialWeight` and `exchRhoOp` of
`O_ExchangeCorrelation`.

**1. `fitValenceCharge`**
- Allocates `tempOverlap`, `generalRho`, `typesMagneticMoment`,
  and `potAlphaOverlap` of `O_ElectroStatics`, which it reads
  from the file.
- Reads `potRho`, `intgConsts`, `chargeDensityTrace`,
  `numElectrons`, `spinSplitFactor`, `potCoeffs`.
- Sets `generalRho(:,1)` total, `(:,2)` valence, `(:,3)` core,
  `(:,8)` spin difference; and `electronDiff`, which the
  iteration line prints.
- Stores in the HDF5 file the potential used in this iteration
  and the three charges.

**2. `divideCharge`**
- Reads `generalRho(:,1)`. Sets `(:,4)` to `(:,7)`.

**3. `makeElecStatPot`**
- Allocates `elecStatPot` and sets its six columns from
  `generalRho(:,2)` to `(:,6)`.
- Allocates, reads and releases three operators one after the
  other, never two at once.

**4. `sumElecStatEnergy`**
- Reads `generalRho`, `elecStatPot`, `nucPotTrace`. Sets
  `elecStatEnergy`.

**5. `fitElecStatPot`**
- Overwrites `elecStatPot(:,1)` and `(:,2)` with the fitted
  potential in two pieces. After it, columns 3 to 6 hold nothing
  that is used. Uses `tempOverlap` as work space.

**6. `makeExchCorrPot`**, with `formMeshDensities` and
`evaluateFunctionalOnMesh`
- Allocates the mesh arrays, the three arrays of densities on
  the mesh, `exchCorrPot`, and (when `rel == 1`) the seven arrays
  of the Darwin correction. Allocates and reads `exchCorrOverlap`.
- Reads `generalRho(:,1)`, `(:,3)`, `(:,8)`.
- Sets `exchCorrPot`: for one spin, column 1 the potential, 2 the
  energy at the total density, 3 the energy at the core density;
  for two spins, columns 1 and 2 the potentials, 3 and 4 the
  energies.

**7. `makeDarwinPot`** (does nothing unless `rel == 1`)
- Reads `generalRho(:,2)`, `(:,3)`, `exchCorrPot`, `elecStatPot`.
- Sets the four parts of the correction, `darwinPot`, and
  `projectionMismatch`.

**8. `sumTotalEnergy`**
- Reads `potAlphaOverlap`, `exchCorrPot`, `generalRho`, `potRho`,
  the traces, the Darwin arrays, `elecStatEnergy`.
- Sets every energy, and `totalEnergy`, the argument of
  `makeSCFPot`. Stops the program if the total is positive.
- Releases the densities on the mesh and `exchCorrOverlap`.

**9. `formOutputPot`**
- On the first call allocates the mixing history (`xl0` to `yl2`
  of this module) and fills it.
- Sets `xl0`, `yl0` and `outputPot`.
- Releases `elecStatPot`, `exchCorrPot` and six Darwin arrays.

**10. `measureConvergence`**
- Reads the mesh of every site from the file a second time.
- Reads `outputPot`. Sets `testableDelta`.
- Releases the mesh arrays and `outputPot`.

**11. `mixPotential`**
- Allocates `rl0` to `drl2`. Uses `tempOverlap` as work space.
- Reads the history, `potAlphaOverlap`, `feedbackLevel`,
  `relaxFactor`, `currIteration`.
- Sets `potCoeffs` of `O_Potential` to the potential of the next
  iteration, and moves the history down one place.

**12. `writePotentialFile`**
- Reads `potCoeffs` (already that of the next iteration),
  `generalRho(:,1)`, `(:,2)`, `(:,8)`, and the +U arrays.

**13. `sumMagneticMoments`** (does nothing unless `spin == 2`)
- Reads `generalRho(:,8)`. Sets `totalMagneticMoment`.

**14. `writeIterationRecords`**
- Reads `electronDiff`, `testableDelta`, the energies,
  `totalMagneticMoment`, `projectionMismatch`.

**15. `decideConvergence`**
- Reads `testableDelta`. Sets `converged`, or adds one to
  `currIteration`. It comes after the records on purpose: they
  are written with the number of the iteration just done.

**16. `releaseUpdateArrays`**
- Releases what is left, with `potRho` and the traces that
  `O_ValeCharge` allocated.

### 32.6 The One Change to a Declaration

The loop indices `i`, `j`, `k` are declared in each internal
routine that uses them and removed from the host.

- No value of a loop index passes from one part to the next
  today. The compiler proves it: once the host's body is only
  calls, the host no longer uses the three, they are deleted from
  it, and any routine that used one without declaring it fails to
  compile under `implicit none`.
- The innermost loops of the engine's exchange-correlation work
  run on `j` and `k`. A loop index that belongs to another routine
  is one the compiler must keep in memory; a local one it keeps in
  a register.
- A routine that declares its own indices can be read alone.

Nothing else is declared in an internal routine. A name declared
there hides the host's variable of the same name without any
warning, which is the one trap of this construction; it is avoided
by declaring nothing but these three.

### 32.7 What a Routine Gains

Each internal routine gets a head comment, written for a student:
what the routine is for and the physics of it in a few lines; the
arrays it reads and the arrays it sets, from 32.5; and what it
allocates or releases. Every existing comment is kept, word for
word, with the statements it stands beside.

The comment at the head of the host is new as well: the sixteen
steps in order, one line each, and a paragraph on host
association so that a student who has not met an internal routine
is told what it is and why the routines below have no arguments.

### 32.8 Checks

1. **The text is the same.** A script takes the body of the old
   routine and the bodies of the new ones joined in the order of
   the calls (the two of 32.4 put back in their places), drops
   leading blanks, the new `subroutine`, `end subroutine`, index
   declarations, new comments and calls, and compares. The two
   must be equal line for line. This is the check that no
   statement was lost or reordered; the runs below could not see
   a slip in a branch they do not enter.
2. **It builds** in a separate tree, serial and with MPI, with no
   warning that the build of commit `49868df` did not give.
3. **The reference runs** of ARCHITECTURE 19.14 are repeated.
   For each, the iteration file, the energy file and the output
   potential are the same byte for byte, and the main output is
   the same but for dates and times. The three runs under MPI are
   compared with their own references.
4. **The suite** passes as before.
5. **Time.** The engine stamps the start and the end of every
   stage in its main output, "Make SCF Potential" among them. The
   time of that stage, summed over the iterations of a run, is
   compared with the reference for the runs of the table below,
   and must not be longer by more than the scatter between two
   runs of the same engine (the pairs `07`/`07r` and `10`/`10r`
   give that scatter).

**What this routine costs beside the rest** (asked by the
programmer with his ruling on 32.6). From the stamps of the
reference runs (`jobs/claude/scf_reference/stage_times.py`), the
share of the summed stage time:

| Run | Whole | Secular | Integrals | Charge | This |
| --- | --- | --- | --- | --- | --- |
| nickel oxide, 4 atoms | 354 s | 83% | 9% | 6% | 1.3% |
| iron, 1 atom | 8.2 s | 56% | 25% | 5% | 9.5% |
| KNbO3, 5 atoms | 7.3 s | 24% | 48% | 4% | 16% |
| quartz, 9 atoms | 6.8 s | 20% | 53% | 2% | 14% |
| water in a box | 0.4 s | 4% | 12% | - | 66% |

("Secular" is the secular equation, "Integrals" the integrals of
the electronic potential, "Charge" the valence charge density,
"This" `makeSCFPot`.)

So `makeSCFPot` is not always a small part: in a run of a few
seconds with few k-points it is a sixth of the time, and for one
molecule at one k-point it is most of a run that is over in less
than half a second. It becomes small as the secular equation
grows, which rises with the number of k-points and with the cube
of the size of the basis, where this routine's work rises about
with the square of the number of potential terms. None of these
runs is a large cell; the share in one was not measured here.
What 32.6 can change is a small part of that share again: the
innermost loops are sums over whole arrays, and the index is
touched once for each sum.

Check 3 cannot see the +U block of `writePotentialFile`, nor
whether the gradient functional's energy is right (ARCHITECTURE
19.14). Those lines are covered by check 1 and by being read.

**Results, 2026-12-25.** Everything is under
`jobs/claude/makescfpot_step1/`.

1. *The text.* `same_text.py` compares 1,787 lines of the old
   body with 1,787 of the new and reports them the same. Before
   it was trusted it was given three spoiled copies of the new
   file (one statement deleted; two adjacent statements
   exchanged; one old comment deleted) and reported each.
2. *The builds.* Serial and MPI, in `cmake_build` and
   `cmake_build_mpi`, without error. The serial build of the
   reference gave 14 warnings naming this file, 13 of them that
   a variable "may be used uninitialized"; the new builds give
   none naming it. Nothing was repaired: with the statements in
   internal routines the compiler no longer follows those
   variables from the place they are set to the place they are
   used, so it no longer makes the remark. The log of the
   reference's MPI build was overwritten by mistake during this
   work (a command run from the wrong directory), so for MPI the
   statement is only that the new log has no warning naming this
   file.
3. *The reference runs.* Twenty-four runs repeated with the new
   engines (`runs/`; all those of 19.14 that ran to an end,
   `14c` for nickel oxide), each from a copy of the files that
   `makeinput` wrote for its reference, so that the engine is
   the one thing changed. In all twenty-four the iteration file,
   the energy file and the output potential are the same byte
   for byte, the three MPI runs against their own references.
   The main output differs only in lines that carry a date or a
   measured time (the stamps and the timing reports), which is
   how two runs of one engine differ (`07` and `07r`).
4. *The suite.* 2022 passed, 1 expected failure, 1 failure
   (`test_element_data.py`, the Lennard-Jones coefficients of
   silicon): the result of the engine before the change.
5. *Time.* KNbO3 (run `07`) five times with each engine, turn
   and turn about (`timing/`): the "Make SCF Potential" stage
   took 1.29, 1.29, 1.29, 1.30, 1.30 s with the old engine and
   1.29, 1.30, 1.30, 1.32, 1.31 s with the new. The means differ
   by 0.01 s, which is the scatter. The nickel oxide run was made
   while the suite was running and its times mean nothing.

### 32.9 For the Programmer's Ruling

*All four RULED 2026-12-25 as proposed. On item 1: the names
stand, and the routines are to be documented as 32.7 says. On
item 3: agreed, with a rough measure wanted of what this routine
costs beside the secular equation and the valence charge; it is
in 32.8.*

1. **Sixteen routines, cut as in 32.3**, and their names.
2. **The cut inside the site loop** (32.4). Without it the
   exchange-correlation routine stays at 430 lines; with it, one
   loop of the old routine is no longer in one piece of text.
3. **The loop indices made local** (32.6). It is the one
   departure from "nothing but the cutting". Without it the step
   is purer and the innermost loops may run slower; check 5 would
   say by how much.
4. **Releases left where they are** (32.3), for a later step to
   place.

### 32.10 Noticed While Reading, and Left Alone

Each of these is carried through this step unchanged. None was
examined beyond being read.

- The Darwin arrays are allocated in the exchange-correlation
  part and released in the output-potential part.
- `rl0` to `drl2` are allocated in every call, also when
  `feedbackLevel` is 0, and `typesMagneticMoment` also when there
  is one spin.
- In the convergence measure `maxDelta` is the largest signed
  value, not the largest size, and is not used afterwards;
  `averageDelta` and `maxDelta` are overwritten by the second
  spin.
- `mixPotential` uses a history of two at most, whatever
  `feedbackLevel` is (ARCHITECTURE 19.11).
- `generalRho` has its eighth column only when `spin == 2`.
- In the gradient branch the second derivatives of the density
  are formed oddly: `SXY`, `SXZ` and `SYZ` are sums of the
  operator alone, with no density in them, and in `SXX`, `SYY`
  and `SZZ` the density multiplies only the second of two terms.
  This may be the source of the NaN energy of TODO R44. It is
  recorded there and not touched.
