## 57. Dividing `makeSCFPot`, Step 1: Internal Routines
## (DESIGN 32; ARCHITECTURE 19.6 step 1; TODO R43)

*Written 2026-12-25 on the programmer's rulings of that day
(DESIGN 32.9) and coded the same day on his word. The results of
the checks are in DESIGN 32.8.*

### 57.1 What This Codes

One change to one routine of one file,
`src/imago/potentialUpdate.F90`: the body of `makeSCFPot` is cut
into eighteen internal routines and replaced by sixteen calls.
The statements are those of commit `49868df`, lines 249 to 2267,
in their present order; "lines a-b" below always means those
lines, moved whole and unchanged, comments and commented-out code
included.

The seam inventory is DESIGN 32.5 and is not repeated. This
section is modelled on no other; there is no earlier section of
this kind.

Nothing outside `makeSCFPot` changes: not the module's data, not
the inactive routines, not the functionals that follow, not the
call in `imago.F90`.

### 57.2 The Host

```
subroutine makeSCFPot (totalEnergy)

   the use statements                     (lines 58-93, unchanged)
   implicit none
   the dummy argument                     (lines 98-99, unchanged)
   the local declarations                 (lines 101-247), less
      "integer :: i,j,k"                  (line 102, removed)

   call timeStampStart (18)               (line 250)

   call fitValenceCharge
   call divideCharge
   call makeElecStatPot
   call sumElecStatEnergy
   call fitElecStatPot
   call makeExchCorrPot
   call makeDarwinPot
   call sumTotalEnergy
   call formOutputPot
   call measureConvergence
   call mixPotential
   call writePotentialFile
   call sumMagneticMoments
   call writeIterationRecords
   call decideConvergence
   call releaseUpdateArrays

   call timeStampEnd (18)                 (line 2267)

contains

   the eighteen routines of 57.3, in the order of the calls,
   with formMeshDensities and evaluateFunctionalOnMesh after
   makeExchCorrPot

end subroutine makeSCFPot
```

Each call carries a comment of one or two lines saying what the
step does, so that the list reads as the account of the update.

Above the first statement the host gains a head comment (57.5).

### 57.3 The Routines

Each is `subroutine name` ... `end subroutine name`, with no
arguments. Each begins with its head comment (57.5), then
`implicit none`, then a declaration of those of `i`, `j`, `k` that
its lines use and of nothing else, then its lines.

| Routine | Lines | Indices |
| --- | --- | --- |
| `fitValenceCharge` | 252-439 | `i`, `j` |
| `divideCharge` | 441-557 | `i` |
| `makeElecStatPot` | 560-711 | `i` |
| `sumElecStatEnergy` | 713-838 | none |
| `fitElecStatPot` | 840-879 | `i` |
| `makeExchCorrPot` | 881-952, 1290-1310 | `i` |
| `formMeshDensities` | 953-1095 | `j` |
| `evaluateFunctionalOnMesh` | 1097-1289 | `j`, `k` |
| `makeDarwinPot` | 1312-1459 | `i`, `j` |
| `sumTotalEnergy` | 1461-1628 | `i` |
| `formOutputPot` | 1630-1766 | `i` |
| `measureConvergence` | 1769-1835 | `i`, `j`, `k` |
| `mixPotential` | 1837-2034 | `i`, `j` |
| `writePotentialFile` | 2037-2127 | `i`, `j`, `k` |
| `sumMagneticMoments` | 2129-2165 | `i` |
| `writeIterationRecords` | 2167-2229 | `i`, `j` |
| `decideConvergence` | 2232-2239 | none |
| `releaseUpdateArrays` | 2242-2264 | none |

The column of indices is what a reading of the lines gives; the
compiler is the judge of it (57.6 step 2). A blank or comment line
that falls between two ranges (251, 440, 558-559, 712, 839, 880,
1096, 1311, 1460, 1629, 1767-1768, 1836, 2035-2036, 2128, 2166,
2230-2231, 2240-2241) goes with the routine it introduces, or is
dropped if it is blank.

`makeExchCorrPot`, written out, since it is the one routine whose
lines are not one range:

```
subroutine makeExchCorrPot
   lines 881-931                (the allocations, the zeroing)
   do i = 1, numPotSites        (line 932)
      lines 933-951             (the type, the cycle, three reads)
      call formMeshDensities
      call evaluateFunctionalOnMesh
      lines 1290-1291           (two commented-out lines)
   enddo                        (line 1292)
   lines 1293-1310              (the overlap, the fit)
end subroutine makeExchCorrPot
```

The lines of `formMeshDensities` and `evaluateFunctionalOnMesh`
stood inside that loop and are moved three columns to the left.
No other line of the file changes its indentation: the internal
routines are written at the left margin of the host's body, as
the module's routines are written at the left margin of the
module.

### 57.4 What Must Not Happen

- No variable other than `i`, `j`, `k` is declared in an internal
  routine. A second declaration of a host's name would compile
  and would silently give the routine a variable of its own.
- No statement is changed to make a line fit, to tidy, or to
  repair. A line of the old routine that is longer than 80
  columns stays as it is (lines 1266 to 1274 are such, and are
  commented-out code).
- No `use` statement moves into an internal routine.

### 57.5 The Comments

**Head of the host.** In this order: what `makeSCFPot` is for and
when the cycle calls it; the sixteen steps, one line each, in a
block the reflow tools leave alone (`!!`); what an internal
routine is and why the routines below take no arguments (they see
the variables declared here); the one rule that follows for
anyone who edits them (declare nothing in them but a loop index);
where the map of what each routine reads and sets is kept (the
head of each routine).

**Head of each routine.** In this order: one paragraph on what
the routine does and the physics or the numerical method of it;
then, each in a `!!` block with one name to a line and a few words
on what the array holds, "Reads", "Sets", and where they apply
"Allocates" and "Releases", taken from DESIGN 32.5 and checked
against the lines; then anything a reader must know before
reading on (that a release closes the routine which did not use
the array; that `potCoeffs` after `mixPotential` is the potential
of the next iteration; that `decideConvergence` follows the
records on purpose).

The comments name no DESIGN or PSEUDOCODE section for the
division itself: a comment says what the code is, not how it came
to be so. References that the old comments make (DESIGN 16.4 and
the like) stay.

### 57.6 Order of Work

1. The check script first: `jobs/claude/makescfpot_step1/
   same_text.py`. It reads the old file (from `git show
   49868df:src/imago/potentialUpdate.F90`) and the new one. From
   the old it takes lines 249 to 2267. From the new it takes the
   bodies of the internal routines, joined in the order of the
   calls, with the bodies of `formMeshDensities` and
   `evaluateFunctionalOnMesh` put where their calls stand. From
   both it strips leading blanks and drops blank lines. From the
   new it drops what 57.2 and 57.3 add: `subroutine` and
   `end subroutine` lines, `implicit none`, the index
   declarations, the calls, and every comment line that is not in
   the old text. Because the last rule could hide a lost comment,
   it also checks the other way: every comment line of the old
   text is in the new. It prints the first difference or "same".
   It is tried on a copy of the new file with one statement
   deleted and one pair exchanged, and must report both.
2. The edit. Then a build in a separate tree
   (`jobs/claude/makescfpot_step1/cmake_build`): with `i`, `j`,
   `k` gone from the host, a missing index declaration is a
   compile error.
3. The script of step 1 on the result (DESIGN 32.8 check 1).
4. Serial and MPI builds; their warnings for this file compared
   with those of the build of `49868df` in
   `jobs/claude/scf_reference/` (check 2).
5. The reference runs, each in a new directory of
   `jobs/claude/makescfpot_step1/runs/`, with the overlay of
   this build. Each starts from a copy of the files that
   `makeinput` wrote for its reference run (`rerun_one.sh`), not
   from a second call of `makeinput`, so that the engine is the
   one thing that differs. Then the comparison of check 3 and
   the stage times of check 5.
6. The suite (check 4).
7. Results into DESIGN 32.8; ARCHITECTURE 19.6; TODO R43.
8. Installing waits for the programmer's word.
