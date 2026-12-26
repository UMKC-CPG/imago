## 58. Dividing `makeSCFPot`, Step 2: the Inactive Text
## (DESIGN 33; ARCHITECTURE 19.6 step 2 and 19.11; TODO R43)

*Written 2026-12-25 on the programmer's rulings of that day
(DESIGN 33.8) and coded the same day on his word. The results of
the checks are in DESIGN 33.9.*

### 58.1 What This Codes

Edits to one file, `src/imago/potentialUpdate.F90`, and one
paragraph added to ARCHITECTURE 19.11. "Lines a-b" always means
lines of that file at commit `db40123`. Every line of the file
not named in 58.2 to 58.4 stays where it is and as it is.

There are three kinds of edit: a range is **deleted** (58.2); a
range is **moved**, unchanged, to the inactive section (58.3);
a few lines are **written new** (58.4). No line is altered in
place.

The seam inventory is short, because one live thing changes:
seven module variables are no longer declared. For each, who
declares it (this module, lines 21-39), who allocates, loads or
reads it (nobody: every statement that names one is a comment or
is behind `#if 0`; searched over every file under `src/`), and
who releases it (nobody: lines 4717-4723 are comments).

### 58.2 Deleted

In file order. A range that ends at a blank line takes the blank
with it where two blanks would otherwise be left together, and
not otherwise.

| Lines | In | What |
| --- | --- | --- |
| 158 | host declarations | `errorCount` |
| 283-290 | host declarations | `potDifference` and its note |
| 437-445 | `fitValenceCharge` | prints |
| 662-670 | `divideCharge` | prints |
| 751-759 | `divideCharge` | prints |
| 1287 | `makeExchCorrPot` | `errorCount = 0` |
| 1313-1314 | `makeExchCorrPot` | print of the count |
| 1393-1400 | `formMeshDensities` | the count and its message |
| 1402-1405 | `formMeshDensities` | prints |
| 1653-1655 | `evaluateFunctionalOnMesh` | prints |
| 1662-1669 | `evaluateFunctionalOnMesh` | prints |
| 1720-1747 | `evaluateFunctionalOnMesh` | code 250 |
| 2261-2272 | `formOutputPot` | `potDifference`; the exchange |
| 2278-2284 | `formOutputPot` | the exchange |
| 2288-2304 | `formOutputPot` | the exchange; prints |
| 2411 | `measureConvergence` | `potDifference` |
| 2420-2421 | `measureConvergence` | prints |
| 2427 | `measureConvergence` | `potDifference` |
| 2501-2545 | `mixPotential` | prints; the older call |
| 2551-2560 | `mixPotential` | calls of two removed routines |
| 3043-3055 | inactive section | the old heading |
| 3498-3783 | inactive section | two routines |

Lines 3498-3783 are `blendPotentialsTE` with the two comment
lines above it, and `shiftPotentials`.

### 58.3 Moved to the Inactive Section

| Piece | Lines |
| --- | --- |
| A. The history arrays | 19-40 |
| B. Their allocation and first filling | 2204-2228 |
| C. The record of the energy | 2273-2277 |
| D. The filling for the current iteration | 2285-2287 |
| E. The comment that introduced the calls | 2494-2500 |
| F. The call, one spin at a time | 2546-2550 |
| G. The call on the sum and the difference | 2561-2591 |
| H. The call on both spins as one vector | 2592-2608 |
| I. The release | 4717-4723 |

Where a piece leaves, the blank lines around the gap are reduced
to what was there on one side. Two places need saying:

- Piece A takes the comment of lines 19-20 with it, and the
  comment of line 42 then stands directly under the banner
  "Begin list of module data", where it is true of what follows.
- Lines 2197-2203, the first half of the comment above piece B,
  stay: they speak of arrays allocated once and kept, which is
  true of `xl0` to `yl2` just below.

### 58.4 Written New

**(a) The heading of the inactive section,** in place of lines
3043-3055. It says, in this order: that nothing from here to the
`#endif` is compiled, and that the long comment directly below
is the one exception in being read, since it explains the live
`mixPotential` as well; what the section holds (the explanation
of Anderson's paper; `blendPotentialsSCF`, his method for a
history of any depth, falling back to a shallower one when its
equations become ill-conditioned; `blendJointPotentials`, both
spins mixed as one vector; and what a caller of either must
supply); that the live `mixPotential` is the same method fixed
at a depth of two; that these are kept because the work on
convergence will return to them, and that they have not been
compiled or run in their present form, so that anyone reviving
one must expect to repair it.

The comment names no DESIGN or ARCHITECTURE section: it says
what the text is.

**(b) The guard moves.** `#if 0` stands at line 3216, below the
explanation. It stays there. The pieces of 58.3 go after
`end subroutine blendJointPotentials` and before `#endif`.

**(c) The sub-section "What the caller must supply",** made of a
banner comment and one label of one to three lines above each
piece, each saying where in the cycle the piece belongs:

```
banner: the two routines above work on a history of used and
        output potentials that their caller keeps. What follows
        is the text that did that work, as it stood, comment
        marks included.
label, then piece A   (module data, declared at the head of the
                       module)
label, then piece B   (once, in the first iteration, where the
                       live code allocates xl0 to yl2)
label, then piece C   (every iteration, after the total energy
                       is known; read by blendJointPotentials)
label, then piece D   (every iteration, inside a loop over spin,
                       where the live code fills xl0 and yl0)
label, then pieces E and F   (the plain use)
label, then piece G   (a second use: spin polarized, the sum and
                       the difference mixed separately)
label, then piece H   (a third use: both spins as one vector)
label, then piece I   (once, at the end of the calculation)
```

Piece A is live text today. Behind `#if 0` it needs no comment
marks and gets none.

**(d) One comment in `fitValenceCharge`,** above line 529, per
ruling 3: that the commented line below it is another way of
making the fit hold the right number of electrons, by scaling
every coefficient by the same factor, and that it is not used.

**(e) `cleanUpPotentialUpdate`** loses piece I and gains
nothing.

**(f) ARCHITECTURE 19.11** gains: `shiftPotentials` and the older
form of the convergence measure under "Removed outright", each
with its reason from DESIGN 33.8; the sentence of DESIGN 33.4
under the count of mesh points; and a closing paragraph giving
commit `db40123` and DESIGN 33.3 and 33.4 as the place to find
the removed text.

### 58.5 What Must Not Happen

- No line of `blendPotentialsSCF` (3217-3497) or of
  `blendJointPotentials` (3784-4019) changes.
- No line of the explanation (3057-3215) changes.
- Nothing after line 4020 changes, except piece I leaving.
- Lines 529, 2654 and 2784 stay (DESIGN 33.7).
- The head comments written in step 1 are checked against the
  result: `mixPotential`'s points to "the inactive subroutine
  blendPotentialsSCF", which remains true.

### 58.6 Order of Work

Everything under `jobs/claude/makescfpot_step2/`.

1. The check script, `accounted.py`, first. It holds the tables
   of 58.2 and 58.3 as data. From the old file (`git show
   db40123:...`) and the new one it does three things.
   (i) *Every line accounted for:* the old file with the ranges
   of 58.2 deleted and each piece of 58.3 taken out, and the new
   file with the pieces and the new lines of 58.4 taken out,
   must be equal but for blank lines; each piece must be found
   whole and unchanged in the new inactive section, in the order
   A to I; and the new lines are printed, to be read.
   (ii) *The live code:* both files with comment lines, blank
   lines and everything from `#if 0` to `#endif` dropped must
   differ in the seven declarations and nothing else.
   (iii) *The kept routines:* each must be identical in the two
   files.
   It is tried on spoiled copies before it is trusted: a kept
   routine with one line changed; a live statement deleted; a
   debugging print left in; a piece left out.
2. The edit, then the script.
3. Builds, serial and MPI, in separate trees; the warnings
   naming this file compared with those of step 1's build.
4. The reference runs, by step 1's driver pointed at this
   step's overlay; iteration file, energy file and potential
   file the same byte for byte.
5. The suite.
6. Results into DESIGN 33.9; ARCHITECTURE 19.6; TODO R43.
7. Installing waits for the programmer's word.
