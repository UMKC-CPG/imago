## 66. `pbe` in the Form of `libxc`, and the Engine's Fit by Parts
## (DESIGN 41; ARCHITECTURE 18.10; TODO R43, R60)

*Drafted 2026-12-29 on the programmer's ruling of DESIGN 41.11
(by parts, on condition that he sees the energies both ways
before the old path is removed), and accepted by him the same day
with the four rulings of 66.8.*

### 66.1 What this codes

DESIGN 41: the functional of Perdew, Burke and Ernzerhof returns
the energy and the first derivatives of the energy in a unit
volume, in place of a finished potential; the engine stores four
values for each Gaussian at each sample point in place of ten,
forms no second derivative of a density, and forms the right-hand
side of its fit by parts.

**The models,** each checked against its own code before it was
used here (2026-12-29):

- PSEUDOCODE 65.2 for the routines of the module, against
  `src/xcFunctionals.f90` lines 1051 to 1464. It agrees.
- PSEUDOCODE 65.3 and 65.4 for the engine, against
  `exchCorr.f90` and `scfExchCorrPot.F90`. They agree.
- PSEUDOCODE 65.6 for the tests, against
  `src/tests/test_xc_functionals.py`; the departure the header of
  65 records (15,001 radial points) is what the file has.

**The files changed:**

| file | what |
| --- | --- |
| `src/xcFunctionals.f90` | 66.2 |
| `src/imago/exchCorr.f90` | 66.3 |
| `src/imago/hdf5SCFExco.f90` | 66.3 |
| `src/imago/scfExchCorrPot.F90` | 66.4 |
| `src/imago/auxiliary/xcFunctionalTest.f90` | 66.5 |
| `src/tests/test_xc_functionals.py` | 66.6 |

No file is added and none is removed.

### 66.2 Changed: `src/xcFunctionals.f90`

Three routines change their argument lists and their bodies.
`perdewWangCorr` and the constants do not change. The head
comment of the module is rewritten where it describes a
functional of the gradient: what it is given (the density, the
spin difference, and three numbers made from the gradients of
those two), what it returns, that it returns NO finished
potential, and the equation by which a caller builds one or
avoids building one (DESIGN 41.1). It names `libxc` as the origin
of the form.

**`pbeExchange (totalRho, gradSqTotal, exchEnergy, exchPot,
exchByGradSq)`**

```
if totalRho < smallThresh: the three outputs are zero; return

pbeMu         = pbeBeta pi^2 / 3
fermiWave     = (3 pi^2 totalRho)^(1/3)
scaledGradSq  = gradSqTotal / (2 fermiWave totalRho)^2      s^2
denominator   = 1 + pbeMu scaledGradSq / pbeKappa
enhancement   = 1 + pbeKappa - pbeKappa / denominator        F
enhanceSlope  = 2 pbeMu / denominator^2                      F1
exchUniform   = -3 fermiWave / (4 pi)

exchEnergy   = exchUniform enhancement
exchPot      = (4/3) exchUniform
               (enhancement - scaledGradSq enhanceSlope)
exchByGradSq = exchUniform enhanceSlope
               / (8 fermiWave^2 totalRho)
```

Gone: `gradSize`, `laplacian`, `gradDotGradOfSize`, `scaledGrad`,
`scaledMixed`, `scaledLaplace`, `enhanceCurve`.

**`pbeCorrelation (totalRho, gradSqTotal, corrEnergy, corrPot,
corrByGradSq)`**

```
if totalRho < smallThresh: the three outputs are zero; return

pbeGamma, ratio, fermiWave, densityParam, screenWave: as now
gradSquared = gradSqTotal / (2 screenWave totalRho)^2        t^2
perdewWangCorr (densityParam -> uniformEnergy, uniformSlope)
strengthA, numerPoly, denomPoly, gradEnergy: as now
slopeAOfEnergy, commonDenom, onePlusTwo: as now
gradEnergyByA, gradEnergySlope: as now
densityChange: as now

corrEnergy   = uniformEnergy + gradEnergy
corrPot      = uniformEnergy - densityParam uniformSlope / 3
             + gradEnergy + densityChange
             - 7 gradSquared gradEnergySlope / 6
corrByGradSq = gradEnergySlope / (8 screenWave^2 totalRho)
```

Gone: the three old inputs, `scaledGrad`, `scaledMixed`,
`scaledLaplace`, `gradEnergyByAT`, `gradEnergyCurve`,
`densityChangeAtT`.

The comment of the routine keeps its account of the variables and
of the energy, replaces "THE POTENTIAL" by the two derivatives
with the reason for each term (-(7/6) t^2 H1 is t changing with
the density at a fixed gradient), keeps "WHAT UNEQUAL SPIN
POPULATIONS WOULD NEED", and adds the property of DESIGN 41.3:
at a gradient of zero `corrByGradSq` and `exchByGradSq` are equal
and opposite, with the citation.

**`pbe (totalRho, spinDiffRho, gradSqTotal, gradTotalDotSpin,
gradSqSpin, exchCorrEnergy, potUp, potDown, energyByGradSqTotal,
energyByGradTotalDotSpin, energyByGradSqSpin)`**

```
if spinDiffRho is not zero: stop with the present message
call pbeExchange and pbeCorrelation with totalRho, gradSqTotal
exchCorrEnergy            = exchEnergy + corrEnergy
potUp = potDown           = exchPot + corrPot
energyByGradSqTotal       = exchByGradSq + corrByGradSq
energyByGradTotalDotSpin  = 0
energyByGradSqSpin        = 0
```

`gradTotalDotSpin` and `gradSqSpin` are read by nothing. The
comment says why they are in the list (the contract is fixed for
spin, ARCHITECTURE 18.10), that the last output is not in truth
zero and is not formed until unequal spin populations are coded,
and that both zeros multiply the gradient of a spin difference
that is itself zero.

### 66.3 Changed: the setup stage

**`src/imago/exchCorr.f90`, `makeECMeshAndOverlap`.**

- `numOpValues` is 4 when `GGA == 1` (it was 10), and the
  allocation of `exchRhoOp` uses it.
- The six products `xxdistance` to `zzdistance` go: their
  declarations, the lines that set them to zero, and the lines
  that form them. `xdistance`, `ydistance`, `zdistance` stay.
- The accumulation of rows 5 to 10 goes. Rows 1 to 4 are
  accumulated as now.
- The comment "WHAT THE TEN ROWS HOLD" becomes one of four rows:
  the Gaussian and the Gaussian times d_x, d_y, d_z; no exponent
  in them; the gradient of the Gaussian is -2 alpha times rows 2
  to 4; and the two uses of that in `scfExchCorrPot.F90` (the
  gradient of a density, and the gradient of each Gaussian in the
  fit by parts).

`exchCorrOverlap` is formed from row 1 as now.

**`src/imago/hdf5SCFExco.f90`.** `potPoints(3)` is 4 where it is
10, in both places (where the group is made and where it is
opened), with the comment above each.

### 66.4 Changed: `src/imago/scfExchCorrPot.F90`

**Declarations of `makeExchCorrPot`** (an internal routine may
declare only its loop indices, DESIGN 32, so these are here):

- `numOpValues` is 1 or 4.
- `numDensityValues` goes. `exchCorrRho`, `exchCorrRhoCore` and
  `exchCorrRhoSpin` each hold one value for each point, the
  density, whatever the functional.
- New, allocated only when `GGA == 1` and released with the
  densities:
  - `gradRho (3, maxNumRayPoints)`: the gradient of the total
    density at each point;
  - `gradSqRho (maxNumRayPoints)`: that gradient dotted with
    itself;
  - `gradSqRhoCore (maxNumRayPoints)`: the same for the core
    density.
- `gradRhoCorePoint (3)`: the gradient of the core density at the
  point in hand. Only its square is kept.
- The eighteen scalars `SX` to `SZZC` go.
- `energyByGradSq`: the derivative that `pbe` returns for the
  total density.
- Three more variables that receive outputs nothing reads:
  `unusedByGradSq`, `unusedByGradDot`, `unusedByGradSqSpin`,
  beside `unusedPotUp` and `unusedPotDown`. They are separate
  variables for the reason the comment there gives already.

**`formMeshDensities`,** inside `if (GGA == 1)`, for each point
j:

```
for each axis a = 1, 2, 3:
   gradRho(a,j) = -2 sum over the Gaussians of
                  potAlphas * charges%total * exchRhoOp(:,j,1+a)
   gradRhoCorePoint(a) = the same with charges%core
gradSqRho(j)     = sum over a of gradRho(a,j)^2
gradSqRhoCore(j) = sum over a of gradRhoCorePoint(a)^2
```

The comment of the routine loses the second derivatives and the
three numbers g, L and q, and says what is formed and why the
vector is kept for the total density and not for the core (the
fit of the potential needs the vector; an energy needs the
square alone).

**`evaluateFunctionalOnMesh`,** the branch of codes 200 and 400,
for each point j:

```
call pbe (exchCorrRho(1,j), 0, gradSqRho(j), 0, 0,
          -> currentExchCorrPot(2), currentExchCorrPot(1),
             unusedPotDown, energyByGradSq,
             unusedByGradDot, unusedByGradSqSpin)
call pbe (exchCorrRhoCore(1,j), 0, gradSqRhoCore(j), 0, 0,
          -> currentExchCorrPot(3), unusedPotUp, unusedPotDown,
             unusedByGradSq, unusedByGradDot,
             unusedByGradSqSpin)

potential(:,1) += radialWeight(j) *
   ( currentExchCorrPot(1) * exchRhoOp(:,j,1)
   - 4 energyByGradSq * potAlphas(:) *
        ( gradRho(1,j) * exchRhoOp(:,j,2)
        + gradRho(2,j) * exchRhoOp(:,j,3)
        + gradRho(3,j) * exchRhoOp(:,j,4) ) )
energyTotal(:) and energyCore(:): as now
```

The factor -4 is the 2 of DESIGN 41.1 times the -2 of the
gradient of a Gaussian. The comment of the branch gives the
equation of 41.1, says that the second line is the part of the
potential that is never formed at a point, and says plainly that
on these sample points the equality is approximate (DESIGN 41.2).

The other five branches do not change.

### 66.5 Changed: the test program

`src/imago/auxiliary/xcFunctionalTest.f90`, the form of the three
words `pbe`, `pbe-exchange`, `pbe-correlation`. Each point's line
is `totalRho spinDiffRho gradSqTotal gradTotalDotSpin
gradSqSpin`. For `pbe` the program prints the energy, the two
potentials and the three derivatives; for a part, the energy, the
potential and the one derivative. The head comment is changed to
match.

### 66.6 Changed: the test file

`src/tests/test_xc_functionals.py`, the block of the functional
of the gradient.

- `run_gradient_functional (program, directory, word, total_rho,
  grad_sq, spin_diff_rho=0, grad_dot_spin=0, grad_sq_spin=0)`,
  returning the columns printed.
- `radial_density` returns the density, its first derivative
  along the radius, and no more.
- The tests of the energy are kept, given the square of the
  gradient where they gave its size: the uniform gas, the energy
  against the second coding, the hydrogen exchange energy, the
  bound on the enhancement, the threshold, the refusal of a spin
  difference, the sum of the parts (now three columns each).
- `test_pbe_derivatives_by_differences` (check 1, new). At the
  forty values of r_s with s of 0, 0.1, 0.5, 1, 3 and 10, for
  each of the three words: the program's energy times the
  density, at the density and the squared gradient each moved up
  and down by a step and by half that step; the central
  difference at the two steps, combined as (4 half - whole) / 3;
  compared with the program's `potUp` and its derivative. The
  measure is the difference over a scale that cannot vanish: for
  the potential, the size of the exchange potential of the
  uniform gas; for the derivative, the size of `exchByGradSq` at
  s = 0 (DESIGN 41.3). At s = 0 the squared gradient is moved up
  only, by a one-sided formula of the same order. Tolerance 1e-7,
  adjusted once to what the step allows when the test is first
  run, and the docstring says what was found.
- `test_pbe_potential_is_derivative_of_energy` (check 2). The
  density, the grid, the two added Gaussians and the coefficient
  of 65.6. The left side as now. The right side by parts: the sum
  over the grid of 4 pi r^2 times (`potUp` times the added
  Gaussian, plus 2 times the derivative times rho' times the
  added Gaussian's own derivative along the radius). The four
  values of DESIGN 39.2 to 1e-7 of each.
- `test_pbe_gradient_terms_cancel_at_zero_gradient`: at s = 0,
  `pbe-exchange` and `pbe-correlation` return derivatives whose
  sum is below 1e-12 of either.

### 66.7 Order of work, and checks

The checks are DESIGN 41.10, by number. Everything is under
`jobs/claude/pbe_form/`. Builds are incremental, in the kept
trees `jobs/claude/makescfpot_step3/cmake_build` (serial) and
`cmake_build_mpi`, each with `FC` set to its own compiler, to
overlay `bin` and `bin_mpi` directories under
`jobs/claude/pbe_form/`. The data directory is the installed one.
The results of the present engine are the runs that exist:
`jobs/claude/r44_pbe/runs_check6/` (the three reference runs with
`pbe`), `jobs/claude/r44_pbe/helium/` (helium), and
`jobs/claude/r38_vbh/runs_check5/` (the 19 others).

1. `xcFunctionals.f90` (66.2), `xcFunctionalTest.f90` (66.5),
   `test_xc_functionals.py` (66.6). Build the test program and
   the atomic programs ONLY: the engine does not compile until
   step 3, because its call of `pbe` has the old list. The tests
   of the module (checks 1, 2, 3) and of `atomRSCF`.
2. A scratch copy of the module with -(7/6) t^2 H1 left out,
   built by hand under `jobs/claude/pbe_form/`, is to fail checks
   1 and 2. Not in `src/`.
3. `exchCorr.f90`, `hdf5SCFExco.f90` (66.3) and
   `scfExchCorrPot.F90` (66.4). Build, serial and with MPI. No
   new warning names a file of this section.
4. **Check 4, and then stop.** Helium in the 8 A and the 12 A
   box with code 200, and the three reference runs with `pbe`,
   with the new engine. For each, beside the same run of the
   present engine: the total energy, the number of iterations,
   the highest occupied level, and for helium the difference from
   code 101 and from the published value. The table goes to the
   programmer. NOTHING BELOW IS DONE UNTIL HE HAS RULED ON IT,
   and nothing of steps 1 to 3 is committed before that unless
   he asks.
   - If he accepts: step 5.
   - If he does not: the three engine files are returned to their
     committed state on his word, this section and DESIGN 41 are
     amended for course (b) of 41.11 before any further code, and
     the module is reworked to that amendment.
5. Check 5, with a print added to the engine by visible edits
   that are taken out again by visible edits before anything is
   committed: in `makeExchCorrPot`, in the first iteration only,
   `charges%total` and `exchCorrIntegrals%potential(:,1)` as it
   stands after the loop over sites, to a file of their own. The
   script `jobs/claude/pbe_form/by_parts_check.py`, given those
   coefficients, is to give the same right-hand side to rounding,
   for helium and for `04_silicon_200`.
6. With the print still in, the factor -4 of 66.4 is made -2 by
   a visible edit; check 5 is to fail; the edit is reversed. The
   print is taken out; the engine is rebuilt; `git diff` shows
   the changes of 66.3 and 66.4 alone.
7. Check 6: the 19 reference runs without `pbe`, byte for byte.
8. Check 8: the time of the stage "Make SCF Potential" and of the
   setup on `15b_knbo3_400`, present engine and new; and the size
   of the setup file.
9. Check 9: the full test suite, and the 80-character check.
10. The results go into DESIGN 41; ARCHITECTURE 18 and TODO R43
    are brought up to date.
11. Install only on the programmer's word. The runs of step 4
    then become the baselines for the three runs with `pbe`.

How the stage's time divides between the functional and the sums
(the second half of check 8) is left to the revision of DESIGN
40, which is where the loop over points is replaced and where
the answer is needed.

### 66.8 For the Programmer

RULED 2026-12-29: "I approve all four items".

1. **The names** (DESIGN 41.11 item 3, left open): the inputs
   `gradSqTotal`, `gradTotalDotSpin`, `gradSqSpin`; the outputs
   `energyByGradSqTotal`, `energyByGradTotalDotSpin`,
   `energyByGradSqSpin`; for the parts `exchByGradSq` and
   `corrByGradSq`; in the engine `gradRho`, `gradSqRho`,
   `gradSqRhoCore`, `gradRhoCorePoint`, `energyByGradSq`.
2. **How "both ways" is done** (step 4). Proposed: the old way is
   the runs that exist, made with the engine now installed; the
   new way is a test build under `jobs/claude/pbe_form/`. The
   source never holds both paths at once. The old path is not
   lost until he accepts, because nothing is committed before
   then. The alternative, both paths in the source with a switch
   between them, would be code written to be deleted.
3. **Five variables for outputs nothing reads,** in the engine's
   two calls of `pbe`. They are what a fixed argument list costs
   a caller that wants one number; the revision of DESIGN 40,
   with arrays, is where this is tidied.
4. **DESIGN 41.10 item 7 was wrong as first written** (one
   spoiled copy for two checks that no one change can fail) and
   was corrected while this section was written: two spoiled
   copies, steps 2 and 6.

### 66.9 Found while reading, and not opened here

- `hdf5SCFExco.f90` sets `potPoints(3)` in two places from the
  same test of `GGA`, and `exchCorr.f90` and `scfExchCorrPot.F90`
  each set a `numOpValues` of their own: one number written in
  four places. A single source for it belongs with the revision
  of DESIGN 40.
- The fit itself: TODO R60.

### 66.10 Added after step 4: the default radial spacing (DESIGN 41.13)

Step 4 was run and ruled on 2026-12-29: by parts is accepted,
with a default radial spacing of 0.9 for a functional of the
gradient and 0.8 otherwise (DESIGN 41.13 has the numbers). The
engine files of 66.3 and 66.4 stand as coded. What is added is
in `makeinput.py`, its resource-control file and its tests.

**`src/scripts/makeinputrc.py`**, in the block "Exchange
correlation mesh":

```
"xc_spacing_samp":          0.8,
"xc_spacing_samp_gradient": 0.9,
```

with a comment that says: the number is the ratio of each radius
along a ray to the one before it, so nearer 1 is finer; the
first is used for a functional of the density alone and the
second for a functional that also uses the gradient of the
density (column GGA of `xc_code.dat`), because the fit of such a
functional's potential is more sensitive to the spacing; and
`-samp` overrides either.

**`read_xc_table (table_path)`** returns a third value:

```
table_text, codes_in_table, gradient_codes

gradient_codes : list of int
    The codes whose row has 1 in the fifth field (column GGA).
for each row (a line of at least five fields whose second
      field is a whole number, as now):
   row_code = int(fields[1])            # as now
   append row_code to codes_in_table    # as now
   if fields[4] == "1": append row_code to gradient_codes
```

The fifth field is compared with the text "1" and nothing from
the file is passed on: what is returned is the code rebuilt with
`int()`, as now (ARCHITECTURE 13). The docstring gains the third
value and names the column.

**`assign_rc_defaults`**:

```
self.xc_spacing_samp = rc["xc_spacing_samp"]          # as now
self.xc_spacing_samp_gradient =
      rc.get("xc_spacing_samp_gradient", 0.9)          # 41.13 item 1
```

The fall-back 0.9 was ruled on 2026-12-29 (DESIGN 41.13 item 1,
with the name and the baselines: "I approve all three items").
The comment beside it says that it serves a resource-control
file written before the entry existed, and that the number is
also in `makeinputrc.py`.

**Where the options are applied** (the block "Exchange
correlation"). The table is now read whether or not `-xccode`
was given:

```
imago_data = $IMAGO_DATA; if empty: stop, with the message of
      today reworded to say that the code in use is checked
      against the table (no longer "-xccode is checked")
table_text, codes_in_table, gradient_codes =
      read_xc_table (imago_data/xc_code.dat)
if -xccode was given: wanted_code = int(args.xccode)
else:                 wanted_code = int(self.xc_code)
if wanted_code not in codes_in_table:
   stop, with today's message and the whole table
self.xc_code = wanted_code
... -numvect and -weight as now ...
if -samp was given:
   the three numbers as given                         # as now
else if wanted_code in gradient_codes:
   self.xc_spacing_samp = self.xc_spacing_samp_gradient
```

One thing changes for a user who gives no `-xccode`: the default
code of the resource-control file is now checked against the
table as well, where before it was written unexamined.

The writer of `imago.dat` is not changed: it writes
`settings.xc_spacing_samp`.

**Help and documentation in `makeinput.py`**, every place that
states the default spacing: the description of `-xcmesh` in the
module docstring, the list of defaults ("spacing=0.8"), the
comment and `help` of `-samp` ("Default: 0.1 3.5 0.8"), and the
comment above the check of `-xccode`. Each is to say 0.8 for a
functional of the density alone and 0.9 for one that uses the
gradient, and that `-samp` sets it for either. No reference to a
chain document in a string a user sees.

**Tests** (`src/tests/test_xc_code_selection.py`): the three
existing tests of `read_xc_table` take the third value; new
tests for check 10 of DESIGN 41.13:

- `gradient_codes` of the shipped table is exactly [200, 400];
- a deck made for each code of the table carries 0.9 for those
  two and 0.8 for the rest (by whatever means the file's
  existing tests build a `ScriptSettings`; if none does, the
  choice is tested where the options are applied);
- `-samp 0.1 3.5 0.7` is written as given for code 100 and for
  code 200;
- a resource-control dictionary without the new entry gives the
  fall-back.

**Order of work from here.** Steps 5 to 9 of 66.7 are unchanged
and come first, with the decks' spacing as it stands (0.8):
they test the engine against itself and the script, and the 19
other runs must be the same byte for byte at 0.8. Then:

- 9a. `makeinputrc.py`, `makeinput.py` and the tests above; the
  full suite again.
- 9b. Check 11: helium (8 A, 12 A) and the three reference runs
  with `pbe`, new engine, 0.9 written into copies of their
  decks, under `jobs/claude/pbe_form/runs_baseline/`.
- Step 8's comparison is made as check 12 has it: present engine
  at 0.8 against new engine at 0.9.
- Step 11's baselines are the runs of 9b, not those of step 4.

**Seam.** The seam inventory is in DESIGN 41.13. Read for this
section: `read_xc_table`, `assign_rc_defaults`, the block that
applies the options, and the writer of the mesh lines in
`makeinput.py`; `makeinputrc.py`; and `xc_code.dat`. The tracked
`.imago/` directory holds no `makeinputrc.py`. `reference_runs.py`
reaches the functional through `makeinput.py`'s `-xccode` and
needs no change.
