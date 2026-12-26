## 35. Dividing `makeSCFPot`, Step 4: the Convergence Module

*Drafted and ruled on 2026-12-26. Stage A is coded and checked
(PSEUDOCODE 60) and so is stage B (PSEUDOCODE 61); the
results of both are in 35.9. Parent: ARCHITECTURE
19, of which this is step 4 of 19.6; 19.12 gives the names and
19.13 the ruling that four measures are reported and that a
setting of the input says which must pass. Line numbers are those
of `src/imago/potentialUpdate.F90` at commit `5e5220c`. 35.10
lists what the programmer is asked to rule on.*

### 35.1 What This Step Is, and Why It Is Two Stages

Today the cycle has one measure of self-consistency, the change
of the potential on the meshes, formed by the internal routine
`measureConvergence` (lines 2130-2223) and compared with one
limit by `decideConvergence` (2518-2547). Step 4 does two
different things to this:

- **Stage A, a move.** The arithmetic of the measure and the
  decision leave `makeSCFPot` for a module, `O_SCFConvergence`
  (`src/imago/scfConvergence.F90`). Nothing a run produces may
  change, and the check is the one of steps 1 to 3: all
  twenty-four reference runs the same byte for byte.
- **Stage B, new behaviour.** Three further measures are formed
  and printed (total energy, density, spin), and the input gains
  the limits that say which of the four must pass. This changes
  files: the iteration file gains columns and `imago.dat` gains
  entries. It reaches into `makeinput.py` and `imago.py`.

They are proposed as two stages because they are checked in
different ways. A move is proved by byte-identity. New columns
cannot be, and if the two were done together, the one check
that has caught every slip so far would be given up for the
whole step. Each stage gets its own PSEUDOCODE section and its
own commit (35.10 item 1).

### 35.2 The Four Measures

Each is a single number for an iteration, zero at
self-consistency. "Previous" means the iteration before in the
same run.

1. **Potential** (today's, unchanged). The output potential less
   the used potential, evaluated on each potential site's mesh;
   its weighted root-mean-square over the mesh; the largest such
   value over all sites and both spins. In Hartree.
2. **Total energy.** The absolute value of the total energy less
   the previous iteration's. In Hartree, for the cell.
3. **Density.** For each potential type, the charge that the
   fitted valence density puts on one site of the type is the
   sum over the type's terms of (coefficient) times (integral
   of the Gaussian): the same sum that `sumMagneticMoments`
   forms for the spin difference. The measure is the largest
   change of that charge from the previous iteration, over the
   types. In electrons, as 19.13 asks.
4. **Spin** (spin-polarized runs only; two numbers). The change
   of the magnetic moment of the cell, and the largest change of
   the moment of one site of a type, both from the previous
   iteration. In electrons (Bohr magnetons).

*What measure 3 cannot see.* A change that moves charge about
within one site's Gaussians without changing the site's total
is invisible to it. The measure that sees it is the density
change put on the meshes exactly as the potential change is
(one more product for each site in a loop that is already
there, no further read of the file): the fitted valence
density less the previous iteration's, its weighted
root-mean-square over each site's mesh, the largest over the
sites. Its unit is electrons per cubic Bohr, not electrons.
*Ruled 2026-12-26: both are reported, and the density limit of
35.3 applies to the mesh measure,* since a limit on a measure
with a known blind spot invites a false "converged". The record
therefore holds six numbers.

*The first iteration* has no previous one. Measures 2 to 4 are
then written as -1 (a value no real measure can have, since
each is an absolute value) and a measure that is -1 never
passes. A run continued from a potential file starts a new
count, so its first iteration is treated the same way.

### 35.3 The Setting of the Input

Proposed: one limit for each measure, and **a limit of zero
means "reported, not required"**. The cycle stops when every
measure whose limit is above zero is below its limit.

| Entry of `imago.dat` | Limit of | Default |
| --- | --- | --- |
| `CONVERGENCE_TEST` (exists) | potential | as today |
| `CONVERGENCE_TEST__ENERGY` | total energy | 0 |
| `CONVERGENCE_TEST__DENSITY` | density | 0 |
| `CONVERGENCE_TEST__SPIN` | both spin numbers | 0 |

With the defaults the cycle stops exactly when it does today.
No separate entry names "which measures": a limit already says
it, and a second entry that could disagree with the limits
would be one more thing to get wrong.

If every limit is zero the engine stops with a message: a cycle
with nothing required would end at its first iteration.

### 35.4 The Module

```
module O_SCFConvergence        (uses O_Kinds only)

   type convergenceRecord
      potentialChange, energyChange, densityChange,
      siteChargeChange, momentChange,
      typeMomentChange                        (reals)
   type convergenceLimits
      potential, energy, density, spin        (reals)

   startMeasure (valenceRho)
   addSiteToMeasure (meshOperator, meshWeights, numMeshPoints,
                     potChange)
   finishMeasure (totalEnergy, typeCharges, record,
                  typeMoments, cellMoment)
   isConverged (record, limits)  ->  logical
   cleanUpSCFConvergence ()
```

*Amended 2026-12-26 with PSEUDOCODE 61.3.* `startMeasure` takes
the coefficients of the valence charge, which the mesh measure
of the density (ruling 2) needs. `finishMeasure` is handed the
cell's moment, where the first sketch had it formed again from
the types' moments and their multiplicities: the host already
has that number, and a second sum of it could differ from the
printed one in the last digit. The two arguments of spin are
given only in a spin-polarized run. In stage A `startMeasure`
has no argument and `finishMeasure` only the record.

Like the mixing module it knows no physics and reads no file,
so it can be tested by a program that hands it numbers. It
keeps, as module data, the previous iteration's total energy,
valence coefficients, type charges and moments.

**Why the host keeps the loop over sites.** The potential
measure needs each site's mesh, and the mesh is read from the
setup file inside a loop over sites that also skips sites of
negligible covalent radius (lines 2177-2213). Reading a file
and knowing what a potential site is are the engine's
business. So the host's step 10 stays as that loop: it reads a
site's mesh and hands it, with `potChange`, to
`addSiteToMeasure`, which does the arithmetic of lines
2200-2211 and keeps the running largest value. The alternative,
the module doing the reads itself, would make it use five
engine modules and need a setup file to be tested.

**The second read of the meshes stays** (the question 19.6
item 4 left for DESIGN). The measure cannot be taken inside the
loop of `makeExchCorrPot`, where the meshes are first read:
`potChange` needs the fitted exchange-correlation potential,
and that fit is a single solve over all sites *after* that
loop has ended (verified at `5e5220c`: the loop ends at line 86
of the routine and the solve is at line 98). Avoiding the
second read would mean keeping every site's mesh operator in
memory between the two, which is `potDim` x `maxNumRayPoints`
numbers for each site: the same size as the file's dataset.
Not proposed.

**Names.** 19.12 gives `measureConvergence` as the module's
routine. With the loop left in the host, the host's step keeps
that name and the module's routines are named for what each
does. 35.10 item 3.

### 35.5 Seam Inventory

Where each quantity comes from, who allocates it, who fills
it, and when.

- `potChange (potDim,spin)`: host; allocated and filled by
  `formOutputPot` (step 9); released by `measureConvergence`.
- `exchRhoOp`, `radialWeight`: `O_ExchangeCorrelation`;
  allocated by `makeExchCorrPot` (step 6); refilled for each
  site by the reads in `measureConvergence`; released there.
- `numRayPoints`, the dataset handles `numPoints_did`,
  `radialWeight_did`, `exchRhoOp_did`: host variable and
  `O_SCFExchCorrHDF5`; unchanged.
- `potSites`, `potTypes(:)%covalentRadius`, `smallThresh`:
  `O_PotSites`, `O_PotTypes`, `O_Constants`; the skip of a site
  stays in the host.
- `testableDelta`: host; set by `measureConvergence`, read by
  `writeIterationRecords` (the fourth column of the iteration
  file) and `decideConvergence`. In stage A it is the record's
  `potentialChange`.
- `totalEnergy`: host; set by `sumTotalEnergy` (step 8), before
  step 10.
- `generalRho(:,2)` (valence) and `(:,8)` (spin difference):
  host; filled by `fitValenceCharge` and `divideCharge` (steps
  1, 2); released by `releaseUpdateArrays`.
- `intgConsts`, `potTypes(:)%numAlphas`, `%cumulAlphaSum`,
  `%multiplicity`: `O_Potential`, `O_PotTypes`; fixed for the
  run.
- `typesMagneticMoment`, `totalMagneticMoment`: host; **set by
  `sumMagneticMoments`, step 13, after step 10.** The spin
  measure needs them, so either step 13 moves before step 10 or
  the record is completed after step 13. The first is proposed:
  step 13 reads only `generalRho`, which is ready from step 2,
  and writes one line to the main output and the moments file,
  so moving it changes the *order of lines in the main output*
  and nothing else. That is a stage B change (35.7).
- `convgTest`, `converged`, `currIteration`: `O_Potential`
  (`potential.f90` lines 96-98, set at 387 and 412 from
  `cTest`, which `input.f90` reads at line 457). The main
  program reads `converged` after `makeSCFPot` returns
  (`imago.F90` line 713); `valeCharge.F90` reads it too (lines
  509, 1014). The host goes on setting `converged` and
  advancing `currIteration`; the module only answers yes or no.
- The iteration file, unit 7: header written by `imago.F90`
  line 660; one line for each iteration by
  `writeIterationRecords`.
- **`imago.py` decides convergence a second time, by itself**
  (`_harvest_result`): it reads the last row of the iteration
  file and calls the run converged if column 4 is below
  `CONVERGENCE_TEST` read from `imago.dat`. With any limit but
  the potential's in force this would disagree with the engine.
  35.6.
- `makeinput.py` writes `CONVERGENCE_TEST` from
  `settings.converg_main` (default 0.0001 in `makeinputrc.py`;
  option `-converg`).
- The single number `scf_threshold` travels on from `imago.py`
  into the guidance database, the curation manifests,
  `basis_gen.py` and `build_initial_potentials.py`. None of
  them is touched: with default limits it remains the whole
  truth. A run made with other limits in force is recorded
  there with the potential limit only; 35.10 item 5.
- `cleanUpSCFConvergence`: called from `cleanUpSCF` in
  `imago.F90`, beside `cleanUpSCFMixing`.
- CMake: `../scfConvergence.F90` before
  `../potentialUpdate.F90` in the two engine lists; the test
  program in `auxiliary/CMakeLists.txt`.

Not examined, as before: whether `makeSCFPot` runs on every MPI
process or only the first. Nothing here changes that.

### 35.6 The Files (Stage B)

**The iteration file.** Six columns are added *after* the
present eight, so that every present column keeps its place
(`imago.py` reads columns 1, 4, 5, 6, 7, 8 by position and
already allows for rows of differing length):

| Column | Holds |
| --- | --- |
| 9 | energy change |
| 10 | density change on the meshes |
| 11 | largest change of a site's charge |
| 12 | moment change of the cell (0 without spin) |
| 13 | largest moment change of a type (0 without spin) |
| 14 | 1 if the engine judged this iteration converged, else 0 |

Column 14 is the engine's own verdict. `imago.py` takes no part
in the cycle; when the engine has returned it reads the last
row of this file once, to label the finished run as converged
or as stopped at the iteration limit, and it makes that label
by comparing column 4 with `CONVERGENCE_TEST`. With another
limit required, that comparison could call a run converged
that the engine did not. So `imago.py` takes the label from
column 14 when the row has it and falls back to its present
comparison for an older file; it needs no knowledge of the
limits.

**The main output** gains one labelled line for each measure in
each iteration, with its limit and the word "required" or
"reported".

**`imago.dat`** gains the three entries of 35.3 after
`CONVERGENCE_TEST`. The engine's reader takes entries in a
fixed order and checks each label, so an `imago.dat` written
before this change will not be read by an engine built after
it. `makeinput.py` writes the new entries (defaults 0), with
options to set them. 35.10 item 4.

### 35.7 What Changes in a Run's Output, Stage by Stage

- *Stage A:* nothing.
- *Stage B, default limits:* the first eight columns of the
  iteration file, the energy file and the potential file are as
  before. The iteration file has six more columns; the main
  output has the new lines, and in a spin-polarized run its
  "Total magnetic moment" line comes earlier in each
  iteration's block.

### 35.8 The Test Program

`src/imago/auxiliary/scfConvergenceTest.f90`, judged by
`src/tests/test_scf_convergence.py`, on the pattern of the
mixing test: the program reads cases from standard input, calls
the module and prints; the Python supplies the numbers and
judges. Cases:

1. The potential measure of one site against the formula worked
   in Python; of several sites, the largest; of two spins, the
   largest.
2. Mesh points beyond `numMeshPoints` are not counted.
3. The first iteration gives -1 for measures 2 to 4.
4. Energy, charge and moment changes against Python over a
   sequence of iterations.
5. `isConverged`: a zero limit is not required; every positive
   limit must be met; a measure of -1 never passes; the
   boundary (a measure equal to its limit does not pass, as
   today's `<`).
6. Clean-up, then a new sequence starts as a first iteration.

Each test is shown to fail on a module spoiled in the way it
guards against, as in step 3.

### 35.9 Checks

Builds are incremental, in the trees of step 3
(`jobs/claude/makescfpot_step3/cmake_build`,
`cmake_build_mpi`), with the step 3 executables copied out
first as the baseline; no new tree is configured.

*Stage A:* the tests of the potential measure and the decision;
builds without new warnings naming the two files; all
twenty-four reference runs byte-identical in the three files;
the suite; the stage time.

*Stage A, results (2026-12-26;
`jobs/claude/makescfpot_step4/`).*

1. *Tests.* `test_scf_convergence.py`: 10 of 10 pass. Seven
   spoiled copies of the module each make at least one fail:
   the weights left out of the sum of squares (9 fail); no
   square root (9); the last site kept and not the largest
   (3); all points held counted in the sum of weights (1);
   `<` made `<=` (1); `startMeasure` doing nothing (1); the
   first channel only (2).
2. *Builds.* Serial and MPI, incremental in the trees of step
   3. Serial: 128 warnings as in step 3, none naming
   `potentialUpdate.F90` or `scfConvergence.F90`. MPI: only
   the two files recompiled, no warning.
3. *Reference runs.* Twenty serial and three MPI runs are
   byte-identical to the reference in the iteration, energy
   and potential files. **The twenty-fourth, spin-polarized
   nickel oxide, was not repeated:** the programmer had it
   stopped and ruled that it is not used again until its
   failure to converge is understood (TODO R56). Stage A is
   therefore not checked on a run with separate spin channels
   that takes all 50 iterations; the four iron runs are
   spin-polarized and do agree.
4. *The suite.* 2056 passed, 1 xfailed, 1 failed (the
   Lennard-Jones test of `test_element_data.py`, as before).
5. *Stage time,* "Make SCF Potential", KNbO3, five alternating
   runs: step 3 engine 1.15, 1.14, 1.14, 1.15, 1.14 s; step 4
   engine 1.16, 1.15, 1.15, 1.14, 1.15 s. No difference that
   the measurement can see.
6. *A mistake in the checking, kept here because it will
   recur.* The first serial build gave seven runs that
   differed from the reference in the last digit. The cause
   was not the code: the top `CMakeLists.txt` takes the
   compiler from the environment's `FC` each time a tree is
   reconfigured, an edit to any `CMakeLists.txt` causes a
   reconfigure, and `FC` was the MPI compiler, so the whole
   serial engine had been recompiled with the other
   toolchain. With `FC` set to the tree's own compiler the
   runs agree. Those runs are kept in `runs_wrong_compiler/`.
   It shows that the two toolchains do not give the same last
   digit, which is why MPI runs are compared only with MPI.

*Stage B:* all tests of 35.8; builds; for all twenty-four
reference runs with default limits, the energy and potential
files byte-identical and the first eight columns of the
iteration file identical; column 14 agrees with the old verdict
in every run; one run each with an energy limit, a density
limit and a spin limit in force, showing that the cycle goes on
past the potential's passing until the added limit is met; the
suite, with `imago.py`'s tests extended for column 14 and for
an older file.

*Stage B, results (2026-12-26;
`jobs/claude/makescfpot_step4b/`).* The reference set was 23
runs: nickel oxide is not run (TODO R56).

1. *Tests.* `test_scf_convergence.py`: 26 of 26 pass (the ten
   of stage A and sixteen new). Eleven spoiled copies of the
   module each make at least one fail: the energy change
   without its absolute value (5 fail); the previous valence
   charge not replaced (1); the density formed from the
   potential's change (2); the weights left out of the density
   (2); the last type taken and not the largest (2); the spin
   limit applied to the cell's moment only (1); a zero limit
   treated as required (5); a measure that was not made
   allowed to pass (1); the clean-up doing nothing (2); the
   previous energy not replaced (1); the density's largest
   value carried over from the iteration before (1).
   `test_makeinput_convergence.py` (new, 13) and three new
   tests in `test_imago_api.py` pass.
2. *Builds.* Serial and MPI, incremental in the trees of step
   3, each about a minute and three quarters, the Gaussian
   integrals not recompiled. No warning names
   `potentialUpdate.F90`, `scfConvergence.F90`, `potential.f90`
   or `input.f90`.
3. *Reference runs, default limits.* In all 23 (20 serial, 3
   MPI) the energy file and the potential file are
   byte-identical to the reference, the first eight columns of
   every row of the iteration file are identical, the
   `TOTAL ENERGY:` lines of the main output are identical, and
   column 14 is 1 in exactly the rows where column 4 is below
   the limit.
4. *An added limit in force.*
   - Silicon, energy limit 1e-6. Before, the run stopped at
     iteration 3 (potential 6.8e-6, energy change 1.6e-5). Now
     it goes on and stops at iteration 4 (5.2e-6, 3.1e-8).
   - KNbO3, density limit 5e-6. Before, it stopped at
     iteration 14 (density change 1.0e-5). Now it stops at 15
     (4.8e-7).
   - Iron, with the potential's limit set to zero and a spin
     limit of 1e-3 alone required. The run stops at iteration
     7, the first in which both changes of moment are below
     the limit, with column 4 at 1.2e-2; `imago.py` reports it
     converged, which it could only do from column 14.
   - Iron with a spin limit of 2e-16 added to the potential's
     limit: the run goes on past iteration 32, never meets
     both, ends at the iteration limit, and `imago.py` reports
     it not converged. (A limit at the level of rounding; it
     was a poor choice for showing a stop and is kept because
     of what it showed, item 7.)
5. *Refusals.* Every limit zero: the engine stops with "Every
   convergence limit of imago.dat is zero: set one above 0."
   A negative limit: "A convergence limit of imago.dat is
   negative." An `imago.dat` without the new entries:
   "CONVERGENCE_TEST__ENERGY label not found."
6. *The deck.* A silicon deck written by the new
   `makeinput.py` is identical to the reference deck with the
   three entries inserted, and its run gives the same three
   files. The three options each set their entry. That the
   entries are written in the engine's order is checked this
   way and not by a unit test: writing `imago.dat` needs a
   complete build.
7. *What the new columns showed at once.*
   - Passing the potential's limit does not mean that the
     energy has settled: silicon's energy change in its
     converged iteration (1.6e-5) is larger than in the one
     before (4.4e-6).
   - The largest change of a site's charge is rounding (1e-15)
     in every cell with one potential type (silicon, iron,
     gold): the fit holds the total charge to the number of
     electrons, so one type's charge cannot change. The mesh
     measure is the one that says anything there, as ruling 2
     foresaw.
   - Iron's magnetic moment does not settle. It moves in whole
     steps of 0.00548697 between iterations, changes sign, and
     in most iterations either does not move at all (1e-16) or
     moves by several steps. Carried on past the iteration
     where it had passed, the iron run does not stay converged:
     the potential's measure climbs back from 7.7e-5 to 2.5e-3.
     Not examined further here; it belongs with R54 and R56.
8. *The suite.* 2088 passed, 1 xfailed, 1 failed (the
   Lennard-Jones test of `test_element_data.py`, as before).
9. *Stage time,* "Make SCF Potential", KNbO3, five alternating
   runs: stage A engine 1.21, 1.23, 1.21, 1.20, 1.21 s; stage B
   engine 1.24, 1.23, 1.23, 1.23, 1.22 s. About 0.02 s more,
   which is the density's product on each mesh.
10. *Where the code departs from PSEUDOCODE 61,* both small:
    the message for limits that are all zero is shorter than
    the one written there; and one more internal routine,
    `writeMeasureLine`, prints each line of the main output.

### 35.10 For the Programmer's Ruling

*RULED 2026-12-26: all eight as proposed. Item 2 is written
into 35.2, 35.4 and 35.6 (six numbers, the limit on the mesh
measure). Item 3 amends ARCHITECTURE 19.12. Item 5 is TODO R55.
He asked what `imago.py` has to do with convergence; 35.6 now
says it plainly: it labels a finished run, and does not take
part in the cycle.*

1. **Two stages,** A (the move, byte-identical) then B (the new
   measures, columns and limits), each with its own PSEUDOCODE
   section and commit. *Proposed: yes.*
2. **The density measure:** the largest change of a site's
   fitted charge, in electrons (35.2 item 3), which cannot see
   charge rearranged within a site; or the change on the
   meshes, in electrons per cubic Bohr, which can; or both
   reported, with the limit applying to one. *Proposed: both
   reported, the limit on the mesh measure, since a limit on a
   measure with a known blind spot invites a false "converged".
   That would make it six numbers, not five, and one more
   column.*
3. **Names.** The host's step stays `measureConvergence`; the
   module's routines are `startMeasure`, `addSiteToMeasure`,
   `finishMeasure`, `isConverged`, `cleanUpSCFConvergence`.
   *Proposed: yes; 19.12 is amended.*
4. **`imago.dat` gains three entries, and decks written before
   will not run with the new engine** until `makeinput` is run
   again. The alternative is a reader that accepts their
   absence, which the engine's input reader does not do for any
   entry today. *Proposed: add the entries plainly, as every
   earlier addition to the file has been made; say so in the
   commit.*
5. **The guidance database and the manifests keep recording one
   threshold.** *Proposed: leave them; no campaign uses the new
   limits yet. A TODO item records that a run with other limits
   in force is under-described there.*
6. **The limit of zero as "not required",** and no separate
   entry naming the measures (35.3). *Proposed: yes.*
7. **The first iteration never passes on measures 2 to 4,**
   written as -1. *Proposed: yes.*
8. **`sumMagneticMoments` moves before `measureConvergence`**
   in stage B, changing where one line falls in the main
   output. *Proposed: yes.*
