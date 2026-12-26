## 37. Dividing `makeSCFPot`, Step 6: the Steps Leave for Their
## Modules

*Drafted and ruled on 2026-12-26 (37.10). Nothing here is coded;
the level below is PSEUDOCODE 63. Parent: ARCHITECTURE
19, of which this is step 6 of 19.6; 19.4 gives the grouping and
19.12 the names. Line numbers are those of
`src/imago/potentialUpdate.F90` at commit `f3b82b8`. 37.10 lists
what the programmer is asked to rule on, and two of its items
would amend ARCHITECTURE 19.*

### 37.1 What This Step Is

After steps 1 to 5, `makeSCFPot` is a list of sixteen calls
followed by the sixteen routines themselves, written inside it so
that each sees every variable of the others. The file is 3,739
lines. This step takes the routines out, group by group, into
modules of their own. A routine that has left can no longer see
the host's variables: what it needs is handed to it, and what it
produces is handed back, in an argument list that a reader can
check.

It moves code. No arithmetic changes, so the check is again that
every reference run is the same byte for byte.

What a student gains: `potentialUpdate.F90` becomes a file that
can be read in one sitting, each part of the physics has a file
with its name on it, and the call of each part shows what goes in
and what comes out.

### 37.2 What Reading the Code Found

Four things that the division has to deal with and that
ARCHITECTURE 19 did not foresee.

**1. The functionals still written in this file cannot stay.**
Below `makeSCFPot`, lines 3050 to 3702 hold `vonBarthHedin`,
`oldEXCORR`, `pbe96` and `GCOR2`, as routines of
`O_PotentialUpdate`. `evaluateFunctionalOnMesh` calls the first
three. Once that routine is in another module it cannot reach
them: `O_PotentialUpdate` will use the new module, and Fortran
does not allow the new module to use `O_PotentialUpdate` back.
They have to move with it, or before it. Nothing outside this
file calls them. Their proper home is the shared module of
functionals (R38), which is not ready to take them.

**2. `O_Darwin` is tested by a program that has no engine in it.**
`darwinTest` is built from `kinds`, `constants`, `mpi`,
`interfaces` and `darwin.f90` alone. ARCHITECTURE 19.4 says
`O_Darwin` "gains the assembly that is now inside `makeSCFPot`".
The assembly (`makeDarwinPot`) reads the potential types, the
exponents, the level of printing and the main output. Put into
`O_Darwin`, it would bring those modules into the test program,
or would have to be handed all of them piece by piece.

**3. Arrays are allocated by one step for another.** The cutting
of step 1 left allocations where the old single routine had them:

- `makeExchCorrPot` allocates the five arrays of the Darwin
  correction, `projectionMismatch` and `valeRhoSpin`, none of
  which it uses (line 1375 on). `makeDarwinPot` fills the first
  six; `sumTotalEnergy` uses the last.
- `fitValenceCharge` allocates `typesMagneticMoment`, which
  `sumMagneticMoments` fills, and `typeCharges`, which
  `measureConvergence` fills.
- `sumTotalEnergy` releases the three mesh densities and
  `exchCorrOverlap`, which only `makeExchCorrPot` uses.
- `formOutputPot` releases the Darwin arrays and `valeRhoSpin`.

Inside one routine this was harmless. Across modules each of
these is an array that one module must create for another to
fill, which is the kind of hidden dependence the division exists
to remove.

**4. Scalars that cross from step to step.** Found by listing,
for every variable of the host, the steps that name it:

| Set by | Read later by | What |
| --- | --- | --- |
| `fitValenceCharge` | records | `electronDiff` |
| `sumElecStatEnergy` | energy, records | `elecStatEnergy` |
| `sumTotalEnergy` | records, measure | the energies |
| `sumMagneticMoments` | measure, records | the two moments |
| `makeDarwinPot` | energy, output, records | Darwin arrays |
| `measureConvergence` | records, decision | record, verdict |

Everything else in the host's long list of declarations (lines
155 to 322) is work space of a single step: the eighteen `S...`
derivatives of the density, the `current...` and `potType...`
indices, `fitWork`, `traceValues` and the rest. Each goes with
its step and stops being visible to the others.

### 37.3 The Modules

Six new files, each one module, in the order ARCHITECTURE 19.6
gives for leaving:

- **6a.** `O_SCFRecords` (`scfRecords.F90`):
  `writePotentialFile`, `writeIterationRecords`,
  `writeMeasureLine`.
- **6b.** `O_SCFEnergy` (`scfEnergy.F90`): `sumElecStatEnergy`,
  `sumTotalEnergy`.
- **6c.** `O_SCFDarwinPot` (`scfDarwinPot.F90`): `makeDarwinPot`.
- **6d.** `O_SCFElecStatPot` (`scfElecStatPot.F90`):
  `makeElecStatPot`, `fitElecStatPot`.
- **6e.** `O_SCFChargeFit` (`scfChargeFit.F90`):
  `fitValenceCharge`, `divideCharge`, `sumMagneticMoments`.
- **6f.** `O_SCFExchCorrPot` (`scfExchCorrPot.F90`):
  `makeExchCorrPot` with its two helpers; `vonBarthHedin`,
  `oldEXCORR`, `pbe96`, `GCOR2`.

Notes on the list:

- *6a.* ARCHITECTURE 19.12 names one routine, `writeSCFRecords`.
  The two that exist are kept under their names: they write
  different files, and a reader looking for where the potential
  file is written finds it by name (37.10 item 6).
- *6b.* The electrostatic energy goes with the total energy and
  not with the electrostatic potential, so that every number of
  the energy block of the output is formed in one file.
- *6c.* A module of its own, and not `O_Darwin`, for the reason
  of 37.2 item 2 (37.10 item 2).
- *6e.* `sumMagneticMoments` is an integral of the fitted spin
  charge over each type's Gaussians. It belongs with the charges.
- *6f.* The two helpers (`formMeshDensities`,
  `evaluateFunctionalOnMesh`) stay internal routines of
  `makeExchCorrPot`, as they are today, sharing its variables.
  They are called once for every site and share thirty work
  variables; arguments there would add nothing a reader needs.
  The four functional routines move with them unchanged (37.10
  item 3).

**What stays in `potentialUpdate.F90`:** `makeSCFPot`, the list;
and four short steps as internal routines of it: `formOutputPot`
(assembles the output potential from the others' results),
`measureConvergence` (ruled to stay, DESIGN 35.10 item 3),
`decideConvergence` and `releaseUpdateArrays`. About 600 lines.

### 37.4 How a Step Gets Its Data

Two kinds of data, treated differently (37.10 item 1).

**What does not change during the cycle** is taken by each new
module directly from the module that owns it, with a `use ...,
only:` list at the head of the routine, exactly as `makeSCFPot`
takes it today: the settings of `O_Potential` (`spin`, `rel`,
`potDim`, `xcCode`, the exponents, the integrals of the
Gaussians), the potential types and sites, the number of
electrons, the dataset handles of the HDF5 modules, the level of
printing. These are the fixed description of the calculation.
Every routine of the engine reads them this way, and an argument
list that repeated them would bury the handful of quantities that
matter under thirty that never change.

**What this iteration computes** is passed as an argument, with
its direction stated. This is what the argument list is for: it
shows the flow of the physics from step to step. The host's body
would read like this (names of the types in 37.5):

```
fitValenceCharge    (charges, electronDiff)
divideCharge        (charges)
makeElecStatPot     (charges, elecStat)
sumElecStatEnergy   (charges, elecStat, energies)
fitElecStatPot      (elecStat)
makeExchCorrPot     (charges, exchCorr)
makeDarwinPot       (charges, elecStat, exchCorr, darwin)
sumTotalEnergy      (charges, exchCorr, darwin, energies)
formOutputPot                                  [host]
sumMagneticMoments  (charges, typeMoments, cellMoment)
measureConvergence                             [host]
mixPotential        (...)                      [as now]
writePotentialFile  (charges)
writeIterationRecords (energies, darwin, electronDiff,
                       cellMoment, convergence, limits,
                       iterationConverged)
decideConvergence                              [host]
releaseUpdateArrays                            [host]
```

**Three exceptions,** each a quantity that a step changes in
another module, kept as it is today and said in the step's head
comment:

- `potAlphaOverlap` of `O_ElectroStatics`: allocated and read
  from the setup file by `fitValenceCharge`, read by four later
  steps, released by the host.
- `radialWeight`, `exchRhoOp` and `exchCorrOverlap` of
  `O_ExchangeCorrelation`: the mesh of one site, which
  `makeExchCorrPot` fills site by site and `measureConvergence`
  fills again.
- `potRho` and the four traces of `O_ValeCharge`: made by
  `makeValenceRho` before `makeSCFPot` is called, read by the
  charge fit and the energies, released by the host.

**A trap of the language to be kept out of.** An argument of a
derived type that is declared `intent(out)` has every allocatable
member released the moment the routine is entered. `divideCharge`
declared that way would destroy the charges it was handed. Every
argument of one of the types of `O_SCFData` is therefore
`intent(inout)` or `intent(in)`, never `intent(out)`, and the
head comment of `O_SCFData` says so.

### 37.5 Two More Types in `O_SCFData`

The records step reads ten energies. Passed one by one they
would make an argument list no one checks. Two types join the
three of step 5:

```
type scfEnergies
   kinetic, massVelocity, exchCorr, elecStat, total
   darwin, darwinNuclear, darwinCore, darwinValence,
      darwinExchCorr

type scfDarwinPot                ! rel == 1 only
   nuclear      (potDim)         ! the four parts of the
   core         (potDim)         ! correction to the potential
   valence      (potDim)
   exchCorr     (potDim, spin)
   total        (potDim, spin)   ! their sum
   projectionMismatch (numPotTypes, spin)
```

The members of the first are the host's present scalars under
the same words, without the suffix `Energy` that the type's name
now supplies. They are the ten that another step reads. The
share of each energy that belongs to each spin direction is
formed by `sumTotalEnergy` and stays its own work space (found
when the routines were tabulated for PSEUDOCODE 63). Nothing
reads those shares: they are formed and never printed or used.
The statements were carried over as they are in sub-step 6b.
The programmer then ruled that the shares be printed (37.11),
which makes them five more members of `scfEnergies`. The second
type gathers the five Darwin arrays and the check that goes
with them.

`totalEnergy` stays the argument of `makeSCFPot` that the cycle
receives; `energies%total` is copied to it.

### 37.6 Who Allocates, Who Releases

One rule replaces the present mixture: **an array is allocated by
the step that first gives it a value, and released by the step
that last reads it; where the last reader is the host, by the
host's `releaseUpdateArrays`.** Applied to the cases of 37.2
item 3:

- *The Darwin arrays and `projectionMismatch`:* allocated today
  by `makeExchCorrPot`; proposed, by `makeDarwinPot`.
- *`valeRhoSpin`:* allocated today by `makeExchCorrPot` and
  released by `formOutputPot`; proposed, both by
  `sumTotalEnergy`, its only user.
- *`typesMagneticMoment` and `typeCharges`:* allocated today by
  `fitValenceCharge`; proposed, by the host, which releases
  them.
- *The mesh densities and `exchCorrOverlap`:* released today by
  `sumTotalEnergy`; proposed, by `makeExchCorrPot`.
- *`tempOverlap`:* today work space of the whole routine;
  proposed, work space of each of the two fits that use it.

Each of these moves an allocation or a release. None changes a
number. The memory in use at any moment is the same or less
(the mesh densities and `exchCorrOverlap` go sooner).

`tempOverlap` is a copy of the overlap matrix that two fits make
because the solver destroys the matrix it is given. It is `potDim`
squared. Today it is allocated once and kept to the end; as work
space of each fit it is allocated and released twice, and is not
held during the exchange-correlation loop.

### 37.7 Seam Inventory

For each quantity that crosses a module boundary after this step:
where it comes from, who allocates it, who fills it, when.

- **`charges`** (host variable, type `scfCharges`). Members
  allocated and filled by `fitValenceCharge` and `divideCharge`
  (DESIGN 36.5); read by the electrostatics, the energies, the
  mesh, the Darwin step, the moments, the measure, the records;
  released by the host.
- **`elecStat`** (host). Six pieces allocated and filled by
  `makeElecStatPot`, read by `sumElecStatEnergy`, released by
  `fitElecStatPot`, which allocates and fills the two fitted
  members; those are read by `makeDarwinPot` (trace output) and
  `formOutputPot`, and released by the host.
- **`exchCorr`** (host). Allocated and filled by
  `makeExchCorrPot`; read by `makeDarwinPot`, `sumTotalEnergy`,
  `formOutputPot`; released by the host. `exchCorrIntegrals`
  becomes a variable of `makeExchCorrPot` alone.
- **`energies`** (host, new). No allocation. `elecStat` set by
  `sumElecStatEnergy`; the rest by `sumTotalEnergy`; read by the
  records and, for `total`, by the measure.
- **`darwin`** (host, new). Allocated and filled by
  `makeDarwinPot` when `rel == 1`; read by `sumTotalEnergy`
  (the four parts), `formOutputPot` (`total`), the records
  (`projectionMismatch`); released by the host.
- **`electronDiff`** (host scalar). Set by `fitValenceCharge`;
  printed by the records.
- **`typeMoments`, `cellMoment`** (host; today
  `typesMagneticMoment`, `totalMagneticMoment`). Set by
  `sumMagneticMoments` when `spin == 2`; read by the measure and
  the records.
- **`convergence`, `limits`, `iterationConverged`** (host). Set
  by `measureConvergence`; read by the records and by
  `decideConvergence`. The records module therefore uses the two
  types of `O_SCFConvergence`.
- **`usedPot`, `outputPot`, `potChange`** stay inside the host.
- **Files.** Unit 20 (main output) is written by seven steps;
  unit 13 (moments) by `sumMagneticMoments`; units 7, 8 and 14
  by the records. All are open before `makeSCFPot` is called and
  are written in the same order as now, because the order of the
  calls does not change.
- **Stops.** Each step keeps its own `stop` statements with
  their messages.
- **Build order.** `scfData.F90` first, then the six new files
  in any order, then `potentialUpdate.F90`. None of the six uses
  another of the six.
- **MPI.** Not examined, as before: whether `makeSCFPot` runs on
  every process. Nothing here changes which process does what.

The PSEUDOCODE repeats this inventory routine by routine, with
the `use` list and the argument list of each.

### 37.8 What Changes in a Run's Output

Nothing, by the moves of sub-steps 6a to 6f. One addition was
ruled on while the step was under way and is made as a commit of
its own between 6b and 6c: 37.11.

### 37.9 Order and Checks

Six sub-steps, 6a to 6f, each built, checked and committed before
the next, as 5a to 5c were. The two new types of 37.5 and the
allocation changes of 37.6 come in with the sub-step that first
needs each.

Builds are incremental in the trees of step 3, with `FC` set to
each tree's compiler; the baseline is the engine of step 5
(`jobs/claude/makescfpot_step5/bin`, `bin_mpi`). After each
sub-step:

- both builds, with no new warning naming a file of this step;
- the 23 reference runs (nickel oxide is not run, TODO R56):
  the iteration, energy and potential files byte-identical to
  the baseline's, and the main output identical once the lines
  that report times are set aside (it is compared now because
  seven steps write to it and the order of their lines is what
  a wrong move would disturb);
- the SCF HDF5 file of one run with spin and one without.

After 6f: the suite; the stage time on KNbO3; spoiled copies
(an argument handed in the wrong place where two have the same
type; a member of `energies` left unset; an allocation left
out); every line within 80 characters.

No test program is proposed for the new modules. Under 37.4 they
read the fixed description of the calculation from the engine's
modules, so they cannot be driven without the engine. 37.10 item
1 is where that is decided.

### 37.10 For the Programmer's Ruling

*RULED 2026-12-26: all seven as proposed. The fixed data of the
calculation is taken by `use`; the Darwin assembly has a module
of its own; the four functional routines move as they are; the
two types join `O_SCFData`; the allocation rule of 37.6 holds;
the names stand; four steps stay in the host. ARCHITECTURE 19.4,
19.7 and 19.12 are amended for items 2 and 6.*

1. **How a step gets the fixed data** (37.4): by `use` from the
   owning module, as now, with only this iteration's results in
   the argument list. The other course is to pass everything.
   That would let each module be tested alone, as the mixing and
   convergence modules are, at the price of argument lists of
   twenty to forty entries and of unpacking the potential types
   into plain arrays at every call. Proposed: `use` now. A part
   that is later worked on for its own sake (the charge fit, for
   one) can be given a self-contained core then, as the
   convergence module was in two stages.
2. **The Darwin assembly in a module of its own,**
   `O_SCFDarwinPot`, and not in `O_Darwin` as ARCHITECTURE 19.4
   and 19.7 say, so that `darwinTest` stays free of the engine.
   Proposed: yes; 19.4, 19.7 and 19.12 are amended.
3. **The four functional routines** (`vonBarthHedin`,
   `oldEXCORR`, `pbe96`, `GCOR2`) move unchanged into
   `O_SCFExchCorrPot` with the routine that calls them, with a
   note that their home is `O_XCFunctionals` when R38 is taken
   up. The other course is to do that part of R38 first.
   Proposed: move them as they are; R38 is a change of numbers
   for some of them and should not ride on a step whose check
   is byte identity.
4. **Two more types,** `scfEnergies` and `scfDarwinPot` (37.5).
   Proposed: yes.
5. **The allocation rule** of 37.6 and the five moves it makes.
   Proposed: yes.
6. **Names.** The modules of 37.3; `writePotentialFile` and
   `writeIterationRecords` kept in place of one
   `writeSCFRecords`; `sumMagneticMoments` in the charge module;
   the electrostatic energy in the energy module; host variables
   `energies`, `darwin`, `typeMoments`, `cellMoment`. All open
   to change.
7. **Four steps stay in the host** (37.3). Proposed: yes. The
   alternative for `formOutputPot` is the Darwin module or a
   seventh; it is twenty statements and reads the results of
   three others, which is what the host is for.

### 37.11 The Energies of Each Spin Direction Are Printed

*Ruled 2026-12-26: "Go ahead and print the per spin shares of
each energy." Not a move: it adds lines to the main output of a
spin polarized calculation. It is a commit of its own, after 6b.*

**What was found.** `sumTotalEnergy` forms, in a spin polarized
calculation, the share of each energy that belongs to each spin
direction: kinetic, mass-velocity, Darwin, exchange-correlation,
and their sum with the electrostatic energy. Nothing read them.

**What they are.** For the kinetic, mass-velocity and
exchange-correlation energies the two shares are (total +
difference)/2 and (total - difference)/2, and they add up to the
energy of the cell. The other two do not add up, and the output
has to say so:

- *Darwin.* The nuclear, core and valence parts do not depend on
  the spin and are given to each direction in full; only the
  exchange-correlation part is divided.
- *The sum.* The electrostatic energy does not depend on the
  spin and is given to each direction in full.

So the two sums are not "the energy of the spin up electrons"
and "of the spin down electrons". They are what the code has
always formed, printed now under a label that does not claim
more, with one line of explanation above them.

**Where.** With the other energies, in `writeIterationRecords`,
so that an iteration's energies stay in one block. The shares
therefore cross from `O_SCFEnergy` to `O_SCFRecords` and become
members of `scfEnergies`: `kineticSpin`, `massVelocitySpin`,
`darwinSpin`, `exchCorrSpin`, `sumSpin`, each of two numbers
(up, down). They are set and printed only when `spin == 2`.

**What must not be disturbed.** `imago.py` finds the total
energy by looking for the words `TOTAL ENERGY` in a line and
keeps the last such line. The new lines are printed before the
`KINETIC ENERGY` line, and none of them contains those words,
in any case of letters. The `TOTAL ENERGY` line stays the last
of the block. The iteration file and the energy file are not
touched.

**Check.** Data files of the 23 runs byte-identical to the
baseline. Main output: identical for the runs without spin;
for those with spin, identical once the new lines are set
aside, and the new lines agree with the energies of the cell
where they should (kinetic up + down = `KINETIC ENERGY`).

### 37.12 Results

*Coded and checked 2026-12-26 under PSEUDOCODE 63, in seven
commits: 6a the two types and the records, 6b the energies,
the printing of 37.11, 6c the Darwin correction, 6d the
electrostatic potential, 6e the fit of the charge, 6f exchange
and correlation; `jobs/claude/makescfpot_step6/`. The baseline
is the engine of step 5 (`jobs/claude/makescfpot_step5`). The
reference set was 23 runs: nickel oxide is not run (TODO
R56).*

1. *What the file is now.* `potentialUpdate.F90` is 756 lines
   and holds `makeSCFPot` and no other routine: the list of
   sixteen calls and the four internal steps of ruling 7. It
   was 3,739 lines when this step began. Six new files hold
   the rest: `scfRecords.F90`, `scfEnergy.F90`,
   `scfDarwinPot.F90`, `scfElecStatPot.F90`,
   `scfChargeFit.F90`, `scfExchCorrPot.F90`.
2. *The moved text.* After each move the body of every routine
   was compared line by line with the one it replaced. The
   differences were the argument list, the `use` list, the
   declarations, the allocation moves of 37.6, and comments
   that the move had made untrue. No statement was regrouped.
3. *Builds,* after each sub-step: serial and MPI, incremental
   in the trees of step 3. No warning names a file of this
   step. The build of 6f recompiled `imago.F90` and so showed
   that file's old warning (an unused argument of `mtop`).
4. *Reference runs,* after each sub-step: in all 23 (20
   serial, 3 MPI) the iteration file, the energy file and the
   potential file are byte-identical to the baseline's, and
   the main output is identical once the lines that differ
   between any two runs are set aside (PSEUDOCODE 63.11 says
   which). From the printing of 37.11 on, the lines it adds
   were compared with those of the runs made for it: identical
   in all 23 after each of 6c to 6f.
5. *The SCF HDF5 file* compared whole with the baseline's
   (`h5diff`) for KNbO3 and for iron with spin, after each
   sub-step: no difference.
6. *Spoiled copies,* each run on silicon and on iron with spin
   (scalar relativistic Ceperley-Alder). Every one is noticed:
   - `energies%elecStat` not set by `sumElecStatEnergy`: both
     runs stop before the first iteration is finished;
   - `totalEnergy` not copied from `energies%total`: the
     iteration file and the main output of both change (the
     measure of the change of energy reads zero). The energy
     file does not change, because it is written from
     `energies` and not from the argument;
   - the allocation of the Darwin members left out: the iron
     run stops. Silicon is unchanged, which is right: it is
     not relativistic and never enters that block;
   - the six electrostatic pieces released before the fit:
     both runs stop;
   - the moment of the cell not added up by
     `sumMagneticMoments`: iron's iteration file and main
     output change (the moment prints as zero). Silicon has no
     spin and is unchanged.
   The copies were compiled to objects of their own and linked
   to engines of their own; the kept tree was not touched.
7. *The suite.* 2088 passed, 1 xfailed, 1 failed (the
   Lennard-Jones test of `test_element_data.py`, as before).
8. *Stage time,* "Make SCF Potential", KNbO3, five alternating
   runs: step 5 engine 1.22 s in all five; step 6 engine 1.24,
   1.24, 1.24, 1.24, 1.23 s. The step 6 engine is slower by
   about 0.02 s in this stage (under 2 per cent of the stage,
   about a quarter of a per cent of the run). The cause was
   not looked for; the likely one is that calls which were
   inside one routine now cross module boundaries.
9. *Line length.* No line of the files of this step is longer
   than 80 characters. (`scfMixing.F90`, from step 3, has one
   of 81 at line 1303.)
10. *Where the work departs from what was first written.*
    - The shares of the energies for each spin direction were
      first designed as members of `scfEnergies`, then found
      to be read by no step and made local, then ruled to be
      printed and made members after all (37.5, 37.11).
    - The filter for comparing the main output had to set
      aside more lines than PSEUDOCODE 63.11 first listed (the
      stage timing blocks and the k-point deal lines); 63.11
      was corrected before the comparison was relied on.
    - The functions `g1` and `g2`, which `oldEXCORR` calls,
      moved with it to `O_SCFExchCorrPot`. PSEUDOCODE 63.8
      gave the line range that holds them but named only four
      routines; it now names all six.
11. *What the checks do not reach.* The file of the magnetic
    moment of each type (Fortran unit 13) is not kept in a run
    directory and so was not compared; the moments themselves
    are covered by the main output and the iteration file. As
    in step 5, no run holds a +U term (ARCHITECTURE 19.14).
12. *The order of the two columns.* In the iron run the
    kinetic energy printed for spin up (22.52) is smaller than
    that for spin down (23.18). That agrees with the moment of
    the cell at the same iteration, which is negative (-0.077):
    the run holds more spin down electrons than spin up, and
    the direction with more electrons has the larger kinetic
    energy. So the columns are in the order their label says.
