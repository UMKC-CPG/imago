## 19. Dividing `makeSCFPot`

*A first draft, written 2026-12-25 at the programmer's request, to
begin the planning of TODO R43. Nothing here is decided and nothing
is coded. It is a proposal to be argued with: 19.9 lists what the
programmer has to rule on before any DESIGN is written. It rests on
one reading of `potentialUpdate.F90` made that day, of which 19.10
says how thorough each part was.*

*Serves VISION's purpose ("an academic code used for research and
student training") and the principle that the source is where
students learn the method: a routine nobody can hold in mind
teaches nothing.*

### 19.1 The Problem

`makeSCFPot` is the routine the self-consistent cycle calls once in
each iteration, after the valence density has been formed
(`imago.F90`: `makeValenceRho`, then `makeSCFPot(totalEnergy)`). It
turns that density into the potential for the next iteration and
into the total energy, and decides whether the cycle has converged.

It is one routine of 2,214 lines with about 190 lines of
declarations. Three things make it hard to read, apart from its
length:

- **Ten jobs share one set of local variables.** A reader cannot
  tell which of the 80 or so locals belong to the job in front of
  them. `generalRho(:,1)` to `(:,8)` are eight different charge
  densities known by their column number.
- **The jobs are of different kinds.** Physics (the electrostatic
  energy), numerical method (the mixing of potentials), bookkeeping
  of files (HDF5 reads, four output files) and the decision to stop
  are interleaved in one flow.
- **Work in progress is stored in the flow.** About 250 lines inside
  the routine are commented-out calls and writes from the attempt
  to improve the mixing, and four routines of about 800 lines behind
  it are held out of compilation by `#if 0` on purpose (BUG-008).

The consequence the programmer named: the method by which the cycle
is brought to convergence cannot be studied or changed on its own.
It is welded to the arrays and the files of everything before it.

### 19.2 What the Routine Does Today

Ten parts, in order, with the lines each occupies on 2026-12-25
(after PSEUDOCODE 55):

1. **The charge fit** (lines 249-439, about 190). Fit the valence
   density to the potential's Gaussians, scale it to the electron
   count, kick the spins apart on the first iteration, read the
   core density, store the coefficients.
2. **The division of the charge** (441-558, about 120): for each
   type, a neutral part, a residual and the nuclear charge.
3. **The electrostatic potentials** (560-711, about 150): read six
   operators and apply each to a charge.
4. **The electrostatic energy** and the fit of the electrostatic
   potential (713-879, about 170).
5. **Exchange and correlation** (881-1310, about 430): for each
   site read its mesh, form the densities at the points, evaluate
   the functional, add up the right-hand sides; then one fit.
6. **The Darwin correction** to the potential, for a scalar
   relativistic calculation (1312-1459, about 150).
7. **The energies** and the total energy (1461-1621, about 160).
8. **Convergence** (1630-1835, about 200): the potential that came
   out against the one that went in, measured on the meshes.
9. **Mixing** (1837-2034, about 200): the potential for the next
   iteration, by Anderson's method.
10. **Output** (2037-2267, about 230): the potential file, the +U
    terms, magnetic moments, the iteration records, the flag that
    ends the cycle; release of memory.

Part 8 reads from the HDF5 file, for every site, the same mesh and
the same operator that part 5 read a moment before.

The routine contains no parallel code of its own: there is no MPI
call and no preprocessor branch inside it.

### 19.3 What the Division Is For

In the order the programmer gave them:

1. **A student can read it.** The top routine fits on two screens
   and reads as the list of 19.2. Each part is a routine with a
   comment that says what goes in, what comes out and what physics
   it is, and no part needs another part's locals.
2. **The method of convergence can be worked on alone.** Mixing is
   a function of numbers: the potentials used and produced in this
   and earlier iterations go in, the next potential comes out. As
   such it can be driven by a test program with no crystal, as the
   functionals and the Darwin term already are, and a second method
   can be put beside the first and compared.
3. **Each part can be tested.** Today the only test of any of this
   is a whole calculation.

### 19.4 The Proposed Shape

**`makeSCFPot` stays, as the routine the cycle calls, and becomes
the list.** Its argument and its place in `imago.F90` do not change.
Its body becomes about ten calls.

**The parts become routines along the lines of 19.2,** grouped into
modules by kind, not all left in one file:

- `O_PotentialUpdate` (stays): `makeSCFPot`, the list.
- *Charge fitting* (parts 1 and 2): the fit of the valence density
  and the division into neutral, residual and nuclear.
- *Electrostatics of the cycle* (parts 3 and 4): the six
  potentials, the electrostatic energy, the fit.
- *Exchange and correlation on the mesh* (part 5): the loop over
  sites and points, the call of the functional, the fit.
- *The Darwin assembly* (part 6), in a module of its own beside
  `O_Darwin` (amended 2026-12-26; 19.12 says why). As first
  written: `O_Darwin` gains the assembly that is now
  inside `makeSCFPot`.
- *Total energy* (part 7): the sums.
- *Convergence* (part 8): the measure, and the decision.
- *Potential mixing* (part 9): Anderson's method; later, others.
- *The cycle's records* (part 10): the potential file and the
  iteration files.

Whether these are eight files or fewer is question 1 of 19.9.

**What passes between the parts is named.** The eight columns of
`generalRho` become eight named arrays in one derived type (total,
valence, core, neutral, residual by term, residual by type,
nuclear, spin difference), and the six columns of `elecStatPot`
likewise. A part receives the type and says in its comment which
members it reads and which it sets. This is the change that does
most for a reader, and it is also the one that touches the most
lines; 19.6 puts it in a step of its own.

**The functional is chosen in one place.** The chain of tests on
`xcCode` in part 5 becomes one call to a routine of
`O_XCFunctionals` that takes the functional, which is what
ARCHITECTURE 18.5 has waited for and what lets `atomRSCF` drop its
own chooser (18.8). That needs von Barth-Hedin and `pbe` in the
module first (R38, R44), so it is a late step and not a condition
of the rest.

**Mixing has an interface that knows no physics.** In: the
potential coefficients used in this iteration and the ones that
came out of it, the history of both, the iteration number and the
method's parameters (`feedbackLevel`, `relaxFactor`). Out: the
coefficients for the next iteration and the updated history. It
does not read `O_Potential`, open a file or know what a potential
type is. The history, which today is module data of
`O_PotentialUpdate` (`xl0` to `yl2`), belongs to this module.

**Convergence is measured by a routine that returns numbers,** and
the decision to stop is taken from those numbers in one visible
place. A second measure (the change of the total energy, of the
density) then costs one routine and no surgery.

### 19.5 What Stays the Same

- Every number the engine computes. The division moves code; it
  does not change arithmetic. 19.6 says how that is held.
- The HDF5 files, the four text files, and their formats.
- The order of the parts. Some of it is forced: the Darwin
  correction needs the fitted exchange-correlation potential; the
  total energy needs everything before it; `potRho` must outlive
  the density fit because the Darwin energy reads it.
- The inactive mixing routines. They are kept on purpose (BUG-008).
  They move with part 9 into the mixing module, still out of
  compilation, where the work they belong to will be resumed.

### 19.6 The Order of Work

Each step leaves a working engine, and is small enough to review.

0. **A reference before anything moves.** A set of short
   calculations that between them enter every branch of the
   routine: with and without spin polarization, with and without
   the scalar relativistic terms, a gradient functional, a +U
   term, a metal, a molecule in a box. Their output files are
   kept. After each later step the same runs must reproduce them,
   to the last printed figure where the step only moves code. The
   runs are chosen and costed first. No step is taken without
   this.
   *Made 2026-12-25 from commit `3a225fe`, under
   `jobs/claude/scf_reference/`; 19.14 says what it holds and
   what it does not reach.*
1. **Parts become internal routines,** in the same file, with the
   shared variables still shared (Fortran's `contains` inside
   `makeSCFPot`). Nothing but the cutting. This alone gives the
   two-screen list of 19.3.
   *Done 2026-12-25 (DESIGN 32, PSEUDOCODE 57): sixteen steps,
   every reference run reproduced byte for byte.*
2. **The dead text is sorted,** with the programmer: each
   commented-out block is either moved with its part, moved to the
   mixing module's inactive section, or removed on his word.
   Nothing is deleted without it.
   *Done 2026-12-25 (DESIGN 33, PSEUDOCODE 58): the routine is
   280 lines shorter, and what is kept stands in one section.*
3. **Mixing leaves first,** to its own module with the interface
   of 19.4 and a test program. It is the part with the cleanest
   boundary and the one wanted for the work on convergence.
   *Done 2026-12-26 (DESIGN 34, PSEUDOCODE 59): the module is
   `O_SCFMixing` in `scfMixing.F90`, with the inactive general
   forms of the method and a test program; `potentialUpdate.F90`
   is 1,033 lines shorter.*
4. **The convergence measure leaves,** and the second read of the
   meshes in part 8 is looked at: whether the measure can be taken
   inside the loop of part 5 is a question for DESIGN.
   *Stage A done 2026-12-26 (DESIGN 35, PSEUDOCODE 60): the
   arithmetic of the measure and the decision are in
   `O_SCFConvergence` in `scfConvergence.F90`, with a test
   program; nothing a run produces changed. The second read
   stays, for the reason in DESIGN 35.4. Stage B done the same
   day (PSEUDOCODE 61): five more measures are reported in
   every iteration, `imago.dat` has a limit for the energy, the
   density and the spin beside the potential's (zero meaning
   reported, not required), and the iteration file ends with
   the engine's own verdict. An `imago.dat` written before
   this is refused; `makeinput` must be run again.*
5. **The named type replaces the numbered columns,** one array at
   a time.
   *Done 2026-12-26 (DESIGN 36, PSEUDOCODE 62): three types in
   the module `O_SCFData` (`scfData.F90`) name the charges, the
   pieces of the electrostatic potential, and the
   exchange-correlation potential and energies, the last of
   which 19.4 had not listed. Each fit has a work matrix of its
   own, so that no named array holds anything but what its name
   says. Every reference run reproduced byte for byte.*
6. **The remaining parts leave** for their modules, each with its
   arguments written out, in the order output, energies, Darwin
   assembly, electrostatics, charge fitting, exchange and
   correlation.
   *Done 2026-12-26 (DESIGN 37, PSEUDOCODE 63): six modules
   (`O_SCFRecords`, `O_SCFEnergy`, `O_SCFDarwinPot`,
   `O_SCFElecStatPot`, `O_SCFChargeFit`, `O_SCFExchCorrPot`)
   hold twelve of the sixteen steps, each called with its
   arguments. `potentialUpdate.F90` is 756 lines and holds
   `makeSCFPot` alone: the list of calls and the four steps
   that assemble, compare and release. Every reference run
   reproduced byte for byte. One thing a run prints was added
   on the programmer's ruling: the energies of each spin
   direction (DESIGN 37.11).*
7. **The one call of the functional** (19.4), when R38 allows.
   *Ruled 2026-12-27 (18.9): that is when `pbe` has moved, and
   `pbe96` is repaired now so that it can. von Barth-Hedin
   moves first (DESIGN 38), then `pbe96` is repaired (R44) and
   moved.* *Both done by 2026-12-29 (DESIGN 38.10, 39.10): this
   step waits on nothing but its own DESIGN and PSEUDOCODE.*
   *Done 2026-12-30 (DESIGN 40, PSEUDOCODE 67; results in DESIGN
   40.14). The engine's step for exchange and correlation makes
   one call of `evaluateFunctional` of `O_XCFunctionals` for
   each mesh and names no functional and no code number; the
   functional is fixed when the table of codes is read, and a
   row that disagrees with its functional is refused there.
   `atomRSCF` makes the same call for its radial grid. Every
   reference run reproduced byte for byte.*

Steps 1 to 4 give most of what the programmer asked for and can
stop there if the rest proves not worth its risk.

### 19.7 How This Stands to Work Already Done or Planned

- **ARCHITECTURE 18.4** took the evaluation of a functional out of
  part 5 on the ground that its boundary would not depend on how
  the rest was divided. Nothing here disturbs it.
- **PSEUDOCODE 29** (the deal of the valence density across
  processes) ends where this routine begins: it produces `potRho`
  and the traces that part 1 and part 7 consume. The seam is those
  arrays, and it is not moved.
- **The scalar relativistic work** (ARCHITECTURE 15; DESIGN 16)
  put parts of the Darwin correction in `O_Darwin` and left their
  assembly here. Part 6 takes the assembly out of `makeSCFPot`
  into a module of its own beside `O_Darwin` (19.12).
- **BUG-008** is the record of the mixing work that did not reach
  working form. Step 3 is where it would be resumed.
- **The memory rule of this project** that no fix in
  `potentialUpdate.F90` may be made ad hoc is what this section
  exists to satisfy: a later fix names the part it belongs to.

### 19.8 Risks

- **A moved line that changes a number.** The reference of step 0
  is the only defence, and it is only as good as its coverage of
  the branches. A branch no reference run enters is not moved until
  one does.
- **Hidden sharing.** A local that one part sets and a later part
  reads without saying so. Step 1 exposes these: an internal
  routine still sees everything, so the engine works, and the
  later steps then have to name each one to get it across a module
  boundary.
- **Memory.** The parts allocate and release large arrays at
  particular moments so that they do not overlap with others
  (`nonLocalNeutQPot` is released before `localNeutQPot` is
  allocated). The division must keep the high-water mark.
- **Time.** The loop of part 5 is the costly one. A call at each
  point of the mesh is already there; nothing proposed adds one.

### 19.9 For the Programmer's Ruling

*Ruled 2026-12-25. Item 1: several modules. Item 2: steps 1 to 4
first, the rest decided when they are done. Item 4: Broyden's and
Pulay's methods are wanted beside Anderson's, and other ways of
treating the two spins, so the interface of 19.4 carries a history
of any depth and a vector that may hold both spins. Item 5: the
change of the total energy, of the density and of the spin are
wanted as measures beside the change of the potential, to be seen
at each iteration and, where he chooses, to decide the stop. Item
6: no reference set exists; one is to be built, from a list of
candidates with their costs that he approves before anything runs
(silicon; cubic KNbO3; iron; nickel oxide with a +U term; a
heavy-element crystal with the scalar relativistic terms; a water
molecule in a box; one run with the gradient functional; two of
these under MPI). Items 3 and 7 are ruled in 19.11 and 19.12.*

1. **One file or several** (19.4). Several modules make each part
   findable and separately testable; one file with ten routines is
   a smaller change. Proposed: several.
2. **How far to go** (19.6): stop after step 4, or carry on
   through the named type and the full separation.
3. **The dead text** (19.6 step 2): whether the commented-out
   blocks inside `makeSCFPot` may be removed where the inactive
   routines behind `#if 0` already hold the same work, or all of
   it is kept.
4. **The mixing interface** (19.4): whether it should be written
   now for methods beyond Anderson's that he has in mind, and
   which, so that the interface is not shaped by one method.
5. **The measure of convergence**: whether other measures than the
   change of the potential on the meshes are wanted, which decides
   what the routine of step 4 returns.
6. **The reference runs** (19.6 step 0): which systems he trusts as
   a reference, and whether runs under MPI are part of it.
7. **Names.** The module is `O_PotentialUpdate` and the routine
   `makeSCFPot`; whether the new modules follow a pattern he
   prefers.

### 19.10 How Well the Routine Was Read for This

The whole routine was read in outline on 2026-12-25: every
top-level comment, every call, allocation and loop boundary, and
the line ranges of 19.2. Read in full: the start of the mesh loop
and the branches on `xcCode` (for PSEUDOCODE 53 and 55), the
forming of the output potential, the convergence measure, and the
head of the mixing. Not read line by line: the division of the
charge (part 2), the electrostatic energy (part 4), the gradient
terms of part 5, the arithmetic of Anderson's method, and the
writing of the files. The inactive routines were not read beyond
their head comment. A DESIGN for any step reads its part in full
first and writes a seam inventory; the table of 19.2 is a map and
not that inventory.

### 19.11 The Inactive Code: What Is Kept and What Goes

*Ruled 2026-12-25, on a reading of the four routines behind
`#if 0` and of every commented-out block in `makeSCFPot`. None of
it was compiled or run for this. **Nothing is revived yet:** what
is kept is kept as text or as a recorded idea, and is brought back
to life only by a later DESIGN.*

Kept, and moved with part 9 into the mixing module:

- `blendPotentialsSCF`: Anderson's method for a history of any
  depth, which falls back to a shallower depth when its equations
  become ill-conditioned. The live code is fixed at a depth of two
  whatever `feedbackLevel` says.
- `blendJointPotentials`: both spins mixed as one vector with one
  set of coefficients.
- The commented-out block that mixes the sum and the difference of
  the two spins separately.
- The explanation of Anderson's paper that stands above the
  routines. It heads the mixing module.

Recorded here as ideas, their code removed:

- Choosing the mix from the changes of the total energy
  (`blendPotentialsTE`). Its matrix is the product of one vector
  with itself, so it cannot be solved beyond a depth of one; and
  the energy is second order in the error of the potential, so its
  change is a weak guide to direction.
- Keeping the history by lowest energy, not by most recent.
- A count of the mesh points at which the difference of the spins
  exceeds the total charge, as a diagnostic. The live code cuts
  the difference back at such a point; the measure of spin
  convergence of 19.13 will want to know how often it does.
- A gradient functional for unequal spins (code 250). The routine
  the commented-out call names, `pbe96spin`, is nowhere in `src/`,
  and the block's fourth accumulation adds to the third.

Removed outright:

- The exchange of "used" and "guessed" coefficients when the
  energy rises, marked in the code as not having worked.
- About 90 commented-out `write` statements.
- `shiftPotentials` (ruled 2026-12-25, DESIGN 33.8). Its live
  half moved the history along by one iteration, which each of
  the two kept routines does for itself; its commented half was
  the history kept by lowest energy, recorded above.
- The older form of the convergence measure, `potDifference`
  (ruled 2026-12-25, DESIGN 33.8). The live `outputPot` is the
  same quantity.
- The older body of `vonBarthHedin` that follows its `return`,
  when that functional moves to `O_XCFunctionals` (R38) and after
  it has been checked against the live body.

The removals are made in step 2 of 19.6, not before.

The text of everything recorded or removed above, the older body
of `vonBarthHedin` excepted, stood last in commit `db40123` of
`src/imago/potentialUpdate.F90`, at the lines that DESIGN 33.3
and 33.4 and PSEUDOCODE 58.2 give. It can be had from the
history of the repository.

### 19.12 Names

*Ruled 2026-12-25.* A module that holds a part of the cycle's
potential update is `O_SCF` and a name; its file is the module's
name without `O_`, with a small first letter; one module to a
file. A routine's name begins with a verb. No abbreviation is used
that the engine does not already use (`Pot`, `Rho`, `ElecStat`,
`ExchCorr`).

- `scfMixing.F90`, `O_SCFMixing`: `mixPotential`.
- `scfConvergence.F90`, `O_SCFConvergence`: `startMeasure`,
  `addSiteToMeasure`, `finishMeasure`, `isConverged`,
  `cleanUpSCFConvergence`. *(Amended 2026-12-26, DESIGN 35.4 and
  35.10 item 3: the loop over sites and its reads of the meshes
  stay in the host's step, which keeps the name
  `measureConvergence`; the module does the arithmetic.)*
- `scfChargeFit.F90`, `O_SCFChargeFit`: `fitValenceCharge`,
  `divideCharge`, `sumMagneticMoments`.
- `scfElecStatPot.F90`, `O_SCFElecStatPot`: `makeElecStatPot`,
  `fitElecStatPot`.
- `scfExchCorrPot.F90`, `O_SCFExchCorrPot`: `makeExchCorrPot`,
  and the functionals not yet in `O_XCFunctionals`.
- `scfDarwinPot.F90`, `O_SCFDarwinPot`: `makeDarwinPot`.
- `scfEnergy.F90`, `O_SCFEnergy`: `sumElecStatEnergy`,
  `sumTotalEnergy`.
- `scfRecords.F90`, `O_SCFRecords`: `writePotentialFile`,
  `writeIterationRecords`.
- `scfData.F90`, `O_SCFData`: the types of what the steps hand
  to each other (DESIGN 36, 37.5).

*(The last seven lines amended 2026-12-26 on the rulings of
DESIGN 37.10. The Darwin assembly has a module of its own and
does not go into `O_Darwin`, as 19.4 and 19.7 first had it:
`O_Darwin` is tested by a program that holds no part of the
engine, and the assembly reads the engine's description of the
calculation. The records keep their two routines in place of
one `writeSCFRecords`.)*

Only the first two are made by steps 1 to 4 of 19.6. `SCF` in the
names of the HDF5 modules (`O_SCFElecStatHDF5`) has the same
sense, of the self-consistent phase; the names are near each other
and are not the same.

### 19.13 What Convergence Reports

*Ruled 2026-12-25.* `measureConvergence` returns one record in
each iteration, all of it printed: the change of the potential on
the meshes (the measure of today), the change of the total energy,
the change of the fitted density in electrons, and the change of
the spin (the magnetic moment and the density of the spin
difference). A setting of the input says which of these must pass
for the cycle to stop. The form of each measure and of the setting
is for DESIGN.

### 19.14 The Reference Runs

*Run 2026-12-25 with the engine built from commit `3a225fe` in
`jobs/claude/scf_reference/` (serial in `cmake_build`, with MPI
and ELPA in `cmake_build_mpi`). Each run is a directory of
`runs/`; `run_one.sh` there issues one, `skeletons/` holds the
structures. All use the full basis and, but for water, a k-point
density of 200.*

What a later step must reproduce, in each run: `gs_iter-fb.dat`,
`gs_enrg-fb.dat`, `gs_scfV-fb.dat` and `gs_scf-fb.out`. Two runs
were issued twice (`07r`, `10r`) and gave the same three data
files byte for byte, so the serial engine repeats itself exactly.

| Run | System | Code | Reaches | Iterations |
| --- | --- | --- | --- | --- |
| `01` to `03` | silicon | 100, 101, 102 | three functionals | 3 to 5 |
| `04` | silicon | 200 | gradient functional | 5 |
| `05`, `06` | silicon | 100 | history depth 0, 1 | 6, 3 |
| `05b`, `06b` | KNbO3 | 100 | history depth 0, 1 | 41, 17 |
| `07`, `08` | KNbO3 | 100, 300 | relativistic terms | 14, 16 |
| `09` | gold | 301 | heavy metal | 17 |
| `10` to `12` | iron | 150, 151, 152 | spin, three codes | 50, limit |
| `13` | iron | 350 | spin, relativistic | 32 |
| `14b` | nickel oxide | 151 | spin-split types | 50, limit |
| `15b` | KNbO3 | 400 | gradient, relativistic | 16 |
| `16`, `17` | water in a box | 100, 150 | real arithmetic | 15 |
| `18` to `20` | `08`, `10`, `16` | | MPI, 2 processes | as serial |

The silicon runs start so near their answer that they end in a
few iterations; the KNbO3 runs were added for the history depths
for that reason. A run that ends at the limit of 50 iterations is
a reference all the same, compared iteration by iteration.

**MPI against serial.** KNbO3 and water give the same files under
MPI as in serial. Iron does not: it differs in the last printed
figure of a few lines. (Run `12`, iron with code 152, left the
set on 2026-12-27 when that code was retired, DESIGN 38; the set
is 22 runs.) So a run under MPI is compared with the
run under MPI, never with the serial one.

**The iron runs from 2027-01-01.** Runs `10`, `11` and `13` are
made with a thermal smearing of 0.1 eV, a starting spin split of
0.25 and a limit of 100 iterations (ruled 2027-01-01). As issued
above (no smearing, split 0.01, limit 50) every state at every
k-point is full or empty, the moment moves in steps, and the runs
hop among occupations; `13` had ended, at iteration 32, in a state
of moment 0.08 that lies 0.015 Hartree above the magnetic one.
With the engine of commit `99cc6af`
(`jobs/claude/charged_cell/reference_iron/`, `serial/` and `mpi/`;
`iron_350_variants.sh` beside it issues them):

| Run | Code | Iterations | Total energy (Hartree) | Moment |
| --- | --- | --- | --- | --- |
| `10` | 150 | 96 | -22.25948048 | 2.178 |
| `11` | 151 | 85 | -22.27323631 | 2.258 |
| `13` | 350 | 89 | -22.29975842 | 2.184 |

Under MPI the three end after 100, 76 and 81 iterations with
energies that agree with these to 5e-6 Hartree, so the rule above
holds: MPI is compared with MPI. The number of iterations is the
mixing's doing and not the system's (TODO R54).

**What the set does not reach.**

- *The +U block of the output* (part 10). No run with +U terms
  could be started: the engine stops because the starting
  potential file names no +U terms, and `makeinput` writes none
  (`runs/14_nio_151_plusu`). The writer in `makeSCFPot` and the
  reader in `potential.f90` also order that block differently.
  TODO R52.
- *A cell larger than five atoms,* at first. Quartz from
  `skl/silica` stopped in `computeXyzPointOps` ("rotations are
  not orthogonal", by 3e-9), with a density, with a mesh and with
  `-nolatsym` (`runs/15_quartz_400*`). The cause was eight-figure
  output of `applySpaceGroup`, repaired the same day (DESIGN 31).
  With the repaired program in the overlay two quartz runs were
  added, `15c` (code 400) and `15d` (code 300), both of 10
  iterations; and nickel oxide, whose input the repair changes in
  the ninth figure, was run again as `14c`, which replaces `14b`
  in the table above.
- *A total energy with the gradient functional.* Codes 200 and
  400 give an exchange-correlation energy of NaN in every
  iteration, while the potential is finite and the cycle
  converges (`runs/04_silicon_200`, `runs/15b_knbo3_400`). The
  reference holds that behaviour as it is. TODO R44.

*Ruled 2026-12-25 on the first and the third:* +U and the
gradient functional were never fully developed or tested, and
neither is repaired as part of this work. Both stay in the code
through the division, moved with the parts they sit in and
changed no more than the move requires, so that they can be
returned to later without being put back in. A step that moves
either says in its DESIGN that no reference run can catch a slip
in the lines concerned, and those lines are checked by reading.

Not part of the reference: `runs_invalid/` (four runs issued with
a setting that was not applied), `probe/`, and the three quartz
directories and `14_nio_151_plusu`, which are the record of the
failures above.
