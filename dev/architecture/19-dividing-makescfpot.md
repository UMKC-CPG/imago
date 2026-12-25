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
- `O_Darwin` (exists; part 6): gains the assembly that is now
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
1. **Parts become internal routines,** in the same file, with the
   shared variables still shared (Fortran's `contains` inside
   `makeSCFPot`). Nothing but the cutting. This alone gives the
   two-screen list of 19.3.
2. **The dead text is sorted,** with the programmer: each
   commented-out block is either moved with its part, moved to the
   mixing module's inactive section, or removed on his word.
   Nothing is deleted without it.
3. **Mixing leaves first,** to its own module with the interface
   of 19.4 and a test program. It is the part with the cleanest
   boundary and the one wanted for the work on convergence.
4. **The convergence measure leaves,** and the second read of the
   meshes in part 8 is looked at: whether the measure can be taken
   inside the loop of part 5 is a question for DESIGN.
5. **The named type replaces the numbered columns,** one array at
   a time.
6. **The remaining parts leave** for their modules, each with its
   arguments written out, in the order output, energies, Darwin
   assembly, electrostatics, charge fitting, exchange and
   correlation.
7. **The one call of the functional** (19.4), when R38 allows.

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
  assembly here. Part 6 completes that move.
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
