## 20. Forces on the Atoms and Stress on the Cell

**Status: drafted 2026-12-29; the four decisions it made for the
first time were ruled on the same day (20.14).** Its DESIGN for
the plain case is sections 42 and 44, with 43 and 45 for two
repairs found on the way; the PSEUDOCODE of the force is sections
70 to 73. No force code is written yet. The section describes
the arrangement that is built first: one run of the engine for
each arrangement of the atoms, with ASE moving them. An engine
that stays running from one step to the next is the intended later
route to efficiency (20.14, item 3).

This section serves VISION Goal 10. It says where the calculation
of the force and the stress lives, what it is made of, what it
takes from the rest of the engine and what it hands to the Python
layers. The theory behind it was worked out in five notes, which a
reader of this section may want beside it:

- `notes/forces-energy-hamiltonian-pair-2026-12-27.md` (is the
  Hamiltonian the derivative of the reported energy)
- `notes/forces-integral-terms-2026-12-29.md` (the terms that are
  derivatives of integrals)
- `notes/forces-fitted-charge-terms-2026-12-29.md` (electrostatics
  between fitted charges; the exchange-correlation mesh)
- `notes/forces-core-orthogonalization-2026-12-29.md` (the core)
- `notes/forces-metals-symmetry-stress-2026-12-29.md` (partly
  filled states, symmetry, stress)

The tasks are in `todo/forces-and-stress.md` (tag F).

### 20.1 What the Subsystem Is

One stage of the engine, run once after the self-consistent cycle
has converged, that produces three numbers for each atom (the
force) and, later, six for the cell (the stress). It is followed
by a thin path through `imago.py` to the ASE adapter of 9.3, which
is what moves the atoms.

The engine computes the force for the one arrangement of atoms it
was given. It knows nothing of relaxation, of molecular dynamics,
or of the step before or after. Everything that involves more than
one arrangement belongs to the Python layers (20.9).

### 20.2 Where It Sits in a Run

**After convergence, in the self-consistent phase, at that phase's
own k-points.** The force is the derivative of the energy that the
self-consistent cycle converged, so it is made from that cycle's
eigenvectors, occupations and fitted coefficients, and from no
others.

Two job kinds exist in `imago.py` today, both refused (PSEUDOCODE
12.4): `-scfforce` (job 109) and `-force` (job 209). The second
computes the force in the phase that follows, at that phase's
k-points, which may be a different mesh. A force made there is not
the derivative of the energy the run reported. Only the first is
kept, and it takes the shorter name `-force` (ruled 2026-12-29;
20.14, item 1).

**The quantities at the end of the cycle must belong together.**
The cycle in `mainSCF` runs: solve, populate, make the valence
charge (`makeValenceRho`), make the next potential and the energy
(`makeSCFPot`). When it leaves the loop, the energy and the fitted
charge belong to the eigenvectors of the last solve, and the
potential coefficients in memory have already been mixed forward
for a solve that will not be used. `mainSCF` then solves once more
with that potential. At convergence all of these agree to within
the convergence threshold, and no closer.

The force needs, from one and the same iteration: the eigenvectors
and eigenvalues, the occupations, the fitted charge coefficients,
and the potential coefficients that built the Hamiltonian those
eigenvectors came from. Which iteration that is, and what has to
be kept that is overwritten today, is for DESIGN. The requirement
that they belong together is stated here because the difference
between them is exactly the size of error the standing test is
meant to see.

### 20.3 The Parts

The force is a sum of eight terms (numbered as in the notes). They
fall into six stages, in this order.

**Stage 1. The density matrices.** For each k-point and spin, the
density matrix P' and the energy-weighted density matrix W' in the
engine's orthogonalized valence functions. P' is what
`makeValenceRho` forms now. W' is the same sum with each state
also weighted by its own eigenvalue; it does not exist today.

**Stage 2. The coupling of the valence functions to the core.**
The blocks of the converged Hamiltonian between core and valence
functions and between core functions, formed in one pass with the
converged potential coefficients over the pairs that include a
core function. From them, and from the core-valence overlap that
the setup leaves in memory, the weight G of the term that arises
because the orthogonalization coefficients move with the atoms. A
short summary of the size of the coupling is printed (ruled
2026-12-29): a few numbers that a person will read.

This stage must be complete before stage 3 begins, because G
weights integrals that stage 3 computes.

**Stage 3. The loop over pairs of atoms.** For each pair of atoms
and each lattice cell, the derivative integrals are computed and
contracted at once with the density matrices, which are first
taken from their form at each k-point to their form for each
cell. Nothing the size of a matrix is stored for the force. This
gives terms 1 to 4 and the term of stage 2:

- the kinetic energy derivative with P;
- the overlap derivative with W, and with G for core-valence
  pairs;
- the three-centre derivative of the nuclear attraction with P;
- the three-centre derivative of the fitted potential with P.

The force on each of the three centres of a three-centre integral
is credited to its own atom. The same derivatives, multiplied by
the vector between the centres, accumulate the stress.

**Stage 4. Electrostatics between the fitted charges** (term 6),
**and the derivative of the overlap between fitting Gaussians**
(term 5). Its own loop over pairs of atoms, because the engine
stores the corresponding energy operators summed by type, from
which the force on a single atom cannot be recovered (ruled
2026-12-29). It has a part summed in real space and a part summed
over the reciprocal lattice. Term 5 is here and not in stage 3
because the overlap of the fitting Gaussians is built in this
same loop of the electrostatics, and the derivative of a term
lives beside the term (20.5; DESIGN 42.10). The same overlap
derivative carries part of stage 5 under other weights.

**Stage 5. The exchange-correlation mesh** (term 7). Offered in
two forms (ruled 2026-12-29), to be compared for accuracy and
cost: the derivative of the mesh sum exactly as the engine
computes it, with the points following the atoms; and the
derivative with the mesh treated as exact.

**Stage 6. Finishing.** The forces from symmetry-reduced k-points
are averaged over the symmetry operations with the atom table that
`buildAtomPerm` already makes (ruled 2026-12-29). The sum of the
forces over all atoms is formed and printed as a check; it should
vanish. The result is written (20.9).

### 20.4 The Energy It Is the Derivative Of

Three matters decide what number the force is the derivative of.
None is in the force stage itself; all are in the code that makes
the energy and the potential, which is the routine `makeSCFPot`
and is being divided under section 19. Each change below has to
fit that division and is not to be added to the routine as it
stands.

- **The electron-count correction of the charge fit** (task F1).
  The energy feels the adjustment that makes the fit hold the
  right number of electrons; the potential in the Hamiltonian
  lacks the matching term. Two remedies are to be compared (ruled
  2026-12-27): add the term to the potential, or leave the
  potential and add the explicit part to the force. The force
  stage is the same under both. They differ in which potential the
  Hamiltonian is built from, so the engine carries a setting for
  it while the comparison is made, and the loser is removed.
- **The free energy** (task F17). With thermal smearing the force
  is the derivative of the energy less the smearing width times
  the entropy of the fillings. The entropy is computed where the
  occupations are set, and the free energy is reported where the
  energy is.
- **The exchange-correlation mesh.** The force can be no smoother
  than the energy, and the energy is as smooth as its mesh. How
  fine a mesh a given precision of force needs is its own question
  (task F14) and is not settled here.

### 20.5 Where the Code Lives

**One module owns the force: `O_Force` in `forces.F90`,
rewritten.** It holds the accumulators for the force and the
stress, stages 1 to 3 and 6, and the calls to the rest. The
present contents of the file are replaced, not extended
(VISION Goal 10, "What exists is judged, not inherited"), and the
routines elsewhere that exist only to feed them are removed with
them (task F11).

**The derivative of a term of the energy lives beside the term.**
Stage 4 is a routine of the electrostatics module (`elecStat.f90`)
and stage 5 a routine of the exchange-correlation module
(`exchCorr.f90`). Each needs what its module already holds and
does not export: the screening and reciprocal-lattice sums in the
one, the construction of the mesh in the other. A copy of either
in the force module would be a second statement of how the energy
is made, and the two would drift. `O_Force` calls these routines
and adds what they return (ruled 2026-12-29; 20.14, item 2).

**The integrals come from the generator, as they do now.** The
derivative routines in `gaussIntegrals.f90`, written by
`osrecurintg.py`, were compared with differences of the ordinary
integrals and are correct. The generator gains one routine of its
own name for the overlap derivative, in place of the present use
of the momentum routine, which returns it with the opposite sign
(task F4). No other change to the generator is part of the first
work (tasks F5, F6).

**No second copy of the integral or parallel machinery**
(Goal 10). The loop of stage 3 has the same shape as the integral
stages of the setup and is dealt across processes the same way
(20.6).

### 20.6 Distribution Across Processes

The stages that carry the cost are loops over pairs of atoms
(stages 2, 3 and 4) and over mesh points (stage 5). Each pair, and
each point, contributes to a small set of numbers: three for each
atom and nine for the cell. So each process takes a share of the
pairs by the same deal that the two-centre and three-centre
integral stages use (section 6.5), accumulates its own copy of
those numbers, and the copies are added at the end. Nothing the
size of a matrix crosses between processes for the force itself.

One thing the size of a matrix does cross on the way to the
force (ruled 2026-12-31). The Hamiltonian and the overlap
between the core functions and all functions, from which the
weight G is made, are formed by a walk over the same pairs of
atoms, which is a fifth of the cost of the whole. That walk is
dealt as the others are, and each process's blocks are added
together on the root process. Left on the root alone it would
cap the gain from any number of processes at five.

What each process must hold is the density matrices of stage 1 in
their form for each cell, and the weight G. How those reach every
process, given how the eigenvectors are held when the solve itself
is distributed, is a DESIGN matter and is the part of this
subsystem where the existing parallel code has to be read before
anything is specified.

### 20.7 More Than One Precision

Goal 10 lets the user choose between an exact force and cheaper
ones. Four candidates have been found so far (task F16): the mesh
term with the mesh treated as exact; leaving out the term of
stage 2; a looser convergence of the self-consistent cycle; a
coarser exchange-correlation mesh.

**In the engine, the choice is one named level.** The engine is
told which level to compute, computes that one, and writes its
name with the result. The exact level always exists. A level is
added only when its error against the exact one and its saving in
time have both been measured, and its definition is recorded with
those measurements. The first version of the subsystem has the
exact level only, together with whatever comparisons a ruling has
asked for (the two forms of stage 5).

**Changing level during a relaxation is not the engine's
business.** The engine sees one arrangement of atoms. A rule such
as "rough until the forces are small, then exact" is a property of
a sequence of arrangements and lives where the sequence does, in
the Python layer (20.9), for as long as each step is a run of its
own (20.14, item 3). The level is an input of each call of the
force stage, so the rule can move with the loop if the loop does.

### 20.8 What a Run Refuses, and What It Warns Of

Goal 10 requires that a force cover every term of the energy, or
that the run say which it does not.

- **Refused** until the term's derivative exists: a force with the
  relativistic layers of section 15 (task F9); a force with a
  Hubbard U correction.
- **Warned:** a force with whole occupations when a level at the
  Fermi energy is partly filled, since no force is defined where
  levels cross (ruled 2026-12-29).
- **To be decided after measurement:** a force with tetrahedron
  integration when states are partly filled (ruled 2026-12-29;
  task F17).
- **Reported with the free energy:** a force with thermal
  smearing.

A spin-polarized calculation needs nothing of this kind: each spin
has its own density matrices and the terms add.

### 20.9 Output, and the Python Layers

**The engine writes the force and the stress in its own units**
(hartree per bohr; hartree per cubic bohr), with the name of the
level (20.7), the sum-of-forces check, and the summary of
stage 2. It writes them to the run's output for a person and to a
form that a program reads without parsing prose. Which file that
is, is for DESIGN.

**`imago.py` carries them upward.** Its result object
(`ImagoResult`) today carries the total energy. It gains the
forces, the stress, the free energy where there is one, and the
name of the level. The refusal of PSEUDOCODE 12.4 is removed when
the stage exists (task F12).

**The ASE adapter of 9.3 presents them to ASE.** That module,
`ase_imago.py`, is described in 9.3 and has not been written. It
converts units and hands ASE the energy that the forces are the
derivative of. ASE distinguishes the two itself: its calculators
report a free energy, which is the quantity consistent with the
forces, beside an energy. The adapter fills both.

**Moving the atoms is ASE's work** (ruled 2026-12-29). Relaxation
comes first. Each step is one complete Imago run on the new
arrangement. Three consequences for the adapter:

- **The assignment of atoms to potential types is an input of each
  step** (ruled 2026-12-29; task F18). It is held fixed through a
  relaxation for now. Nothing carried from one step to the next
  may assume that the number of types or the membership of a type
  is unchanged, and a step at which the assignment changes brings
  a jump in the energy that the adapter must make known to
  whatever is driving it.
- **What is carried from step to step is the adapter's to
  manage.** The obvious saving is to start each step's cycle from
  the potential the step before converged to. It is not part of
  the first version. When it is added it is defined for the case
  in which the types differ (it is then not used).
- **The rule for changing the level of precision** (20.7) lives
  here.

Relaxing the cell as well as the atoms waits for the stress.
Molecular dynamics is reached the same way and is developed later.

### 20.10 Tests

- **The standing test** (Goal 10): the force against a
  finite difference of the energy, with the settings ruled
  2026-12-29 (a displacement of 0.001 bohr, five points, the
  default mesh named in the test, the tolerance set just above
  what the difference resolves). It is made on structures without
  symmetry, or with the unaveraged force of a run that uses every
  k-point, because the mesh does not have the symmetry of the
  structure. Each term enters the code with its own comparison at
  fixed coefficients, for which the reference numbers on water are
  held in task F15.
- **The stress** the same way, under each of the six strains.
- **The derivative integrals** against differences of the ordinary
  integrals (written and passing; to be moved into the test suite,
  task F8).
- **The identity behind stage 2** on random matrices (ruled
  2026-12-29), as the statement of what the code implements.
- **The sum of the forces,** which every run prints.

### 20.11 What the Stage Takes from the Running Program

Read from the code on 2026-12-29. For each quantity: where it is
now, and what the force needs of it.

- **Eigenvectors and eigenvalues,** each k-point and spin. Left in
  memory after the cycle when a force is asked for (`cleanUpSCF`
  releases them only otherwise). Used by stage 1. See 20.2 on
  which solve they must come from.
- **Occupations.** Set by `populateStates`. Used by stage 1, and
  with the smearing width for the entropy.
- **P'.** Formed by `makeValenceRho` for each k-point and spin and
  consumed there. Stage 1 needs it kept or formed again.
- **W'.** Not formed.
- **The core-valence overlap** (`coreValeOL`), each k-point. In
  memory through the integral stages of the setup, which releases
  it when they are done; also on the integral file. In a run that
  asked for a force the setup keeps it for stage 2 (PSEUDOCODE
  73.3).
- **The core blocks of the Hamiltonian.** Formed for one potential
  term at a time during the setup (`ortho`) and released before
  any coefficient exists. Not available; stage 2 forms them.
- **The potential coefficients** that built the last Hamiltonian
  solved. In the potential module, overwritten by the mixing. See
  20.2.
- **The fitted charge coefficients** of the last iteration. Made
  inside `makeSCFPot`; where they are held when that routine
  returns is to be read when the division of section 19 is
  settled.
- **The exchange-correlation mesh.** Built once in the setup by
  `makeECMeshAndOverlap` and written to file as values on points;
  the positions and weights of the points are not kept. Stage 5
  needs them again.
- **The pieces of the electrostatic sums.** Computed in the setup
  by `neutralAndNuclearQPot` and `residualQ`, stored summed by
  type. Stage 4 recomputes them pair by pair.
- **The symmetry operations and the atom table.** On file, and
  built by `buildAtomPerm` at start-up.
- **The deal of atom pairs across processes.** As used by the
  integral stages.

Every entry marked "see 20.2", "not available" or "to be read" is
a place where DESIGN has to read the code on the other side before
it specifies anything.

### 20.12 The Order of Work

1. Rulings on 20.14.
2. DESIGN for the force in the plain case: no relativistic layer,
   whole occupations, every k-point or no symmetry, one process
   allowed. Stages 1 to 6 and the standing test.
3. PSEUDOCODE, then code, one term at a time, each with its
   comparison at fixed coefficients (20.10), ending with the
   standing test on water.
4. The electron-count correction (F1): both remedies compared with
   the standing test.
5. Symmetry-reduced k-points; thermal smearing and the free
   energy; the warnings and refusals of 20.8.
6. `imago.py` and the ASE adapter; relaxation of atomic positions.
7. Stress, and relaxation of the cell.
8. Further levels of precision as they are measured (F16).

The distribution across processes (20.6) is designed with step 2
and need not be the last thing coded; the order above is the order
in which correctness is established.

### 20.13 What This Section Does Not Cover

- Second derivatives computed directly (task F20).
- Molecular dynamics.
- How fine the exchange-correlation mesh must be (task F14).
- Forces under the relativistic layers and under Hubbard U, beyond
  the refusal of 20.8.
- Any change to the generator of the integrals beyond the one
  routine of 20.5.

### 20.14 For the Programmer's Ruling

Everything else in this section carries a ruling already given.
These four were new, and all are now ruled on.

1. DECIDED (2026-12-29): **one force job, not two.** The force
   stays in the self-consistent phase and the job that computes it
   in the following phase is removed, because a force at a
   different set of k-points is not the derivative of the reported
   energy (20.2). The job that is kept takes the shorter name
   `-force`; the name `-scfforce` goes.
2. DECIDED (2026-12-29): **the derivative of a term lives beside
   the term.** The electrostatic and exchange-correlation parts of
   the force are routines of the modules that make those energies,
   called by the force module, not copies within it (20.5).
3. DECIDED (2026-12-29): **who owns the sequence of
   arrangements.** Three arrangements were weighed:
   - **A.** One run of the engine for each step, with ASE deciding
     where the atoms go. This is what 20.1, 20.7 and 20.9
     describe.
   - **B.** The engine stays running and decides for itself, with
     relaxation and molecular dynamics written in Fortran.
   - **C.** The engine stays running and is handed each new
     arrangement from outside, by ASE or another driver.

   **A is built first.** It needs nothing beyond the force stage
   and the adapter. C is the intended route to efficiency and B is
   held open; neither is begun now, and no task is opened yet for
   the work both depend on, which is making the engine safe to run
   more than once in one process. What a running engine saves is a
   fixed cost for each step (starting the process, reading input,
   making scratch files, launching a parallel job), since the
   integrals and the cycle are repeated at every step in any case
   and the fitted potential, which is small, can be carried
   between runs in a file. So it matters for small systems over
   many steps. Once A exists that cost is to be measured for each
   step, with the generation of input and a parallel launch
   included, as the evidence for when to begin C (task F21).

   Two things hold under all three and bind the first work: the
   force stage computes one named level of precision for the one
   arrangement it is given, with the level an input of each call
   and not a constant of the run; and new code for forces is
   written so that it can be run again in the same process (it
   releases what it allocates and leaves no file or module
   variable that a second call would trip over), even though the
   engine around it cannot yet be.
4. DECIDED (2026-12-29): **the order of work of 20.12.** The plain
   case is carried to a passing standing test before symmetry,
   smearing, the adapter or the stress are begun.
