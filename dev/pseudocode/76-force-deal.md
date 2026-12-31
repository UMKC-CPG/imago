## 76. The Force on the Atoms: Dealing the Loops among the Processes

**Status: drafted and coded 2026-12-31 (task F26). The three
points of 76.8 were ruled on the same day, all as recommended,
and ARCHITECTURE 20.6 and DESIGN 42.9 carry the first. The
results of the checks are in 76.10. Accepted 2026-12-31; not
installed.**

Implements ARCHITECTURE 20.6 and the paragraph "For more than one
process" of DESIGN 42.7. It changes how two routines of PSEUDOCODE
73 are called and what PSEUDOCODE 73.3 keeps, and nothing inside
the walk over a pair of atoms. The code is in `forces.F90`
(module `O_Force`), with one new task in `solveServerLoop` of
`secularEqn.F90`.

### 76.1 Which Loops Are Dealt, and Why Only Those

Measured on one process, 2026-12-31, with an engine that times
each step of `computeForce`
(`jobs/claude/force_basis_functions/`, `timing_patch.py`, runs in
`force_timing/`), in seconds:

```
step of computeForce                      KNbO3    quartz
density matrices from the wave functions   0.09     0.03
core blocks (formCoreBlocks)               1.63     1.75
densities over all functions               0.04     0.01
terms 1 to 4 (basisFunctionForce)          6.38     6.55
exchange-correlation mesh                  0.21     0.23
terms of the fitted charges                0.01     0.01
```

The two walks over pairs of atoms are 97 percent of the stage:
terms 1 to 4 are 78 percent and the core blocks 20 percent. They
are the two loops this section deals. Everything else stays on
the root process. The mesh term grows with the number of atoms
and not with its square, and is the next candidate if a large
run ever shows it (it would need the mesh on every process,
which only the root holds today).

### 76.2 What the Running Program Gives (Seam Inventory)

Read from the code on 2026-12-31, not assumed.

**Where the other processes are.** `Imago` (`imago.F90`) calls
`setupSCF` on every process. Then every process but the root
calls `solveServerLoop` and stays there until the root, after
its last solve, sends `solveShutdown`. The root alone runs
`mainSCF`, and `computeForce` is called inside `mainSCF` before
that last solve. So during the whole force stage the other
processes are waiting in `recvCtrlMPI` inside the server, and
after the force they must still be able to serve one more solve.

**How a waiting process is given other work.** The server reads
a control message of two integers (`recvCtrlMPI`), and has one
case for each code of `mpi.F90`: `solveTask`, `solveCollective`,
`elecStatTask`, `valenceTask`. For `elecStatTask` the worker
calls the very routine the root is inside; the blocks of that
routine that only the root may run are skipped on a worker
(PSEUDOCODE 28, checked against `elecStat.f90`: the root sends
the code to each worker, every process takes its range from
`loadBalMPI`, the partial sums are combined by `reduceSumMPI`,
the seconds of each process are recorded by `recordDealtPhase`,
and a worker returns). This section follows that model.

**A module cycle stands in the way of copying it exactly.**
`O_Force` uses `O_SecularEquation` (for `energyEigenValues`,
`valeVale`, `readDataSCF`, `cleanUpSecularEqn`), so
`solveServerLoop`, which is in `O_SecularEquation`, cannot use
`O_Force`. `imago.F90` uses both. So the server is GIVEN the
routine to call, as an argument (76.4).

**What a worker holds while it waits.**

Each line names something the walk needs, the module that owns
it, and its state on a worker today.

- Sites, types, potential sites and types (parsed input): held.
- Lattice vectors and the lists of cells (`O_Lattice`): held;
  they are released at the end of the run.
- K-points and their phases (`O_KPoints`): held; the dealt
  integral stages of the setup used them on every process.
- Basis functions (`O_Basis`): RELEASED at the end of `setupSCF`
  by `cleanUpBasis`.
- Range tables `alphaDist`, `alphaNucDist`, `alphaPotDist`
  (`O_GaussianRelations`): RELEASED there by
  `cleanUpGaussRelations`.
- Core-valence overlap (`O_Integrals`): RELEASED there by
  `secondCleanUpIntegrals`. The walk does not need it.
- The modified potential (`forceInputs`, on the root only): NOT
  held. It is sent (76.5).
- The density matrices over all functions (`O_Force`, on the
  root only): NOT held. They are sent (76.6).

Under PSEUDOCODE 73.3 only the root keeps the basis and the
range tables in a run that asks for the force. 76.3 changes
that.

**What the two walks produce.**

- `formCoreBlocks` fills `hamAll` and `overlapAll`
  (`allDim, allDim, numKPoints`; complex, or real in the build
  for the zone centre). Each pair of atoms fills its own block
  and the mirrored one, so the blocks of different pairs do not
  overlap and a sum over processes of arrays that start from
  zero is the whole array. Only `formAllFunctionDensities`, on
  the root, reads them.
- `basisFunctionForce` fills `derivative (3, numAtomSites, 5)`,
  to which every pair adds. The sum over processes is the
  serial array up to the order of the additions. Its tail
  (subtracting into `forceByTerm`, marking the parts present,
  the line about the coupling to the core) reads `derivative`
  whole.

**The helpers that exist** (`mpi.F90`): `sendCtrlMPI`;
`bcastMPI` for a complex array of three indices and for a real
matrix; `reduceSumMPI` for a real vector, a real matrix, a
complex matrix and a complex array of three indices;
`dealPairRange` (`integrals.F90`) for a share of the pairs
`i <= j`. There is no broadcast of a real vector; one is added
(76.5).

**The count of one message.** MPI counts the elements of a
message in a default integer. A whole array of `allDim * allDim
* numKPoints` elements can pass that limit; one k-point of it
cannot until `allDim` passes 46340. Every matrix here is
therefore sent or combined one k-point at a time, and the stage
stops with a message if `allDim` is larger than that.

### 76.3 What Every Process Keeps (Changes PSEUDOCODE 73.3)

```
at the end of setupSCF, in a run that asks for the force:
   every process keeps the basis functions and the range tables
   only the root keeps the core-valence overlap
      (a worker calls secondCleanUpIntegrals as in any other run)
in any other run: as today
```

`releaseKeptSetupArrays` of `O_Force` releases, on the process
that calls it, what that process kept: on a worker it does not
call `secondCleanUpIntegrals` again. The root calls it where it
does today. A worker calls it when the root tells it to (76.4,
sub-stage 3), which the root does on every path on which it
calls the routine itself, so that no process ends the stage
holding the arrays.

### 76.4 The Task

```
mpi.F90:
   forceTask = 5      join a dealt part of the force; the second
                      integer of the message names the sub-stage:
                         1  the core blocks        (76.5)
                         2  terms 1 to 4           (76.6)
                         3  release what was kept  (76.3)

secularEqn.F90, solveServerLoop (joinForce):
   joinForce is a routine with one integer argument, given by
   the caller; imago.F90 passes joinForceSubStage of O_Force.
   one more case, before the test for an unknown code:
      if code == forceTask:
         call joinForce (second integer of the message)
         write to this process's log which sub-stage it joined
         go back to waiting

forces.F90, joinForceSubStage (subStage):       ! on a worker
   1: allDim = valeDim + coreDim;  call formCoreBlocks
   2: allDim = valeDim + coreDim;  call basisFunctionForce
   3: call releaseKeptSetupArrays
   anything else: stop the run with a message
```

`formCoreBlocks` and `basisFunctionForce` lose their argument
`modifiedPot`, and `basisFunctionForce` its range of first
atoms: on a worker there is nothing to pass, so each routine
takes the potential from where 76.5 puts it and its pairs from
`dealPairRange`.

In the serial build and on one process no message is sent, the
deal gives every pair, the broadcasts and sums do nothing, and
the stage is what it is today.

### 76.5 The Core Blocks, Dealt

```
formCoreBlocks:
   root only:
      if testCoreBlocks and more than one process: stop with a
         message (the test build compares with the root's
         eigenvalues and potential and is run on one process)
      send (forceTask, 1) to every worker
   every process:
      broadcast forcePotentialShared   ! a real vector, potDim
      allocate hamAll, overlapAll and start them from zero
      (iFirst, jFirst, iLast, jLast) from dealPairRange
      start the clock
      for atom1 = iFirst .. iLast:
         atom2 runs over the row, from jFirst in the first row
         and to jLast in the last, as in gaussOverlapKE
            the body is the body of today: skip a pair without
            a core function, walk the pair, give each k-point
            its phase, place the block and its mirror
      stop the clock
      for each k-point: reduceSumMPI of that k-point of hamAll,
         then of overlapAll, onto the root
      recordDealtPhase (35, 'core blocks', seconds)
   a worker: release hamAll, overlapAll and the work arrays;
      return
   root: as today (release the work arrays; the two arrays
      stay for formAllFunctionDensities)
```

`forcePotentialShared (potDim)` is module data of `O_Force`,
allocated by whichever process first needs it and released by
`releaseKeptSetupArrays`. It replaces the two private copies
`blockPotential` and `forcePotential`. THE ROOT FILLS IT BEFORE
EACH OF THE TWO DEALT CALLS (76.7), and each of the two routines
broadcasts it. Two broadcasts and not one, because the two
calls do not always use the same potential: the test build
(`testCoreBlocks`) forms the core blocks with the fitted
potential of the run and terms 1 to 4 with the modified one, as
it does today. The broadcast of a real
vector is one new routine of `mpi.F90`, `bcastRealVector`,
joined to the generic name `bcastMPI`; it does nothing in the
serial build.

A pair without a core function costs nothing, so the deal by
count of pairs is uneven here where few atoms have core
functions (in water only the pairs with the oxygen do any
work). The seconds of each process, which the stage prints,
show how uneven. It is accepted for the first version.

### 76.6 Terms 1 to 4, Dealt

```
basisFunctionForce:
   root only:
      send (forceTask, 2) to every worker
   every process:
      broadcast forcePotentialShared
      a worker: allocate rhoAll, energyRhoAll, and couplingRhoAll
         if there are core functions
      for each k-point: broadcast that k-point of rhoAll, of
         energyRhoAll, and of couplingRhoAll if there are core
         functions
      allocate the work arrays; derivative = 0
      (iFirst, jFirst, iLast, jLast) from dealPairRange
      start the clock
      for atom1 = iFirst .. iLast, atom2 over the row as in 76.5:
         pairFactor = 1 for an atom with itself, else 2
         walk the pair as today
      stop the clock
      for each of the five slots of derivative: reduceSumMPI of
         that slot (a real matrix, 3 by numAtomSites) onto root
      recordDealtPhase (35, 'terms 1 to 4', seconds)
   a worker: release the three matrices and the work arrays;
      return
   root: the tail of today, on the summed derivative
```

Whether `couplingRhoAll` exists is the same question on every
process, `coreDim > 0`, so no message is needed to say it.

### 76.7 The Stage, as the Root Runs It

```
computeForce, steps 5 and 6 (the rest is PSEUDOCODE 70.5):
   formValenceDensityMatrices                    ! root
   allDim = valeDim + coreDim
   stop with a message if allDim > 46340 and there is more than
      one process                                ! 76.2
   if coreDim > 0 (or the test build):
      forcePotentialShared = the modified potential (the fitted
         potential of the run in the test build)
      formCoreBlocks                             ! dealt
   formAllFunctionDensities                      ! root
   forcePotentialShared = the modified potential
   basisFunctionForce                            ! dealt
   release rhoAll, energyRhoAll, couplingRhoAll
   the mesh term; the terms of the fitted charges  ! root
on every path that calls releaseKeptSetupArrays on the root:
   send (forceTask, 3) to every worker first
```

The time of what the root does alone is recorded by
`recordRootPhase (35, ...)` under three labels: 'density
matrices', 'mesh', 'fitted charges'.

### 76.8 For the Programmer's Ruling

**Ruled 2026-12-31: all three as recommended.** The core blocks
are dealt (ARCHITECTURE 20.6 and DESIGN 42.9 now say so); whole
matrices are accepted on every process, with the saving noted
as task F30; the mesh term and the terms of the fitted charges
stay on the root. The points are kept below as they were put.

1. **Dealing the core blocks sends two matrices to the root.**
   ARCHITECTURE 20.6 says that nothing the size of a matrix
   crosses between processes for the force itself, apart from
   the density matrices each process must hold. The core blocks
   are a matrix-sized input to those density matrices, and
   dealing their walk means combining them onto the root. The
   alternative is to leave that walk on the root: then a fifth
   of the stage is never shared, and no number of processes
   makes the stage more than five times faster. RECOMMENDED:
   deal it, and add one sentence to ARCHITECTURE 20.6 and to
   DESIGN 42.9 saying that the core blocks are formed by the
   same deal and combined on the root.
2. **Memory on every process.** Each process holds, whole, two
   matrices during 76.5 and three during 76.6, each `allDim *
   allDim * numKPoints`. That is what DESIGN 42.7 specifies. At
   10,000 functions and one k-point it is 0.8 GB for each
   matrix in the build for the zone centre and twice that
   otherwise. Only the rows of `hamAll` and `overlapAll` that
   belong to a core function are ever read, so those two could
   later be held as `coreDim * allDim`. RECOMMENDED: accept
   whole matrices now, and note the saving as a later task.
3. **The mesh term and the terms of the fitted charges stay on
   the root** (76.1). RECOMMENDED: yes, on the measured 3
   percent.

### 76.9 Checks

Under `jobs/claude/force_basis_functions/`.

1. **Serial unchanged.** The force file of water, KNbO3 and
   quartz from the serial engine is byte for byte that of the
   engine before this section.
2. **One process of the parallel engine is unchanged:** its
   force file is byte for byte that of the parallel engine
   before this section. (It is not compared byte for byte with
   the serial engine. The two are separate builds, and their
   forces already differed in the fourteenth digit before any
   loop was dealt.)
3. **Two and four processes** give the force of the serial
   engine to 1e-12 on the same three systems (the sums are made
   in another order), every part separately; and the eigenvalues
   of the solve that follows the force are those of the serial
   run, which shows that the workers went back to serving.
4. **A run that asks for no force is unchanged:** the 24
   reference runs, the three on two processes included.
5. **A force that is not computed** (a cycle that does not
   converge) still ends cleanly on two processes: the workers
   are told to release and the run reaches its certificate.
6. **The seconds of each process** are printed for both dealt
   walks, and the time of the stage on quartz falls from one
   process to two to four. One core serves this session, so
   that timing is made as a batch job on the lab partition,
   after `sbatch --test-only`.

### 76.10 Results, 2026-12-31

Runs under `jobs/claude/force_basis_functions/`: `force_serial`
and `force_before_mpi1` (the engines before this section),
`force_deal_serial`, `force_deal_mpi1`, `force_deal_mpi2`,
`force_deal_mpi4`, `runs_deal`, `force_time_mpi1`,
`force_time_mpi2`, `force_time_mpi4`. Comparison tools there:
`deal_compare.py`, `deal_parts.py`.

1. **Serial unchanged: holds.** Force, eigenvalue and potential
   files of water, KNbO3 and quartz are byte for byte those of
   the engine before.
2. **One process of the parallel engine unchanged: holds.**
   Force and eigenvalue files byte for byte, same three
   systems.
3. **Two and four processes: holds.** Largest difference of the
   total force from the serial run: water 2.8e-14, KNbO3
   3.4e-15, quartz 1.2e-13. Each printed part agrees to its
   last printed digit. The eigenvalue file of the solve after
   the force is byte for byte that of the serial run.
4. **Runs without a force unchanged: holds.** The 24 reference
   runs give the same three data files as the baseline, with
   the verdicts of the round before (the three iron runs
   return 1, as they did).
5. **A force that is not computed: holds for the engine.** Water
   limited to three iterations, on two processes
   (`force_deal_mpi2/16_water_3iter`): the output says that no
   force was computed and the run reaches its timing report and
   its certificate. `imago.py` then returns 1, because it looks
   for a force file to copy and there is none; that belongs to
   task F12.
6. **Timing: holds.** Batch job 20384944, four cores of one
   node, each process with a core of its own. It ran on the
   `requeue` partition and not on the lab partition, where the
   test said it would displace four running jobs of another
   user. Seconds of the force stage, and the largest share of a
   process over the mean share:

```
                   quartz                 KNbO3
processes     stage  blocks  terms   stage  blocks  terms
    1          10.3    1.0    1.0     10.3    1.0    1.0
    2           6.7    1.1    1.3      7.0    1.2    1.3
    4           4.0    1.2    1.5      4.0    1.3    1.4
```

   Four processes make the stage 2.6 times faster. The loss
   against 4 is the uneven deal: the pairs are dealt by count,
   and the process with the most costly pairs works 1.5 times
   the mean in terms 1 to 4, while the others wait for it. The
   part done by the root alone is 0.4 s of the 4.0. A deal by
   the cost of a pair instead of by count is task F31.
