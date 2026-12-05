## 21. Reporting the Conditioning of the Overlap Matrix

Reviewed by the programmer on 2026-12-05; the rulings are in 21.9.
PSEUDOCODE 47 specifies the code.

Governs: the eigensolver boundary of the engine
(`src/imago/interfaces.F90`, `src/imago/secularEqn.F90`).
Implements task AB13 of the test programme
(`dev/todo/atomic-basis.md`), the last instrument of Stage 0 that
Stage 1 cannot do without.

### 21.1 Problem

A basis with diffuse functions on neighbouring atoms comes close
to linear dependence: some combination of the functions is nearly
zero everywhere, and the overlap matrix S of the basis comes close
to having a zero eigenvalue. The generalized eigenproblem
H c = E S c is solved by first factoring S, and as S approaches
singularity the solution loses accuracy long before the factoring
fails.

Today the engine says nothing until it fails. `solveZHEGV` and
`solveDSYGV` print the error code of LAPACK and stop, and only
when the solver returns one. A calculation that ran therefore
looks sound, however near the edge it was. Stage 1 of the test
programme (AB3) varies the smallest exponent of the basis to find
where a solid stops being computable, and with the engine as it is
that test can record only "ran" or "stopped".

What is needed is a number, for each k-point, that says how near
the overlap matrix is to singular.

### 21.2 What Is Measured

**The matrix** is the one the solver is given: the overlap between
valence functions after the core has been orthogonalized out
(`valeValeOL`, or `valeValeOLGamma` in the real build), of
dimension `valeDim`, at one k-point. This is the matrix whose
factoring decides the accuracy of the solution. The overlap before
orthogonalization is never factored and is not measured.

**The measure** is the reciprocal condition number of that matrix,
as LAPACK estimates it from the factor the solver has already
made, together with the norm of the matrix:

```
  norm   = the 1-norm of S (the largest column sum of magnitudes)
  rcond  = 1 / ( norm * the 1-norm of the inverse of S )
```

`rcond` is 1 for a perfectly conditioned matrix and falls toward
the rounding unit of the arithmetic (about 1e-16) as S approaches
singularity. A solution loses about log10(1 / rcond) of its
sixteen digits.

**Its relation to the smallest eigenvalue of S,** which is the
quantity AB3 names. S is Hermitian and positive definite, so the
1-norm of its inverse lies between 1 / lambda_min and
sqrt(valeDim) / lambda_min. Hence

```
  rcond * norm  <=  lambda_min  <=  sqrt(valeDim) * rcond * norm
```

up to the accuracy of LAPACK's estimate of the inverse's norm,
which is a lower bound that is in practice within a small factor
of the true value. So `rcond * norm` gives the smallest eigenvalue
to within a factor of sqrt(valeDim): about 5 for the 26 functions
of the silicon cell, about 110 for a valence dimension of 12528.
The instability Stage 1 looks for moves this number by many orders
of magnitude, so a known factor of that size does not hide it.

**Why the estimate and not the eigenvalue itself:** the estimate
costs almost nothing (21.3), and the exact value costs a second
eigenproblem of the same dimension (21.8). The programmer ruled
for the estimate on 2026-12-05, with the exact value kept as an
open task (AB14) so that it is not forgotten.

### 21.3 How It Is Obtained

**In the LAPACK path** (every solve except the one of 21.4). The
routine `zhegv` (real build: `dsygv`) begins by factoring S and
leaves that factor in the array S was passed in. Two calls are
added around it:

```
  before:  norm  = zlanhe (1-norm of S)           order N^2
  zhegv
  after:   zpocon (the factor, norm) -> rcond     order N^2
```

(`dlansy` and `dpocon` in the real build.) The solve itself is of
order N^3, so the two calls add a fraction of the order of 1/N to
its cost and no array of size N^2. Because the cost is negligible
the two calls are made on every solve, on every rank, whether or
not the number will be printed. That keeps one shape for the
solver routine and for the message a worker rank returns; what is
gated is the printing (21.5).

**When the solver fails.** `zhegv` returns a code above N when the
factoring of S itself fails, which means S is not positive
definite to working accuracy: the basis is linearly dependent at
that k-point. Today that prints `ZHEGV error code=` and a number.
The message is changed to say what happened in words, with the
k-point, and this message is not gated: a run that stops must say
why whatever was asked for. The solver routines are therefore told
which k-point they are solving. The stop is made with `stopMPI`,
the engine's abort for code that may run on any rank: a worker
rank's log is discarded by default, so a plain `stop` there would
lose the message, and `stopMPI` writes it to the job's error file
and ends every rank.

### 21.4 The Collective ELPA Solve

At one k-point with several ranks the solve is made by ELPA across
all ranks (DESIGN 9.6). ELPA factors S in distributed form inside
its own call, and what it leaves in each rank's piece of S is not
documented in a form this design can rely on.

The root rank still holds the whole of S in memory when the ELPA
call returns: the pieces sent to the ranks are copies. So on this
path, **and only when the number has been asked for**, root
factors its own copy with LAPACK (`zpotrf`) and estimates as in
21.3. This costs one serial factoring, of order N^3 / 3, which is
a small part of what the serial solve would have cost but is not
small beside a solve shared among many ranks. It is made once
(21.5), and its time is stamped so that the cost is seen. Because
it is not negligible it is gated, unlike the two calls of 21.3.

A consequence: on this path a run that did not ask for `detail`
has no number, and so cannot give the warning of 21.5. That is
accepted. The warning was ruled in because it costs nothing, and
here it would cost a serial factoring in every run.

Taking the estimate from ELPA's own distributed factor would
remove that cost. It needs the contents of ELPA's output
established by experiment first, and is recorded as a later
improvement, not designed here.

### 21.5 When and Where It Is Printed

**Under the `detail` category of `IMAGO_VERBOSENESS`,** the
programmer's ruling of 2026-12-04: the report belongs to the
ordinary control of output, with no switch of its own, and it is
not printed in a normal run. `detail` is the existing category for
"how a result is built from its parts", is not part of `normal`,
and is asked for with `IMAGO_VERBOSENESS=normal,detail`. No
category is added.

**Once for each k-point, not once for each iteration.** The
overlap matrix does not change during the self-consistent cycle,
so the numbers of the first iteration are the numbers of the run.
They are printed after the solves of the first iteration, for the
first spin direction only (the overlap is the same for both).

**In the order of the k-points.** When the k-points are dealt
among ranks the results return to root in the order of the deal.
The numbers are therefore collected in an array indexed by k-point
and printed together after the loop:

```
 Overlap matrix conditioning (valence dimension    26)
   k-point        1-norm          rcond     rcond*norm
         1    2.4871E+00     3.1042E-05     7.7205E-05
         2    2.5120E+00     2.8876E-05     7.2537E-05
       ...
   worst k-point     2      rcond     2.8876E-05
```

(The numbers are made up.) Between the first line and the column
headings the report explains in a few lines how to read `rcond`:
that smaller is worse, and what a value costs in digits. The
warning below says the same of its one number. A reader who meets
the quantity for the first time should not need this document
(the programmer's request of 2026-12-05). The lines go to the main
output file
of the stage (unit 20 on root), where the test runner of AB10 will
read them. The last line gives the k-point with the smallest
`rcond`, so that a reader, or a program, needs one line.

**A k-point that was not solved has no row.** A run restarted in
the middle of an iteration finds some k-points already solved and
skips them. They have no number, and the report lists only the
k-points this pass solved.

**The same report is made by the post-SCF solve** (`secularEqnPSCF`),
whose k-points are different ones (a band path, a denser mesh)
and may be worse conditioned than those of the SCF mesh.

**A warning in every run,** the programmer's ruling of 2026-12-05.
Separately from the report, and whatever `IMAGO_VERBOSENESS` asks
for, a pass whose worst `rcond` is below a limit writes one line
to the same file, at the same moment the report would be written:

```
 WARNING: the overlap matrix is close to singular. Worst rcond
     8.1250E-10 at k-point      2 (warning limit   1.0000E-08).
```

The limit is 1.0e-8, a named constant of the engine. It is the
point at which about half of the sixteen digits are lost, chosen
as a provisional value: finding where calculations really go wrong
is the purpose of Stage 1 (AB3), and the constant is to be
revisited with that evidence. The warning never stops a run.

### 21.6 Seam Inventory

Read from the source on 2026-12-04.

- **The solver routines.** `solveZHEGV(N, resultDim, A, B,
  eigenValues)` in module `O_LAPACKZHEGV` and
  `solveDSYGV(valeDim, numStates, valeValeGamma, valeValeOLGamma,
  eigenValues)` in `O_LAPACKDSYGV`, both in `interfaces.F90`. Each
  declares the overlap argument `intent(IN)` and passes it to a
  LAPACK routine that overwrites it with the factor. The
  declaration is wrong today; it becomes `intent(INOUT)`. Each
  gains one input argument, the index of the k-point (used only
  in the message of a failure), and two output arguments, the
  norm and `rcond`.
- **The abort.** Both routines end a failed solve with a bare
  `stop` after writing to unit 20. They change to `stopMPI` of
  `O_MPI` (`mpi.F90`), which uses only `O_Kinds`, so the solver
  modules may use it without a cycle of modules.
- **Who else compiles `interfaces.F90`.** The auxiliary program
  `darwinTest` (`src/imago/auxiliary/CMakeLists.txt`) lists it
  among its own sources, without `mpi.F90`. That list gains
  `mpi.F90`, or the program no longer builds.
- **Who calls them.** Four places, all in `secularEqn.F90`: the
  SCF loop on root (`secularEqnSCF`), the post-SCF loop on root
  (`secularEqnPSCF`), and the worker side of the k-point deal
  (`solveServerLoop`), each in a complex and a real form.
- **The overlap a caller passes is fresh.** In all four places it
  is unpacked from the packed overlap immediately before the
  solve, for every k-point and every iteration, and is not read
  after the solve. So the solver's overwriting of it harms
  nothing, today or after this change.
- **What a worker returns.** `solveServerLoop` sends root a vector
  `valsPlusTime` of `numStates + 1` numbers: the eigenvalues, then
  the seconds the solve took. Root allocates a vector of the same
  length and receives it in `secularEqnSCF`. Both lengths become
  `numStates + 3`, the norm and `rcond` following the seconds.
  The two allocations and the two places that read the last
  element are the whole of this seam. The post-SCF solve is not
  dealt and has no such message.
- **The ELPA arm.** `rootCollectiveSolve(fullHQ, fullS,
  eigenValues)` in `elpaSolve.F90` is called from `secularEqnSCF`
  when `useCollective` is true (ELPA built, more than one rank,
  one k-point, no Hubbard U, `valeDim >= mpiSize`). It declares
  `fullS` `intent(inout)` but only copies pieces of it to the
  ranks with `scatterLocals`; it does not write to it. So
  `valeValeOL` on root is intact when it returns, with both
  triangles filled, and the factoring of 21.4 is made on it in
  `secularEqnSCF`, directly after the call. Nothing reads the
  overlap after that (the Hubbard U path that would is excluded
  from this arm). `elpaSolve.F90` itself is not changed.
- **The iteration number** is `currIteration` of `O_Potential`,
  already used in `secularEqnSCF`. A run that restarts from a
  stored potential begins again at iteration 1, so it reports too.
- **The verboseness query** is `isVerbose(VERB_DETAIL)` of
  `O_Verboseness`. Its mask is set by `initVerboseness`, called
  from the reading of the command line, which every rank performs.
  Only root prints.
- **The array of results** is new: two real arrays of length
  `numKPoints`, local to each of the two root loops, allocated
  before the loop over k-points and released after the report.
  Both are set to -1 before the loop, the mark of a k-point that
  was not solved in this pass.
- **The post-SCF output line.** `secularEqnPSCF` writes a progress
  mark for each k-point without ending the line, and ends it only
  at every fiftieth. The report there must first end the line.
- **LAPACK routines new to the engine:** `zlanhe`, `zpocon`,
  `zpotrf`, `dlansy`, `dpocon`, `dpotrf`. All are in the LAPACK
  the engine already links. Each needs an interface block beside
  those of `zhegv` and `dsygv`.

### 21.7 Tests

1. A unit test of the solver routine on a small matrix whose
   condition number is known in closed form: the returned `rcond`
   agrees within the bounds of 21.2.
2. An overlap matrix made exactly singular stops the program with
   the message of 21.3 that names the k-point.
3. Silicon, 4x4x4 k-points, with `detail`: the report appears once,
   after the first iteration, with one row for each k-point in
   order. Without `detail` the output is what it is today, line
   for line, and the total energy is unchanged in both cases.
4. The same calculation serial and with the k-points dealt among
   ranks prints the same numbers.
5. A calculation at one k-point with several ranks (the ELPA arm)
   prints the report, and its `rcond` agrees with a serial run of
   the same case.
6. The post-SCF solve prints its own report for its own k-points.
7. For one small case the smallest eigenvalue of S is computed
   outside the engine and lies within the bounds of 21.2.
8. A matrix whose `rcond` is below the limit produces the warning
   without `detail`; one above the limit produces none.

### 21.8 What Was Considered and Rejected

- **The exact smallest eigenvalue of S,** from a second
  eigenproblem (`zheev` on a copy of S, values only). It is the
  number AB3 names and the one other codes quote. It needs a
  second array of size N^2 (2.5 GB at a valence dimension of
  12528) and work of order 4 N^3 / 3 for each k-point, about a
  third of the cost of the solve itself, on the first iteration.
  Not built now, for that cost against a known factor of
  sqrt(valeDim). Not rejected for good: it stays open as task
  AB14, as an option beside the estimate (21.9).
- **A category of its own** (`IMAGO_VERBOSENESS=conditioning`), or
  an option of the command line. Ruled out by the programmer.
- **Printing in every run.** Ruled out by the programmer.
- **Printing in every iteration.** The matrix does not change.
- **Root computing the number for every k-point itself** when the
  k-points are dealt. Root does not solve those k-points, so it
  would factor each overlap a second time, serially, and undo the
  deal for the first iteration.
- **Storing the numbers in the HDF5 file.** Nothing reads them
  there. The test runner reads the output file.

### 21.9 Rulings, and What Stays Open

Ruled by the programmer on 2026-12-05:

1. **The estimate, not the exact eigenvalue.** The engine reports
   LAPACK's estimate, nearly free, which bounds the smallest
   eigenvalue within a factor of sqrt(valeDim).
2. **A warning in a normal run: yes,** because it costs nothing
   where the number is already at hand (21.5).
3. **`detail` also prints other things** (today, the parts of the
   Darwin energy in a relativistic run, and the construction of
   the polarization). A run that asks for the conditioning gets
   those too. Accepted as the meaning of a general category.

Open:

- **The exact smallest and largest eigenvalue of S as an option**
  (task AB14). AB3 is worded for the eigenvalue, and it is the
  number other codes quote. How it would be asked for is not
  designed.
- **The value of the warning limit,** provisional at 1.0e-8 until
  Stage 1 has shown where calculations go wrong.
- **The estimate from ELPA's own factor** on the collective path
  (21.4), which would let that path warn in a normal run.
