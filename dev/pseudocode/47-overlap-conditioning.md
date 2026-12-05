## 47. Reporting the Conditioning of the Overlap Matrix
## (DESIGN 21; VISION Principle 17)

### 47.1 What this codes

The estimate of the reciprocal condition number of the valence
overlap matrix at each k-point (DESIGN 21): how the two solver
routines of `src/imago/interfaces.F90` obtain it, how a worker
rank returns it, and how the two root loops of
`src/imago/secularEqn.F90` collect, report and warn. One routine
is new in each solver module, and one in `O_SecularEquation`.
`src/imago/elpaSolve.F90` is not edited.

The seam inventory is DESIGN 21.6 and is not repeated. The worker
message and the root loops below extend PSEUDOCODE 26.3 and 26.4,
which were read against `secularEqn.F90` on 2026-12-05 and agree
with it in everything this section touches. Names below are the
ones the code uses.

The complex build is written out. The real build (`GAMMA`) is the
same with `dsygv`, `dlansy`, `dpocon`, `dpotrf` and the overlap
`valeValeOLGamma`; where the two differ in more than a name it is
said.

### 47.2 Constants

```
overlapRcondWarnLimit = 1.0e-8     # in O_SecularEquation;
                                   #   provisional (DESIGN 21.5)
notMeasured           = -1.0       # in O_SecularEquation; the
                                   #   mark of a k-point this pass
                                   #   did not solve
```

A measured `rcond` is never negative, so the mark cannot be taken
for a value.

### 47.3 The solver routines

```
solveZHEGV(N, resultDim, A, B, eigenValues,
           kPointIndex, overlapNorm, overlapRcond):
  # A: Hamiltonian, upper triangle; on return its leading
  #    resultDim columns are the eigenvectors.       intent(INOUT)
  # B: overlap, upper triangle; on return the upper triangle is
  #    the Cholesky factor U of B = U^H U.            intent(INOUT)
  # kPointIndex: for the message of a failure only.   intent(IN)
  # overlapNorm, overlapRcond:                        intent(OUT)

  overlapNorm = zlanhe('1', 'U', N, B, N, realWork(N))

  zhegv(1, 'V', 'U', N, A, N, B, N, tempLambda, work, lwork,
        rwork, info)

  if info > N:
    stopMPI: "The overlap matrix at k-point <kPointIndex> is not
              positive definite (leading minor of order <info - N>
              of <N>). The basis is linearly dependent there."
  else if info /= 0:
    stopMPI: "ZHEGV failed at k-point <kPointIndex> with error
              code <info>."

  zpocon('U', N, B, N, overlapNorm, overlapRcond,
         complexWork(2 N), realWork(N), info)
  if info /= 0:
    stopMPI: "ZPOCON failed at k-point <kPointIndex> with error
              code <info>."

  eigenValues(1:resultDim) = tempLambda(1:resultDim)
```

`zlanhe` with `'U'` reads only the upper triangle, which is all a
caller on this path fills. `zpocon` can fail only on a malformed
argument; the test is there so that a mistake in the call is not
silent.

Real build: `dlansy('1', 'U', ...)` with a real work vector of
length N; `dpocon('U', N, B, N, norm, rcond, realWork(3 N),
integerWork(N), info)`. The messages say `DSYGV` and `DPOCON`.

Both routines write nothing to unit 20 themselves. `stopMPI`
writes the message to the error file of the job and to the log of
the rank.

### 47.4 The estimate without a solve (the collective path)

A second routine in each solver module, for a caller that holds an
intact overlap matrix and no factor of it:

```
estimateOverlapRcond(N, B, overlapNorm, overlapRcond):
  # B: overlap, upper triangle read; destroyed.       intent(INOUT)

  overlapNorm = zlanhe('1', 'U', N, B, N, realWork(N))
  zpotrf('U', N, B, N, info)
  if info > 0:                 # not positive definite to working
    overlapRcond = 0           #   accuracy: report singular; the
    return                     #   solve itself has already
                               #   succeeded, so do not stop
  if info < 0: stopMPI "ZPOTRF: malformed argument <info>."
  zpocon('U', N, B, N, overlapNorm, overlapRcond,
         complexWork(2 N), realWork(N), info)
  if info /= 0: stopMPI "ZPOCON failed with error code <info>."
```

The real build has the routine of the same name in
`O_LAPACKDSYGV`, with `dlansy`, `dpotrf` and `dpocon`.

### 47.5 What a worker returns

In `solveServerLoop` the vector `valsPlusTime` grows from
`numStates + 1` to `numStates + 3`:

```
valsPlusTime(1 : numStates)   eigenvalues
valsPlusTime(numStates + 1)   seconds the solve took
valsPlusTime(numStates + 2)   overlapNorm      # new
valsPlusTime(numStates + 3)   overlapRcond     # new
```

The worker passes its `kPointIndex` to the solver and the last two
elements as the two outputs. Nothing else in the loop changes.
Root's vector of the same name in `secularEqnSCF` is allocated at
the same new length.

### 47.6 The self-consistent loop on root (`secularEqnSCF`)

```
allocate kPointOverlapNorm(numKPoints), kPointOverlapRcond(same)
both = notMeasured

reportNow = (currIteration == 1) and (spinDirection == 1)

... the round loop of PSEUDOCODE 26.3, with these changes:

  root's own k-point i:
    if useCollective:
      rootCollectiveSolve(...)                     # unchanged
      if reportNow and isVerbose(VERB_DETAIL):
        clock before
        estimateOverlapRcond(valeDim, valeValeOL,
              kPointOverlapNorm(i), kPointOverlapRcond(i))
        clock after
        write unit 20:
          " Overlap factored for the conditioning estimate in"
          <seconds> " s"
    else:
      solveZHEGV(valeDim, numStates, valeVale(:,:,spinDirection),
                 valeValeOL, energyEigenValues(:,i,spinDirection),
                 i, kPointOverlapNorm(i), kPointOverlapRcond(i))

  collecting a dealt k-point i:
    after receiving valsPlusTime:
      kPointOverlapNorm(i)  = valsPlusTime(numStates + 2)
      kPointOverlapRcond(i) = valsPlusTime(numStates + 3)

after the round loop and the summary line of the deal:
  if reportNow:
    reportOverlapConditioning(numKPoints, valeDim,
          kPointOverlapNorm, kPointOverlapRcond)
deallocate the two arrays
```

`estimateOverlapRcond` destroys `valeValeOL`. On the collective
path nothing reads it afterward: there is one k-point, the Hubbard
U path is excluded from this arm, and the array is released at the
end of the routine.

The two arrays are filled on every pass because filling them is
free. Only the first pass of the first spin direction reports.

### 47.7 The post-SCF loop (`secularEqnPSCF`)

```
allocate kPointOverlapNorm(numKPoints), kPointOverlapRcond(same)
both = notMeasured

loop over k-points i:
  if already computed: cycle                       # unchanged;
                                                   #   stays
                                                   #   notMeasured
  ...
  solveZHEGV(valeDim, numStates, valeVale(:,:,spinDirection),
             valeValeOL, energyEigenValues(:,i,spinDirection),
             i, kPointOverlapNorm(i), kPointOverlapRcond(i))
  ...

after the loop:
  if spinDirection == 1:
    if mod(numKPoints, 50) /= 0: write an empty line to unit 20
        # the progress marks of the loop leave the line open
    reportOverlapConditioning(numKPoints, valeDim,
          kPointOverlapNorm, kPointOverlapRcond)
deallocate the two arrays
```

The empty write is made whether or not anything follows it. It
ends a line the loop left open, which is correct in any case.

### 47.8 The report and the warning

A routine of `O_SecularEquation`, called on root only:

```
reportOverlapConditioning(numKPoints, valeDim,
                          overlapNorm, overlapRcond):

  worstKPoint = 0
  for i in 1..numKPoints:
    if overlapRcond(i) < 0: next                 # notMeasured
    if worstKPoint == 0 or overlapRcond(i) < worstRcond:
      worstKPoint = i;  worstRcond = overlapRcond(i)

  if worstKPoint == 0: return       # nothing solved in this pass,
                                    #   or the collective path
                                    #   without `detail`

  if isVerbose(VERB_DETAIL):
    write unit 20:
      " Overlap matrix conditioning (valence dimension" i8 ")"
      "   rcond is 1 for a perfectly conditioned basis and falls"
      "   toward 1E-16 as the basis functions approach linear"
      "   dependence. Smaller is worse: about log10(1/rcond) of the"
      "   16 digits of the arithmetic are lost in the solution."
      "   rcond*norm is a lower bound on the smallest eigenvalue of"
      "   the overlap matrix."
      "   k-point         1-norm          rcond     rcond*norm"
      for each measured i, in order:
        i (i10), overlapNorm(i), overlapRcond(i),
        overlapNorm(i) * overlapRcond(i)        (3 es15.4)
      "   worst k-point" i6 "   rcond" es15.4

  if worstRcond < overlapRcondWarnLimit:
    write unit 20:
      " WARNING: the overlap matrix is close to singular. Worst"
           " rcond"
      "    " es15.4 " at k-point" i6 " (warning limit" es13.4 ")."
      "     The basis functions are nearly linearly dependent:"
           " about" f5.1 " of 16"
      "     digits are lost in the solution of the secular"
           " equation."
        # the number is log10(1 / worstRcond), or 16 when
        #   worstRcond is zero
```

The six lines of explanation in the report, and the two in the
warning, are there for a reader who meets the number for the first
time (the programmer's request of 2026-12-05): which direction is
bad, and what a value costs.

The line that begins `   worst k-point` is the one a program
reads. Its form is fixed here: the words, then the index of the
k-point, then the word `rcond`, then the value.

### 47.9 Tests

Numbered as DESIGN 21.7. Tests 1 and 2 are made as the Darwin
module is tested (PSEUDOCODE 42.10): an auxiliary program,
`src/imago/auxiliary/overlapRcondTest.f90`, calls the solver
routines and prints what they return, and
`src/tests/test_overlap_rcond.py` supplies the input and judges.
The program reads `N`, `a` and a k-point index from standard
input, builds the matrix of test 1 and a diagonal Hamiltonian, and
prints the norm and `rcond` from `solveZHEGV`, from `solveDSYGV`
and from each `estimateOverlapRcond`. The others are runs of the
engine, recorded in the TODO entry of AB13.

The source list of `darwinTest` in
`src/imago/auxiliary/CMakeLists.txt` gains `../mpi.F90`, because
`interfaces.F90` now uses `O_MPI`.

1. The matrix S = (1 - a) I + a J of dimension N, J being all
   ones, has in closed form

   ```
   1-norm of S         = 1 + (N - 1) a
   1-norm of S^(-1)    = ( 1 + (2 N - 3) a ) /
                         ( (1 - a) (1 + (N - 1) a) )
   smallest eigenvalue = 1 - a
   ```

   For N = 12 and a = 0.9, 0.999 and 0.999999 the returned norm
   agrees to rounding, the returned `rcond` agrees with the closed
   form within a factor of 3 (LAPACK's estimate is a bound, not
   the value), and `rcond * norm <= 1 - a <= sqrt(N) rcond * norm`
   with the same allowance. Both the complex and the real routine,
   and `estimateOverlapRcond` on the same matrices.
2. The same matrix with a = 1.5 (smallest eigenvalue -0.5) stops
   the program in both arithmetics, and the message names the
   k-point index it was given. With a = 1, exactly singular, the
   real routine stops likewise; the complex one is not tested
   there, because its phases make the zero pivot a matter of
   rounding. `estimateOverlapRcond` returns 0 for these matrices
   and does not stop.
3. Silicon, 4x4x4 k-points, with and without `detail`.
4. The same, serial and with the k-points dealt.
5. One k-point with several ranks, against a serial run.
6. A post-SCF run.
7. The overlap matrix of test 3 at one k-point, its smallest
   eigenvalue computed outside the engine.
8. A run of the engine whose `rcond` is below the limit (a basis
   made nearly dependent on purpose) prints the warning without
   `detail`; the silicon run of test 3 prints none.
