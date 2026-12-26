## 34. Dividing `makeSCFPot`, Step 3: the Mixing Module

*Drafted, ruled on, coded and checked 2026-12-26 (results in
34.9); PSEUDOCODE 59 is the level below. Parent: ARCHITECTURE
19, of which this is step 3 of 19.6; 19.4 gives the interface in
outline, 19.9 item 4 the methods it must leave room for, 19.12
the names. Line numbers are those of
`src/imago/potentialUpdate.F90` at commit `3469463`. 34.10 lists
what the programmer is asked to rule on.*

### 34.1 What This Step Does

The mixing of potentials leaves `makeSCFPot` for a module of its
own, `O_SCFMixing` in `src/imago/scfMixing.F90`, with one public
routine, `mixPotential`, that knows no physics: it is handed
vectors of numbers, a matrix that says how two such vectors are
compared, and three settings, and it returns the vector for the
next iteration. The history of earlier iterations becomes the
module's own data. A test program drives the module with no
engine around it.

**The method does not change.** It is Anderson's, at a depth of
at most two earlier iterations, each spin direction mixed by
itself, as today; and every reference run must give the same
bytes as before. What changes is where the code stands and what
it is allowed to see. Nothing is revived (ARCHITECTURE 19.11).

This is the first step of the division in which executed
statements are rewritten, not only moved. 34.6 says which, and
why the arithmetic is the same.

### 34.2 The Method as It Stands

For a reader who has not met it; the long comment that will head
the module (lines 2769 to 2927 today) gives the derivation from
Anderson's paper [1].

An iteration of the cycle starts from a potential `x` (its
coefficients; "used") and ends with the potential `y` that the
resulting charge produces ("output"). The residual is
`r = y - x`; self-consistency is `r = 0`. Taking `y` as the next
`x` diverges. Simple mixing takes `x + beta r` with a small
`beta` (`relaxFactor`), and is slow. Anderson's method first
replaces `x` and `y` by combinations of the current and earlier
iterations,

```
u = (1 - th1 - th2) x0 + th1 x1 + th2 x2
v = (1 - th1 - th2) y0 + th1 y1 + th2 y2
```

(0 the current iteration, 1 the one before, 2 the one before
that), with `th1`, `th2` chosen to make the residual of the
combination, `v - u`, as small as possible, and then mixes
simply: next `x = u + beta (v - u)`.

"Small" needs a measure of the size of a vector of coefficients.
The code uses `(a, b) = a^T S b`, with `S` the overlap matrix of
the potential's Gaussians (`potAlphaOverlap`), which makes
`(r, r)` the integral over the cell of the square of the
residual potential as a function of position. Minimizing gives
two linear equations in `th1`, `th2`, with

```
s11 = (d1, d1)   s12 = (d1, d2)   s22 = (d2, d2)
t1  = (d1, r0)   t2  = (d2, r0)
d1  = r0 - r1    d2  = r0 - r2
```

- `feedbackLevel = 0`: `th1 = th2 = 0`; simple mixing.
- `feedbackLevel = 1`, from the second iteration: `th1 = t1 /
  s11`, `th2 = 0`.
- `feedbackLevel >= 2`, from the third iteration: the two
  equations are solved, unless they are nearly dependent
  (`det / (s11 s22) < 0.01`, with `det = s11 s22 - s12^2`), in
  which case the result for a depth of one stands.

Two things about the present code that a reader should know and
that this step keeps:

- A `feedbackLevel` above 2 acts as 2. The input accepts it and
  nothing says so.
- In the first iteration every place of the history is filled
  with the first iteration's vectors, so that the differences
  `d1`, `d2` formed before real history exists are zero vectors
  and not garbage; the tests on the iteration number keep them
  from being used.

### 34.3 The Interface

```
call mixPotential (usedPot, outputPot, metric, iteration,
                   mixingMethod, spinTreatment,
                   feedbackLevel, relaxFactor, nextPot)
```

| Argument | Shape | In or out | What it is |
| --- | --- | --- | --- |
| `usedPot` | (length, channels) | in | `x` of this iteration |
| `outputPot` | (length, channels) | in | `y` of this iteration |
| `metric` | (length, length) | in | `S` of 34.2 |
| `iteration` | scalar | in | 1 for the first |
| `mixingMethod` | scalar | in | which method |
| `spinTreatment` | scalar | in | how the spins are laid out |
| `feedbackLevel` | scalar | in | depth asked for |
| `relaxFactor` | scalar | in | `beta` |
| `nextPot` | (length, channels) | out | `x` of the next |

`mixingMethod` and `spinTreatment` are whole numbers, and the
module gives each legal value a public name. There is one of
each today: `mixingAnderson` and `spinSeparate` (each spin
direction a channel of its own). Any other value stops the
program with a message that names the value. The caller passes
the two names; no setting of the input chooses them yet, and the
DESIGN that adds a second method or treatment adds the setting.
(Ruled 2026-12-26: both arguments are in the call from the
start, so that the call does not change when the second
arrives.)

A **channel** is one vector that is mixed as a whole, with its
own `th1`, `th2`. Today there is one channel for each spin
direction and `length` is the number of potential terms.

The module does not `use` `O_Potential`, `O_ElectroStatics` or
any module of the engine but `O_Kinds`. It reads no file and
writes to none. It does not know that its vectors are
potentials: the names say so only to keep the caller's meaning
in view.

**The history is the module's.** `usedHistory` and
`outputHistory`, each `(length, historyDepth + 1, channels)`,
place 1 the current iteration. They are allocated and filled at
the first call, and the caller never sees them. `historyDepth`
is a named constant of the module, 2 today. A second public
routine, `cleanUpSCFMixing`, releases them.

**How this leaves room for what is wanted** (19.9 item 4):

- *Deeper history.* The arrays take any depth; only the solving
  of the equations is written for two. `blendPotentialsSCF`,
  kept inactive, is that solving for any depth.
- *Broyden's method* [2], in the form used for this problem by
  Vanderbilt and Louie [3] and Johnson [4], builds an
  approximate inverse Jacobian from the differences of
  successive residuals and of successive inputs. *Pulay's
  method* [5, 6] finds the combination of stored residuals of
  least norm and applies it to the stored inputs. Both need
  exactly what this interface keeps: the used and the output
  vectors of several iterations, and a norm. (Anderson's method
  is itself a member of the Broyden family [7], which is why the
  same data serve.) Neither needs an argument that is not here.
- *Other treatments of spin.* Both spin directions arrive in one
  call. Mixing them as one vector (`blendJointPotentials`), or
  mixing their sum and their difference with different factors,
  which is the usual way of steadying a magnetic calculation
  [8], is then a different laying-out of the same arrays into
  channels inside the module, and no change to the caller.

The two arguments that name the method and the treatment of
spin are the place where each of these is chosen. With one
legal value apiece they can be tested today only for refusing
every other value, and the test program does that.

### 34.4 Seam Inventory

Everything the module's routine consumes or produces, and where
it stands today.

- **`usedPot`** is a copy of `potCoeffs` of `O_Potential`, which
  that module allocates and loads from the potential file. The
  copy is a new host array, allocated and filled in
  `formOutputPot` in every iteration.
- **`outputPot`** is the sum of `elecStatPot(:,1)`,
  `elecStatPot(:,2)`, `exchCorrPot(:,spin)` and, when `rel == 1`,
  `darwinPot(:,spin)`: host arrays set by steps 5 to 7. A new
  host array, allocated and filled in `formOutputPot` in every
  iteration.
- **`metric`** is `potAlphaOverlap` of `O_ElectroStatics`,
  allocated and read from the setup file by `fitValenceCharge`
  in every iteration, released by `releaseUpdateArrays`.
- **`iteration`** is `currIteration` of `O_Potential`, set to 1
  before the cycle and increased by `decideConvergence`, which
  runs after mixing.
- **`feedbackLevel`, `relaxFactor`** are variables of
  `O_Potential`, read once from the input.
- **`nextPot`** is `potCoeffs` of `O_Potential`.
- **The history** is today the module data `xl0` to `yl2` of
  `O_PotentialUpdate`, allocated and first filled by
  `formOutputPot` at its first call, loaded by `formOutputPot`
  (place 0) and moved along by `mixPotential`.

Consequences for the host, each of which the PSEUDOCODE must
spell out:

1. `xl0` and `yl0` are today both the history's first place and
   the place where `formOutputPot` builds this iteration's
   vectors. They become two host arrays, `usedPot` and
   `outputPot`, `(potDim, spin)`, allocated in `formOutputPot`
   and released in `releaseUpdateArrays`.
2. The host array called `outputPot` today holds `y - x`, the
   change, which `measureConvergence` reads. It is renamed
   `potChange` (34.10 item 2).
3. The first filling of the history (lines 2097 to 2123) leaves
   `formOutputPot` for the module, which does it at its first
   call from the vectors it is handed. Those already include the
   Darwin correction, so the reasoning of the comment at lines
   2111 to 2117 holds by construction; the comment goes with
   the filling and is kept.
4. `potCoeffs` is the caller's `nextPot`. After the call it is
   the next iteration's potential, as the head comment of
   `writePotentialFile` already says.
5. Host variables that only mixing used leave the host: `th1`,
   `th2`, `t1`, `t2`, `s11`, `s12`, `s22`, `det`, `rl0`, `rl1`,
   `rl2`, `drl1`, `drl2`, and their five releases in
   `releaseUpdateArrays`.
6. `mixPotential` used the host's `tempOverlap`, a full matrix,
   as work space for one column at a time. The module uses a
   vector of its own (34.6).
7. `cleanUpPotentialUpdate`, which would release `xl0` to `yl2`,
   is called by nothing in `src/` (searched). The history is
   never released today. See 34.10 item 3.
8. Both engine programs list `../potentialUpdate.F90` in their
   `CMakeLists.txt`; `../scfMixing.F90` goes before it in both.

`makeSCFPot` runs wherever it runs today; whether that is every
MPI process or the first alone is not changed and not examined
here.

### 34.5 What Moves With It

The whole inactive section (lines 2740 to 3614: the heading, the
explanation of Anderson's paper, the two routines, "What the
caller must supply") moves to `scfMixing.F90`, behind its
`#if 0`, unchanged but for the sentences of its heading that say
where things are. The explanation heads the module, since it
explains the live routine. The commented-out determinant limit
of 1e-8 (line 2351) goes with the live test (34.10 item 4).

`O_PotentialUpdate` is then `makeSCFPot`, the functionals that
are not yet in `O_XCFunctionals`, and nothing else.

### 34.6 The Arithmetic Is the Same

The statements are re-indexed, not re-derived: `xl1(:,i)`
becomes `usedHistory(:,2,i)`, and so on. Every sum is formed in
the same order from the same operands, so the results are the
same to the last bit, and the reference runs can be asked to
show it. Two places need care, and are named so that the
PSEUDOCODE fixes them:

- The inner products. Today, for each `j`, a column
  `tempOverlap(:,j) = potAlphaOverlap(:,j) * drl1(j)` is formed
  and `sum(tempOverlap(:,j) * drl1(:))` is added to `s11`. The
  module forms the same column in a vector and takes the same
  `sum`, in the same loop over `j`, accumulating in the same
  order.
- The final combination (lines 2362 to 2366) keeps its grouping
  exactly: the `(1 - relaxFactor)` term first, then the
  `relaxFactor` term, each with its three products in the
  present order.

The shifting of the history (`xl2 = xl1; xl1 = xl0`) becomes a
loop from the deepest place down. The copy of the current
vectors into place 1 moves from `formOutputPot` into the module.

### 34.7 Named Quantities

Two numbers in the code get names, with their values unchanged:

- `historyDepth = 2`: the number of earlier iterations kept, and
  so the largest depth the method can use.
- `determinantLimit = 0.01`: below this value of
  `det / (s11 s22)` the two equations are taken as dependent.
  The quantity is one minus the square of the cosine of the
  angle between `d1` and `d2` in the measure of 34.2, so 0.01
  means the two differences are within about 6 degrees of
  parallel. That reading goes in the comment, and with it the
  history of the number as the programmer gave it (2026-12-26):
  the mixing was not working well, and 0.01 was chosen because
  it worked; 1e-8 was also tried. It is not derived from
  anything. Why the method fails where it does, and what limit
  or what other safeguard is right, is work still to be done
  (TODO R54).

A third quantity is new: `numFallBacks`, a public whole number
that the module increases each time the test of the determinant
fails and the depth of one is used. Nothing in the engine prints
it in this step. It is there so that the test program can see
that the fall-back was taken and not merely that the numbers
agree, and so that the work of R54 and the convergence report of
ARCHITECTURE 19.13 have the count to hand.

### 34.8 The Test Program

`src/imago/auxiliary/scfMixingTest.f90`, built and installed
like `xcFunctionalTest`, judged by
`src/tests/test_scf_mixing.py`. It compiles `kinds.f90` and
`scfMixing.F90` and nothing else of the engine, which is itself
the test that the module knows no physics. It prints numbers;
the Python judges them. Cases:

1. **A fixed point stays fixed.** `outputPot = usedPot`: the
   next vector equals the used one, at every depth and at every
   iteration.
2. **Depth 0 is simple mixing.** The next vector equals
   `x + beta (y - x)` for random vectors.
3. **A linear problem is solved.** For `y = A x + b` in three
   dimensions with a known fixed point and a symmetric positive
   definite metric that is not the unit matrix, the iteration
   reaches the fixed point, and in fewer iterations at depth 2
   than at depth 1, and at depth 1 than at depth 0. (For a
   linear problem in n dimensions Anderson's method with a
   depth of n is exact in n + 1 iterations [9]; with the depth
   limited to two the test asks only for the ordering and for
   convergence.)
4. **The fall-back.** With the history arranged so that `d1` and
   `d2` are nearly parallel, depth 2 gives the result of
   depth 1.
5. **The metric matters.** The same problem with two different
   metrics gives different second iterates, and each agrees
   with `th1 = t1 / s11` worked out in the Python.
6. **Channels are independent.** Two channels mixed in one call
   give what each gives mixed alone.
7. **A depth above 2 acts as 2.**
8. **Release and start again.** After `cleanUpSCFMixing` a new
   sequence gives the same numbers as the first.
9. **An unknown method or spin treatment is refused.** The
   program stops with the message, and with nothing mixed.

### 34.9 Checks

1. The test program and its tests pass, and each test is shown
   to fail when the module is deliberately spoiled in the way it
   guards against.
2. Builds, serial and MPI, in separate trees; warnings naming
   `potentialUpdate.F90` or `scfMixing.F90` compared with step
   2's logs.
3. The reference runs, all twenty-four, the same byte for byte
   in the iteration file, the energy file and the potential
   file. Runs `05`, `05b` (depth 0), `06`, `06b` (depth 1) and
   the rest (depth 2), with and without spin, reach every branch
   of the routine but perhaps the fall-back, which case 4 of 34.8
   covers. Whether any reference run takes the fall-back is
   counted by printing `numFallBacks` from a copy of the source
   tree under `jobs/claude/`, never from `src/`, and reported.
4. The suite.
5. The time of the "Make SCF Potential" stage, KNbO3, five runs
   each, as in DESIGN 32.8.

**Results, 2026-12-26** (`jobs/claude/makescfpot_step3/`; the
engine compared against is that of step 2,
`jobs/claude/makescfpot_step2/bin` and `bin_mpi`). All five
pass.

1. *The test program.* `test_scf_mixing.py`, 24 tests, all
   pass. Eleven spoiled copies of the module were built
   (`spoil.sh`, under `spoiled/`), and each is caught by at
   least one test: the second share forced to zero (5 tests
   fail); the metric replaced by the unit matrix (9); the
   history not moved along (9); the fall-back removed (2); the
   second channel given the first one's history (1); the check
   of the method removed (1); the check of the spin treatment
   removed (1); the clean-up made to do nothing (1); the count
   not kept (2); depth 1 allowed at the first iteration (6); the
   first filling of the history removed (1). Two tests as first
   written were wrong and were corrected before any of this:
   one asked a factor of ten between depths at six iterations,
   which was a guess (the measured factors at twelve iterations
   are about 50 and 200, and ten is asked there); the other was
   a control for the clean-up that could not fail, since a
   sequence that begins again at iteration 1 refills the
   history within two calls whether or not it was discarded.
   The control now makes a call numbered 3 directly after one
   numbered 1, where the answer does depend on it.
2. *Builds.* Serial and MPI, 128 warnings each, as in step 2;
   none names `potentialUpdate.F90` or `scfMixing.F90`.
3. *Reference runs.* All twenty-four the same byte for byte in
   the three files (`rerun.log`). The moved inactive text was
   compared with the original line for line: it differs in the
   five notes that say where a piece belongs, which 59.2
   changes, and in trailing blanks lost from two comment lines.
   *The fall-back* (`count.log`, from `count_src`, a copy of
   the source tree with one print added): every run at depth 2
   takes it. Counted over both spin channels where there are
   two:

   | Runs | Fall-backs | Iteration-file lines |
   | --- | --- | --- |
   | silicon (4 runs) | 1 to 2 | 4 to 6 |
   | KNbO3, depth 2 (3 runs) | 1 to 2 | 15 to 17 |
   | gold | 1 | 18 |
   | quartz (2 runs) | 2 | 11 |
   | water (2 runs) | 1, 2 | 16 |
   | iron, converged (`13`) | 16 | 33 |
   | iron, not converged (3 runs) | 26, 36, 36 | 51 |
   | nickel oxide, not converged | 41 | 51 |

   The runs that stop at the iteration limit are the ones that
   fall back most: nickel oxide in 41 of at most 96 chances. That
   is where the work of R54 starts.
4. *The suite.* 2046 passed, 1 xfailed, 1 failed
   (`test_element_data.py::TestLJPairCoeffs::test_silicon_coeffs`,
   as before and unrelated): the 2022 of step 2 and the 24 new.
5. *Stage time,* KNbO3, five alternating runs: step 2 engine
   1.11, 1.12, 1.11, 1.12, 1.12 s; step 3 engine 1.12, 1.11,
   1.11, 1.11, 1.11 s. No difference. (The session had one
   processor core, and the end of the counting build may have
   overlapped these runs; both engines would have met it
   alike.)

Not done: nothing is installed. One thing seen and left alone
because the step moves the method without changing it: if two
successive iterations have exactly the same residual, `s11` is
zero and `theta1 = t1/s11` is 0/0. No real run does this; it
belongs to R54.

### 34.10 For the Programmer's Ruling

*RULED 2026-12-26. Item 1: against the proposal; both arguments
are added now, so that the call never changes (34.3 is written
accordingly). Item 2: agreed. Item 3: agreed, provided nothing
that should be released is left unreleased by it; 34.4 item 7
answers that, and the PSEUDOCODE repeats the search before the
routine is removed. Item 4: agreed, with the history of the
number added as 34.7 now gives it. Items 5 and 6: agreed. The
counter `numFallBacks` of 34.7 was added after the ruling, on
the strength of item 4, and is his to strike.*

1. **No argument naming the method or the spin treatment yet**
   (34.3). The other course is to add both now, each with one
   legal value, so that the call need not change later.
   *Proposed: not yet.* The call is in one place and changing it
   later costs one line; an unused argument would have to be
   documented as doing nothing.
2. **`outputPot` renamed `potChange`,** and `usedPot`,
   `outputPot` introduced for the two potentials (34.4 items 1
   and 2). The present name says "output potential" of an array
   that holds a difference. *Proposed: rename.* It touches
   `formOutputPot` and `measureConvergence`, about eight lines.
3. **Clean-up.** *Proposed:* `cleanUpPotentialUpdate` is removed
   (nothing calls it and after this step it would be empty);
   `cleanUpSCFMixing` is added and called from `imago.F90` where
   the cycle's other arrays are released. That is one new
   executed statement outside this module, and the first time
   the history is released at all.
4. **The old limit of 1e-8** on the determinant (ruled in DESIGN
   33.8 to go with mixing). *Proposed:* it becomes one sentence
   in the comment of `determinantLimit`, saying that 1e-8 was
   also tried, and the commented-out statement goes.
5. **A `feedbackLevel` above 2** is silently taken as 2 today.
   *Proposed: unchanged in this step,* and noted in the module's
   comment and in TODO, to be settled when a deeper method
   exists. The other course is a line in the main output; it
   would change the output of no reference run, since none asks
   for more than 2.
6. **The test cases of 34.8.**

### 34.11 References

[1] D. G. Anderson, "Iterative procedures for nonlinear integral
equations", J. Assoc. Comput. Mach. 12, 547 (1965).

[2] C. G. Broyden, "A class of methods for solving nonlinear
simultaneous equations", Math. Comp. 19, 577 (1965).

[3] D. Vanderbilt and S. G. Louie, "Total energies of diamond
(111) surface reconstructions by a linear combination of atomic
orbitals method", Phys. Rev. B 30, 6118 (1984).

[4] D. D. Johnson, "Modified Broyden's method for accelerating
convergence in self-consistent calculations", Phys. Rev. B 38,
12807 (1988).

[5] P. Pulay, "Convergence acceleration of iterative sequences.
The case of SCF iteration", Chem. Phys. Lett. 73, 393 (1980).

[6] P. Pulay, "Improved SCF convergence acceleration", J.
Comput. Chem. 3, 556 (1982).

[7] V. Eyert, "A comparative study on methods for convergence
acceleration of iterative vector sequences", J. Comput. Phys.
124, 271 (1996).

[8] G. Kresse and J. Furthmüller, "Efficiency of ab-initio total
energy calculations for metals and semiconductors using a
plane-wave basis set", Comput. Mater. Sci. 6, 15 (1996).

[9] H. F. Walker and P. Ni, "Anderson acceleration for
fixed-point iterations", SIAM J. Numer. Anal. 49, 1715 (2011).
