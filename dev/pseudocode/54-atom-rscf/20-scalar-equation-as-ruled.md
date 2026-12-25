### 54.20 The `scalar` equation as ruled (DESIGN 28.20)

*Written 2026-12-24 for the programmer's review, after he read
DESIGN 28.20, and coded the same day in the order of 54.20.11. What
coding showed is in 54.20.12, items 4 to 10. It amends 54.2, 54.3,
54.4, 54.7, 54.8, 54.11, 54.12 and 54.14; where it and they
disagree, this subsection governs. `schroedinger` and `dirac` do
not change.*

**54.20.1 What changes, in one paragraph.** There are four values
of `EQUATION`. `koelling_harmon` is what `scalar` was: the pair of
54.7, solved by 54.8, now a reference that writes no potential
file. `scalar` is the equation of `basisContract`: its s orbitals
are solved by that same pair and are final; each orbital with l > 0
is solved by the pair first and then, starting from the energy the
pair found, by the four equations of 54.20.5. The probability of
both is P^2 alone.

**54.20.2 The shared name** (`atomicPhysics.f90`, amends 54.2).

    equationKoellingHarmon = "koelling_harmon"

with a paragraph in the head comment: the scalar-relativistic
equation of Koelling and Harmon (1977); it agrees with "scalar" for
l = 0 and differs from it for l > 0 in the fourth order of Z/c;
`atomRSCF` offers it as a reference against published tables and
writes no potential with it; `basisContract` does not solve it. The
paragraph on "scalar" gains one sentence: it is the Dirac problem
with its matrices averaged over the two j, in both programs.
`basisContract` needs no change to refuse the new name: its input
check lists the four names it accepts (`contractInput.f90`, read
2026-12-24) and stops on any other.

**54.20.3 Data and input** (amends 54.3, 54.4).

    type orbital gains:
       pseudoFn(:)      # F of 54.20.5; allocated for "scalar" only,
                        #   zero for l = 0
    O_AtomRSCFData gains:
       isReferenceEquation          # true for "koelling_harmon"
       separateEvery     = 10       # 54.20.6
       refineFirstStep   = 1e-6     # 54.20.7, a fraction of |E|
       refineLimit       = 0.05     # 54.20.7, a fraction of |E|
       joinTolerance     = 1e-6     # 54.20.7
       nodeFloor         = 2e-10    # 54.20.7; raised from 1e-10
                                    #   by ruling, 2026-12-25

    readAtomInput:
       EQUATION is one of schroedinger, scalar, koelling_harmon,
          dirac; the message of the check names all four
       isRelativistic = (equation is not schroedinger)
       isReferenceEquation = (equation is koelling_harmon)
       writePotential = (lightSpeedFactor == 1) and
                        (bareNucleusTest == 0) and
                        not isReferenceEquation

`buildOrbitalList` does not change: kappa and twoJ stay zero for
`scalar` and `koelling_harmon`. `orb.smallWeight` is still set to
zero there; it is now given its value by the solver (54.20.8) and no
longer by `atomMeasures.f90`.

**54.20.4 The pair** (`atomRadialEq.f90`, amends 54.7).

    equationKind:  kindSchroedinger, kindKoellingHarmon, kindDirac,
                   kindScalar
    usesKoellingHarmonPair ()   # true for kindKoellingHarmon and
                                #   kindScalar

Wherever 54.7 says "scalar" in `pairCoefficients`, `nucleusStart`,
`decayRate`, `tailRatio`, `energyStep` and `startsAsPower`, read
"usesKoellingHarmonPair". Two routines replace `probabilityAt`:

    joinWeightAt (orb, energy, r, pot, largeValue, secondValue)
       # What the integral under energyStep is taken of. It is the
       #   former probabilityAt, unchanged for all kinds: the step
       #   in energy of 54.8 is exact to first order only with the
       #   weight that belongs to the pair.
       schroedinger:  largeValue^2
       dirac:         largeValue^2 + secondValue^2
       Koelling-Harmon pair:
                      largeValue^2 + secondValue^2
                      + l(l+1) largeValue^2
                        / (2 massFactor lightSpeed r)^2

    probabilityAt (orb, largeValue, secondValue)
       # What the density is made of (DESIGN 28.20).
       dirac:        largeValue^2 + secondValue^2
       all others:   largeValue^2

In `trial` (54.8) `norm` becomes two numbers: `joinNorm`, the
integral of `joinWeightAt`, which goes to `energyStep`; and
`largeNorm`, the integral of `probabilityAt`, by which
`solveOrbital` normalizes. For `schroedinger` and `dirac` the two
are equal and nothing changes. `trial` also returns `turnPoint`,
which it has kept to itself until now.

**54.20.5 The four equations** (`atomRadialEq.f90`, new). For a
`scalar` orbital with l > 0, with L = l (l + 1), V the whole
potential and M = 1 + (E - V) / (2 c^2), DESIGN 28.20 gives two
second-order equations for P and F. They are coded as four
first-order ones, by taking with P and F the two functions

    G  =  F' - F / r
    U  =  P' - P / r  -  M G

in which the derivative of the potential, which DESIGN 28.20's
second equation contains, does not appear:

    P'  =   P / r  +  M G  +  U
    F'  =   F / r  +  G
    G'  =  -G / r  +  L F / r^2  -  2 (E - V) P
    U'  =  -U / r  +  L (P - M F) / r^2

(The last line is DESIGN 28.20's second equation: differentiate the
definition of U, put in P'' from 28.20 and F'' from the third line,
and every term with V' cancels. With L = 0 it says that U vanishes
if it is regular, and the first three lines are then the Dirac
equation with kappa = -1 and Q = G / (2 c).) The potential enters
only through V at the point, as in the pair, so a potential with a
step (TODO R47) needs no special care.

    fourCoefficients (orb, energy, r, pot, matrix)
       # matrix(4,4): the right-hand sides above for the unknowns in
       #   the order P, F, G, U. Stop with a message if M <= 0.

    fourStartExponents (orb, exponents)
       # The two powers s of 28.20 with which P rises at a point
       #   nucleus. g = (atomicNumber / lightSpeed)^2.
       #   q(s) = [s(s-1) - L + g] [s(s+1) - L] - g s
       for start = l + 1, then l:
          s = start
          repeat at most 50 times:
             s = s - q(s) / q'(s)        # Newton's method
             until the change is below 1e-14
          stop with a message if it has not settled
       # (Tried 2026-12-24 for Z = 1 to 130 and l = 1 to 3: four or
       #   five steps, and the two roots found are the two largest.)

    fourStart (orb, s, rInner, y)
       # The solution of power s at the radius rInner, scaled so
       #   that it holds no large or small number:
       a = -( s (s + 1) - L ) / (2 atomicNumber)
       y = ( a,  rInner,  s,
             ( a (s - 1) - atomicNumber s / (2 lightSpeed^2) )
             / rInner )
       # P = a r^s, F = r^(s+1), G = s r^s and U = [...] r^(s-1),
       #   each divided by rInner^s.

    fourTail (orb, energy, which, r, rInf, pot, y)
       # The two admissible solutions far out (28.20), at radius r.
       k = decayRate(energy);  M from pot
       which = 1:  P = exp(-k (r - rInf))
                   F = -2 energy P / k^2
                   G = -k F - F / r
                   U = -k P - P / r - M G
       which = 2:  P = 0
                   F = (r / rInf)^(-l)
                   G = -(l + 1) F / r
                   U = -M G

    smallShare (orb)
       # The part of an orbital that is in its small component, as
       #   a fraction of the whole, for an orbital whose P^2
       #   integrates to one:
       S = gridIntegral( [ G^2 + L F^2 / r^2 ] / (4 lightSpeed^2) )
       return S / (1 + S)

`smallShare` is the quantity `basisContract` records as
`small_weight` (`contractResults.f90`: the small coefficients
through the kinetic matrix, over 2 c^2, for a solution whose large
and small parts together have norm one).

**54.20.6 Carrying two solutions along the grid**
(`atomOrbital.f90`, new routines beside those of 54.8). The work
arrays are `outFour(point, 4, 2)` and `inFour(point, 4, 2)` with
slope arrays of the same shape: point, which of P, F, G, U, and
which of the two solutions.

    startFour (orb, energy, spin)
       # Points 2..5 of both outward solutions; point 1 is zero.
       rInner = startShrink * min(r_2,
                   atomicNumber / (2 lightSpeed^2))
       for each of the two exponents:
          y = fourStart(s, rInner)
          carry y to points 2, 3, 4, 5 exactly as startAtNucleus
             carries the pair: classical Runge-Kutta in t = ln(r),
             steps of at most startLogStep, dy/dt = r * matrix * y,
             with potentialInside for the potential
          store values and slopes

    stepFourOutward (k), stepFourInward (k)
       # The Adams-Moulton formula of 54.8 for four unknowns: the
       #   "known" part is formed for each of the four functions,
       #   and the four linear equations
       #      (identity - w matrix) y(k+1) = known       (outward)
       #      (identity + w matrix) y(k-1) = known       (inward)
       #   are solved by solveFour, for each of the two solutions.

    solveFour (matrix, rhs, solution)
       # Four linear equations by elimination with exchange of
       #   rows (the row with the largest entry in the column is
       #   used); stop with a message if a pivot is zero.

    separate (values, slopes, k, first, last)
       # Keep the two solutions from growing alike. The equations
       #   are linear, so any mixture of two solutions is a
       #   solution, and so is any mixture of their stored values
       #   and slopes at all points.
       j = the one of P, F, G, U for which
           |y1_j(k)| / ( |y1_j(k)| + |y2_j(k)| ) is largest
       lambda = y2_j(k) / y1_j(k)
       for every point from first to last, values and slopes:
          solution 2 = solution 2 - lambda * solution 1

`separate` is called every `separateEvery` points in both
directions. It is needed coming inward: the first solution of
`fourTail` grows as exp(k r) toward the nucleus and the second only
as a power, so rounding would otherwise turn the second into a copy
of the first by the time the join is reached.

**54.20.7 The second stage** (`atomOrbital.f90`).

    joinDeterminant (orb, energy, spin, turnPoint, infPoint)
           -> value, and the scaled matrix
       startFour; stepFourOutward for k = 5 .. turnPoint - 1
       fourTail for both solutions at infPoint .. infPoint - 3,
          with their slopes
       stepFourInward for k = infPoint - 3 down to turnPoint + 1
       matrix(4,4): columns  out1, out2, -in1, -in2  at turnPoint,
                    rows P, F, G, U
       divide each column by its largest |entry|, then each row
       value = determinant of the matrix (by elimination)
       # Dividing by positive numbers keeps the sign. `separate`
       #   adds a multiple of one column to another, which changes
       #   no determinant.

    refineScalar (orb, spin, turnPoint, infPoint)
       # orb.energy is the energy the pair found. turnPoint and
       #   infPoint are those of the pair's last trial and are NOT
       #   changed during this search, so that the determinant is
       #   one continuous function of the energy.
       e0 = orb.energy;  d0 = joinDeterminant(e0)
       step = refineFirstStep * |e0|
       repeat:
          for sign = -1, +1:
             e1 = e0 + sign * step
             if e1 >= energyCeiling: skip this sign
             d1 = joinDeterminant(e1)
             if d1 * d0 <= 0: bracket = (e0, e1); leave both loops
          step = 2 * step
          stop with a message if step > refineLimit * |e0|: no
             energy of the averaged equation was found near that
             of the pair; the message names the orbital
       halve the bracket, keeping the half across which the
          determinant changes sign, until its width is at most
          energyTolerance * max(1, |energy|)
       energy = the middle;  joinDeterminant(energy)

       # The mixture. Four numbers m1..m4, not all zero, with
       #   m1 out1 + m2 out2 = m3 in1 + m4 in2 at turnPoint:
       mixture = nullVector(scaled matrix), each entry then
                 divided by the factor its column was divided by
       P, F, G, U at points 2..turnPoint    = m1 out1 + m2 out2
       at points turnPoint+1..infPoint      = m3 in1 + m4 in2
       zero beyond infPoint
       mismatch = largest over P, F, G, U of
                  | (m1 out1 + m2 out2) - (m3 in1 + m4 in2) |
                  at turnPoint, over the largest of the four terms
       stop with a message if mismatch > joinTolerance

       # The guard against the wrong orbital.
       numNodes = sign changes of P between points 2 and infPoint,
                  counting only points where
                  |P| > nodeFloor * (largest |P|)
       stop with a message if numNodes /= n - l - 1; it names the
          orbital and both counts

       largeNorm = gridIntegral(P^2)
       divide P, F, G, U by sqrt(largeNorm); reverse all four signs
          if P at its first point above nodeFloor is negative
       orb.largeFn = P;  orb.pseudoFn = F
       orb.secondFn = G / (2 lightSpeed)
       orb.probability = P^2
       orb.energy = energy
       orb.smallWeight = smallShare(orb)

    nullVector (matrix) -> vector
       # For a 4 by 4 matrix whose determinant is zero to rounding:
       #   eliminate with exchange of rows AND columns (the largest
       #   remaining entry is the pivot each time); after three
       #   steps set the unknown of the last column to 1 and solve
       #   back for the other three; undo the exchange of columns.

    solveOrbital (orb, spin)        # 54.8, with this at its end
       ... the search of 54.8, which leaves the pair's solution,
           normalized by largeNorm, in orb ...
       if the kind is kindKoellingHarmon, or kindScalar with l = 0:
          orb.smallWeight = 1 - largeNorm / joinNorm
       if the kind is kindScalar and l > 0:
          refineScalar (orb, spin, turnPoint, infPoint)
       if the kind is kindDirac:
          orb.smallWeight = 1 - gridIntegral(largeFn^2)
       # schroedinger: zero, as buildOrbitalList left it.

For a `scalar` orbital `secondFn` is G / (2c) whatever l is: for
l = 0 the pair's second function Q is that quantity (54.20.5), so
the orbitals file has one meaning for the column.

**The cost.** Each energy of the second stage carries four
solutions of four functions along the grid, about sixteen times the
work of one trial of the pair, and the halving takes some thirty
energies. A self-consistent uranium atom has eleven orbitals with
l > 0 and some fifty cycles. It is to be measured at the first run;
if it is too slow the halving is replaced by a method that uses the
size of the determinant and not only its sign, which this section
would then be amended to say.

**54.20.8 Measures and output** (amends 54.11, 54.12).

- `atomMeasures.f90`, the zero crossings (added 2026-12-24 after
  the first uranium run, 54.20.12 item 7): a change of sign of P
  is counted, for `num_nodes` and `node_radii`, only between
  points at which |P| is above `nodeFloor` times its largest
  value, exactly as `refineScalar` counts. For every equation; it
  changes nothing where P does not change sign in its far tail.
- The crossings that are passed over are kept (ruled 2026-12-25).
  With firstPoint and lastPoint the first and last grid points at
  which |P| is above the limit:

      numNodes, nodeRadii:          sign changes of P between
                                    firstPoint and lastPoint
      numTailNodes, tailNodeRadii:  sign changes of P between point
                                    2 and firstPoint, and between
                                    lastPoint and practicalInfinity

  Both new fields are in `type orbital`. The record gains
  `num_tail_nodes` and `tail_node_radii` after `node_radii` in each
  `[[orbital]]`. The limit was raised to 2e-10 in the same ruling,
  so that no crossing of the tail is taken for a node: in uranium P
  beyond such a crossing reaches 5e-12 of its peak at most (3p),
  and the limit is 40 times that.
- `atomMeasures.f90`: the lines that compute `smallWeight` are
  removed; the solver sets it (54.20.7). Every other measure is
  taken from `orb.probability` as now, which for `scalar` and
  `koelling_harmon` is now P^2.
- `atomOutput.f90`, the record: `probability` in `[measures]` is
  "large and small parts together" for `dirac` and "large part
  alone" for the other three. (It is written as the first for every
  equation today, which is wrong for `schroedinger`.)
  `reference_only` is true if the functional is a reference
  functional or the equation is `koelling_harmon`, and a new entry
  `reference_equation` (true or false) says which.
- `writeTestNote`: a third note, for `koelling_harmon`: the
  equation is a reference, no potential file is written, and a
  basis is made with `scalar`. The record's first line is the
  `# NOTE:` comment for it as for the two test switches.
- The log's table of orbitals and the orbitals file do not change
  their layout.

**54.20.9 Seam inventory.** What the new code takes from the code
that exists, read in the source on 2026-12-24:

- **`orb.energy` at entry to `refineScalar`:** the pair's converged
  energy, set by the search of `solveOrbital`.
- **`turnPoint`:** found in `trial`, where it is a local variable
  today; it becomes an output of `trial`.
- **`infPoint`:** already an output of `trial`.
- **The potential at a grid point:** `totalPotential(i, spin)` of
  `atomRadialEq.f90`, unchanged.
- **The potential inside point 5:** `potentialInside(r, spin)` of
  `atomOrbital.f90`, unchanged; `startFour` uses it as
  `startAtNucleus` does.
- **`radialPoints`, `radialPoints2`:** `O_RadialGrid`; the second
  is dr/di, which turns a derivative in r into a slope in the point
  number, as in `slopesAt`.
- **The Adams-Moulton weights:** the parameters `amNew` and
  `amBack0` to `amBack3` of `atomOrbital.f90`, reused.
- **`orb.probability`:** written by `trial` today; for `scalar`
  with l > 0 it is written again by `refineScalar`.
- **The density:** `densityFromOrbitals` of `atomPotential.f90`
  reads `orb.probability` and nothing else of the orbital; it does
  not change.
- **`orb.smallWeight`:** computed in `atomMeasures.f90` today and
  set to zero in `buildOrbitalList`; the computation moves to the
  solver.
- **`orb.secondFn`:** read by `writeOrbitalsFile` and, for
  `schroedinger` only, by `kineticAndNuclearEnergy`. Its meaning
  for `scalar` is stated in 54.20.7.
- **The work arrays:** allocated in `prepareArrays` on first use;
  the four new ones are allocated there, for `scalar` only.
- **`writePotential`:** set once in `readAtomInput` and read by
  the main program; it gains the third condition.
- **`isReferenceOnly(functionalName)`:** of `O_AtomXC`, read by
  `writeRecordFile`, where it is joined with
  `isReferenceEquation`.

Nothing in `atomPotential.f90`, `atomGrid.f90`, `atomXC.f90` or the
main program's cycle changes.

**54.20.10 Tests** (amends 54.14). The NIST numbers are those of
the pages named in DESIGN 28.14, copied 2026-12-24 into the test
file with the address.

19. `test_scalar_matches_basis_contract_on_a_bare_nucleus`. One
    electron, `BARE_NUCLEUS_TEST 1`, `scalar`, Z = 26 and 92, the
    orbitals 2p, 3d and 4f: against `basisContract` with `scalar`,
    no fitted potential, no cut-off on the nucleus and the 40
    Gaussians of its own one-electron test: to 1e-6 of the energy.
    (The equations of 54.20.5 solved by another method gave 1e-7:
    DESIGN 28.20.) This is the test that the four equations are
    the averaged problem.
20. `test_against_nist`. Silicon and iron with `vosko-wilk-nusair`
    and B = 100; `schroedinger` against the tables' LDA, `dirac`
    against RLDA and `koelling_harmon` against ScRLDA, the last
    two with `EXCHANGE_RELATIVISTIC 1`: the total energy and every
    orbital energy to 5e-6 Hartree (measured: 1.1e-6 or better).
    Uranium is left to the checks by hand because the tables' speed
    of light differs from ours.
21. `test_reference_equation_writes_no_potential`. The silicon
    `koelling_harmon` run of test 20: no `numericalPot.dat`; the
    record has `reference_only` and `reference_equation` true and
    begins with the note. And `basisContract` given
    `EQUATION koelling_harmon` stops with a return code that is not
    zero.
22. `test_scalar_density_is_the_large_part`. Silicon `scalar`: the
    record's `probability` is "large part alone"; from the orbitals
    file, the integral of the square of the first column of each
    orbital is 1 to 1e-8; `small_weight` of every orbital is
    between 0 and 1e-2; the charge is conserved as in test 10.

Changed:

- Test 13 (54.19 item 1): the core 2p tolerance returns from 1e-4
  to 1e-5 Hartree. Measured with a prototype of 54.20.5 to 54.20.7
  on the grid: 5.7e-7.
- Test 11: the comparison of the `scalar` 2p small weight with its
  two Dirac partners is kept if the first run confirms it. The
  quantity is no longer computed the same way for the two
  equations, and whether it still lies between them is not known
  until then.
- Test 13, the mean radius of the core orbitals: the tolerance
  goes from 1e-4 to 5e-4 of the radius. Found at step 1 (54.20.12
  item 4): the two programs no longer mean the same thing by the
  mean radius of a `scalar` orbital. Measured: 1.9e-4.
  SUPERSEDED 2026-12-25: `basisContract` now records the mean
  radius of the large part as well (PSEUDOCODE 51.9). Test 13
  compares `atomRSCF`'s mean radius with that entry, and the
  tolerance returns to 1e-4.
- Test 22 gains: every `scalar` orbital of silicon has
  `num_tail_nodes` equal to 0 or 1 and `num_nodes` equal to
  n - l - 1; the `schroedinger` and `dirac` orbitals have no
  crossing of the tail.
- A test of `basisContract` (in its own file): `mean_radius_large`
  equals `mean_radius` for `schroedinger` to rounding; for `scalar`
  and `dirac` the two differ by less than 1e-3 of the radius, and
  in the core and the minimal basis it is the larger of the two.
  (Not in every function: silicon's unoccupied 3d of j = 5/2 goes
  the other way by 5e-7, found when the test was first run.)
- The refusals of test 14: the message for a wrong `EQUATION`
  names four values.
- `DEFAULT_SETTINGS` and the tests that loop over the equations
  (8, 10, the scalar-between-partners test) keep `scalar` and do
  not add `koelling_harmon`, which has tests 20 and 21.

By hand afterwards, into DESIGN 28.14: the chain of check 4 again
for iron and uranium with `scalar`; expected from the prototype,
iron 2p within 1e-4 and uranium 2p within 3e-4 of `basisContract`
(they were 2e-3 and 5.4).

**54.20.11 Order of work.**

1. The name, the input, the two norms, `probabilityAt` as P^2 for
   the pair, `smallWeight` in the solver, the record and the note
   (54.20.2 to 54.20.4 and 54.20.8), with `scalar` still solved by
   the pair alone. Tests 20, 21 and 22 pass at this step, and it
   is the point at which the NIST scalar tables are first met by
   the repository's own code.
2. The four equations and the second stage (54.20.5 to 54.20.7).
   Tests 19 and 13, and every earlier test of `scalar`.
3. The checks by hand, DESIGN 28.14, and TODO R49 and R50.

Builds and runs as 54.15 says: `jobs/claude/atom_rscf/`.

**54.20.12 Found while preparing this subsection.** The method was
tried before it was written, in `jobs/claude/atom_rscf/scalar_avg/`
(`grid_proto.py`: the four equations by the Adams-Moulton formula
on the program's own grid, in the potentials of the silicon, iron
and uranium atoms of step 6). It tried the equations, the two
starts, `separate`, the determinant and the search for the energy.
It did NOT try the mixture, `nullVector`, the count of nodes or the
normalization, which are specified here without having been run.
Three things came of it.

1. It works as stated: with B = 50, 100 and 200 the iron 2p energy
   changes by 1e-7, and with `separate` called every 10 or every 40
   points not at all.
2. **The fit of the potential matters far more for `scalar` p
   orbitals than for any other.** In the potential on the grid the
   iron 2p energy is -25.623320; in the 30-Gaussian fit of that
   potential, which is what `basisContract` is given, the same
   method gives -25.623418, and `basisContract` with a long list of
   Gaussians gives -25.623418 too (they agree to 1e-8). So 9.7e-5
   Hartree is the cost of the fit for this orbital. For the two
   Dirac 2p orbitals of iron in the same fit it is 1e-7. The fit
   is poorest closest to the nucleus (0.1 Hartree at the first grid
   points), and the averaged equation, unlike the others, has a
   solution for l > 0 that rises there one power of r more slowly.
   It is the reason for the 1e-4 expected of iron above, and it
   bears on how well the potential must be fitted near the nucleus
   when `scalar` is the equation of the chain. Not pursued here.
3. A run with `vosko-wilk-nusair` writes a potential file today,
   although DESIGN 28.8 says that no basis is to be made with it
   (it leaves the refusal to the driver that does not exist yet).
   DESIGN 28.20 says that a `koelling_harmon` run is a reference
   "in the sense of 28.8" and writes no potential; the two
   reference kinds therefore differ in this, and 54.20.3 follows
   28.20 for the equation and leaves the functional as it is.

Found while coding step 1 of 54.20.11 (2026-12-24); written after
the code and not read by the programmer:

4. **The mean radius of a `scalar` orbital now means two things
   along the chain.** `atomRSCF` takes every measure of reach from
   the probability, which for `scalar` is now P^2 alone.
   `basisContract` computes `mean_radius` from both parts of a
   solution that is normalized with both (`contractResults.f90`,
   read 2026-12-24), for every equation. For the silicon 2s the
   two differ by 1.9e-4 of the radius, where the fit and the list
   of Gaussians cost 3e-6. The small part lies closer to the
   nucleus than the large part, so leaving it out moves the mean
   outward. Test 13's tolerance is widened for it. Whether
   `basisContract` should report the measure for the large part
   alone when the equation is `scalar` is the programmer's to rule
   (TODO R50): it does not touch the basis functions, which are
   the large part already. RULED 2026-12-25: `basisContract`
   reports both numbers, and the one of the large part alone is
   used for decisions for the time being (DESIGN 25.8).
5. The small weight needs no such care. The pair's own measure,
   1 - largeNorm / joinNorm, agrees with what `basisContract`
   records for the silicon core orbitals to four figures (1s
   2.442e-3 in both), and test 11's comparison with the two Dirac
   2p orbitals still holds at step 1.

Found in steps 2 and 3 of 54.20.11 (2026-12-24,
`jobs/claude/atom_rscf/step2/`); written after the code and not read
by the programmer:

6. **The second stage works as specified,** the parts that the
   prototype had not tried included (the mixture, `nullVector`,
   the count of zero crossings, the normalization). In the
   potential of one finished run the Fortran and the prototype,
   which share nothing, give the same energies: iron 2p, 3p and 3d
   to 1e-11 Hartree; uranium 3d, 4f, 5f and 6p to 1e-10, and
   uranium 2p to 9e-7 (1e-9 of the energy; the two start the
   solution at the nucleus with different care, and that orbital is
   the one that feels it, TODO R51).
7. **P of a `scalar` orbital with l > 0 changes sign once in its
   far tail.** Uranium 3p at 1.7 Bohr, 5p at 8.9, 6p at 30.5, each
   where |P| is below 1e-10 of its peak. It is a property of the
   averaged equation and not rounding: far out F does not die
   exponentially but as r^(-l) (it obeys F'' = L F / r^2 where P
   has gone), and the term of the P equation that holds V' feeds a
   little of that into P; where the exponential tail of P has
   fallen below it, the sum can pass through zero. `refineScalar`
   does not count it (`nodeFloor`), but `atomMeasures.f90` did, and
   the record gave uranium 3p two zero crossings. Hence the
   addition to 54.20.8. A list of Gaussians cannot show this tail
   at all, so `basisContract` has no such crossing.
8. **Item 2 above is wrong as a general statement.** In the
   potentials of the new runs the fit costs the iron 2p 2.1e-6
   Hartree and the 3p 1.7e-6 (silicon 2p 2.7e-7), not 1e-4. The
   9.7e-5 of item 2 was measured in the potential of step 6, whose
   density still held the small parts. Why the fit of that
   potential cost a p orbital fifty times more has not been looked
   into, and no longer bears on the chain.
9. **The cost.** Silicon and iron: no change that can be seen (39
   and 40 cycles, the atom done in seconds). Uranium: 48 seconds
   for 48 cycles, where the pair alone took 10. The halving stays.
10. **`gaussFit` failed on the new uranium potential:** after
   twelve minutes it wrote a fit with a negative exponent
   (-1.0e-10) and reported success; `basisContract` refused the
   file. This is the defect of TODO R37, and it is why the chain
   of check 4 could not be repeated for uranium. The uranium
   `scalar` orbitals are therefore checked against the prototype
   only (item 6).

**54.20.13 Things a coder could get wrong.**

- Using P^2 as the weight under `energyStep`. The search still
  converges, slowly; nothing fails. `joinNorm` is the old weight.
- Changing `turnPoint` or `infPoint` between energies of the
  second stage. The determinant then jumps and the halving can
  close on a jump.
- Forgetting the slopes in `separate`. The next Adams-Moulton step
  then mixes a new solution with the history of the old one.
- Scaling the mixture by the wrong factors: `nullVector` works on
  the matrix whose columns were divided, so each entry of its
  result is divided by its own column's factor, not multiplied.
- Starting the second outward solution with P = 1. For the
  exponent near l the value of a is small and can be zero; F is
  the function that is set to a fixed size there.
- Counting a node in the far tail, where P is the difference of
  two numbers that have both died away. Hence `nodeFloor`.
