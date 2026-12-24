### 54.17 Found while coding step 4 (2026-12-23)

Each entry is a place where the code differs from the sections above
or adds to them. They are set down here, and not worked silently into
the text above, so that they can be read as a list and accepted or
reversed one by one.

1. **Step 4 could not be tested without the rest of the program.**
   Tests 5 to 7, 12 and 14 run `atomRSCF` and read its record, so
   the main program (54.10), the measures (54.11), the potential
   (54.9) and the output (54.12) were coded with step 4. Step 5 is
   therefore the tests 8 to 11 and 15 to 18 and whatever they show;
   the self-consistent cycle is coded and has NOT been run or tested.
2. **54.8, the stop when practical infinity is within
   `minTailPoints` of the turning point.** The text says this means
   the orbital reaches the edge of the grid and that the message
   says to raise R_max. That cannot be the cause: the turning point
   is kept `minTailPoints` inside the grid, so when the tail never
   dies practical infinity is the last point and the test passes. The
   test fails only when the tail dies within a few grid points, and
   the message coded says that the third value of `RADIAL_GRID` is
   too small. An orbital that the grid cuts off is not stopped; it is
   reported by `cut_by_grid` in the record, as 54.12 has it.
3. **54.8, the join.** The text has the join moved one point inward
   if the inward function is zero at the turning point, and a stop
   if that happens twice. Coded: a stop, with a message, if the
   inward function is not positive there. It is positive for any
   potential in which a decaying solution exists.
4. **54.7.** `energyStep` takes no orbital argument (it needs none).
   Two routines are added: `chooseEquation`, called once by the main
   program, which turns the name of the equation into a whole number
   so that the routines called at every grid point compare numbers
   and not words; and `startsAsPower`, true for the two relativistic
   equations, which is the one question `O_AtomOrbital` asks about
   the equation.
5. **54.3.** `abortRun` and `orbitalLabel` ("2p", "2p(3/2)") are
   routines of `O_AtomRSCFData`, as `abortRun` is of
   `O_ContractData`.
6. **54.9.** `allocateGridArrays` is added. `densityFromOrbitals`
   passes over an orbital that is not bound. For the kinetic energy
   of an s orbital the integrand does not vanish at the nucleus, and
   point 1 is given the value of the straight line through points 2
   and 3.
7. **54.11.** The measures of the three densities are held in
   variables of `O_AtomMeasures`, not of the data module. The peak
   is refined by a parabola drawn against the point number, and the
   formula of the grid turns the fractional point number into a
   radius.
8. **54.12.** The measures of an orbital are written in the record
   only when the final pass was made; a run that stops for an
   orbital that is not bound, or does not converge, writes the
   energies it has and no measures. Text values of the record are
   rebuilt from letters, digits, space, hyphen and underscore. The
   note of a test run is the first line of the record and, in the
   log, follows the echo of the input, which the reader has written
   by then.
9. **54.13.** `readDataSerial.f90` needs no `writeData.f90` beside
   it. `atomXC.f90` is listed before `atomInput.f90`, which uses it.
10. **54.14.** The one-electron tests use R_max = 400 / Z, since
    every length of such an atom goes as 1 / Z; A and B are 5 and 50.
    Test 14 has 32 cases and one test that its good input runs. The
    closed form of the Dirac energy is imported from
    `test_basis_contract.py`, not coded again. Largest differences
    measured, as a fraction of the size: Schroedinger energy 2.1e-9
    (limit 1e-8), mean radius 1.8e-8 (1e-7), Dirac energy 4.9e-9
    (1e-7), scalar against Dirac for s 2.6e-10 against the closed
    form (the two agree with each other to 1e-10).
11. **What the tests of step 4 do not reach**, shown by breaking a
    copy of the source under `jobs/claude/atom_rscf/mutation/`: the
    rule for the first interval of `runningIntegral` (every function
    integrated so far vanishes at the nucleus), and the relativistic
    term of `decayRate` (the start of the tail is forgotten on the
    way in, as intended). And nothing yet tests a `scalar` orbital
    with l > 0; tests 8 and 11 will.

