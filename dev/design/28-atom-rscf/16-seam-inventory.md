### 28.16 Seam Inventory

Every quantity the program takes from, or hands to, existing code.

Consumed:

- **The input file.** Written by hand under `jobs/claude/` until the
  driver exists (TODO R24). Read through `readLabel` and `readData`
  of `O_ReadDataSubs`. Two files at the top of `src/` hold a module
  of that name; `atomRSCF` compiles `src/readDataSerial.f90`, the
  one `atomSCF`, `gaussFit` and `basisContract` compile.
- **The grid.** `setupRadialGrid(atomicNumber)` of `O_RadialGrid`
  takes Z as a real number and reads three module variables that
  the caller must set first: `radialMaxDist`, `aaWhatever` (A) and
  `bbWhatever` (B). It sets `numRadialPoints` and allocates and
  fills `radialPoints` (r_i), `radialPoints2` (dr/di) and
  `radialIntFactors`. `atomRSCF` uses the first two arrays and the
  count, and computes its own integration weights; it does not use
  `radialIntFactors`, whose pattern takes no care of the two ends.
  The module's comments are replaced by the description of 28.4
  (ruled, 28.18 item 4). No statement and no name in it changes,
  so `atomSCF` and `contract`, which also compile it, are
  unaffected; that they still build and that `atomSCF` still gives
  the shipped silicon potential is the check.
- **The functionals that have one coding.** From `O_XCFunctionals`
  (`src/xcFunctionals.f90`; ARCHITECTURE 18), which the engine also
  compiles and which the work of DESIGN 29 creates. Three routines
  are called, each a function of its arguments alone, with nothing
  to allocate or load:
  `ceperleyAlder` (total density and spin difference in; energy for
  each electron and the potential of each spin direction out),
  called with a spin difference of zero;
  `exchangeUnpol` (density in; exchange energy and potential out),
  used by the functionals coded in `atomRSCF`;
  `exchangeRelCorrection` (density and speed of light in; what the
  correction adds to the energy and to the potential out), called
  with the speed of light `atomRSCF` solves its equation with.
  All are in Hartree, and all return zeros below the density
  `smallThresh` of `constants.f90` (10^-8). `atomRSCF` calls them
  once for each grid point after the first, in each iteration,
  where it forms the potential of the electrons. The file must
  exist before `atomRSCF` can be built.
- **c.** From `fineStructure` in `constants.f90`, which holds the
  fine-structure constant in units of 0.001, times
  `LIGHT_SPEED_FACTOR`. `basisContract` computes the same number
  inside `O_ContractData` (`contractData.f90`).
- **The names of the equations and of the nucleus model.** Declared
  today as constants inside `O_ContractData`.
- **kappa, j and the number of states.** From `O_AtomicLabels`
  (`src/atomicBasis/atomicLabels.f90`), written for both programs.

**One change to existing code follows from the last three.** The
names of the equations, the name of the nucleus model and the
computation of c move out of `O_ContractData` into a small module
of `src/atomicBasis/` that both programs compile, so that agreement
on them is a property of the build (ARCHITECTURE 17.2).
`basisContract` then takes them from there and behaves exactly as
before; its existing tests are the check. PSEUDOCODE 51 is edited to say
so before the source is touched.

Produced:

- **`numericalPot.dat`.** Read by `gaussFit` (`gaussFit.f90`):
  seven labels through `readData` in a fixed order
  (`COEFFS0_ALPHAS1`, `NUM_GAUSSIAN_TERMS`, `MIN_GAUSSIAN_ALPHA`,
  `MAX_GAUSSIAN_ALPHA`, `NUM_NUMERICAL_POINTS`, `RMS_RADIAL_WEIGHT`,
  `RADIAL_COEFF`), then that many lines from which it takes the
  first two numbers and ignores the third. With `COEFFS0_ALPHAS1`
  equal to 1 it lays its starting exponents out evenly in ratio
  between the smallest and the largest, then varies each exponent
  in turn by a pattern search, solving for the coefficients at
  every trial. Nothing keeps an exponent inside the starting range
  or positive (TODO R37).
- **`numericalRho.dat`.** Read by `makeBDB.py` and `makePotDB.py`
  for the potential database, which is not part of this work
  (ARCHITECTURE 17.10 item 8). The layout is kept so that nothing
  is closed off.
- **`atomRSCF.toml`.** No reader exists. Its first readers are the
  tests; later `basisContract` and the driver, which are to hold
  the basis to the statement of the physics (ARCHITECTURE 17.6;
  TODO R34 and R36). That enforcement is not designed here.

Points at these seams where an error would be silent:

1. **alpha_nuc must be the same number in three places:** here, in
   the fit (through the potential file) and in `basisContract.dat`
   (DESIGN 25.10 point 1). The record of each program holds the
   value it used.
2. **The unit of the potential file is Hartree.** `atomSCF` halves
   its Rydberg potential on the way out; `atomRSCF` has nothing to
   halve. A factor of two here passes every check except 1 and 4.
3. **The first grid point, r = 0, is left out of the potential
   file,** and the count in the header is N - 1, as in `atomSCF`.

