### 54.18 Found in step 5 (2026-12-24)

The self-consistent cycle ran correctly the first time it was run:
silicon converges in 39 cycles with each of the three equations, in
under a second. Tests 8 to 11 and 15 to 18 are written and pass.
Three things differ from 54.14.

1. **Test 9, the tolerances against `atomSCF`.** 54.14 asks for 1e-6
   Hartree on the orbital energies and on the potentials. A correct
   program misses both, and the cause is the reference. With the
   third grid number doubled from 50 to 100, the silicon energies of
   `atomRSCF` move by at most 6e-8 Hartree; those of `atomSCF` move
   by up to 4.8e-6, toward `atomRSCF`'s. The shipped results were
   made at 50. Measured against them: energies within 4.6e-6,
   potentials within 1.2e-5. The test allows 1e-5 and 2e-5, with
   this reason written beside the two numbers. The runs are in
   `jobs/claude/atom_rscf/si_first/`.
2. **Test 9, where the potentials are compared.** The functionals of
   `O_XCFunctionals` and of `O_AtomXC` return zero where the density
   is below `smallThresh`, 1e-8 electrons per cubic Bohr (the
   contract of ARCHITECTURE 18.2). `atomSCF`'s functional has no
   such cut. At that density the exchange-correlation potential is
   still about -0.0038 Hartree, so the potential of `atomRSCF` has a
   STEP of that size where the density crosses 1e-8: at 12.9 Bohr
   in silicon. Shown by building a copy with the cut lowered to
   1e-40 (`jobs/claude/atom_rscf/nothresh/`): the potential beyond
   12.9 Bohr then agrees with the shipped one to 1.3e-8, and the
   orbital energies fall by about 4e-7 Hartree. The test compares
   the potentials inside that radius and checks the size and sign of
   the step outside. Whether the atom should have this step at all
   is a question for DESIGN 28.8 and 29, not settled here: TODO R47.
3. **Tests added beyond the list:** the energy of the scalar 2p and
   3p lies between those of the two Dirac partners; the charges of
   the core and valence densities are 10 and 4; test 18 also checks
   that an ordinary run does write the potential.

Measured in test 8: each doubling of the speed of light divides the
relativistic shift of every silicon orbital energy by between 4.004
and 4.060 at the first step and between 4.0000 and 4.0009 at the
last. Test 13 (with `gaussFit` and `basisContract`) and the checks
made by hand are step 6 and are not done.

