### 54.19 Found in step 6 (2026-12-24)

The runs are in `jobs/claude/atom_rscf/step6/`; the numbers are in
DESIGN 28.14. Nothing in `src/atomicBasis/` was changed. Four things
bear on this section.

1. **Test 13 as written in 54.14 cannot pass, for two reasons that
   are not faults of `atomRSCF`.** It is written instead as follows.
   Silicon `scalar`: `atomRSCF`; `gaussFit` with the potential file
   on its standard input; `basisContract` with `EQUATION scalar` and
   the shipped silicon list, in the fit. Then, against the grid:
   - the core s orbitals (1s, 2s): energy to 1e-3 Hartree, mean
     radius to 1e-4 of the radius (measured 2.5e-4 and 3e-6; the
     energy is what the 30-term fit of the potential costs);
   - the core 2p: energy to 1e-4 Hartree (measured 2.9e-5, which is
     item 2 below and not the fit: with the other two equations it
     is 6e-7);
   - the valence orbitals (3s, 3p): energy to 1e-2 Hartree, and the
     mean radius of the basis SMALLER than the grid's by less than
     10% (measured 4.6e-3 Hartree and 6.8% for 3p). This is the
     Gaussian list, whose smallest exponent of 0.12 cannot follow
     the tail; the same numbers appear with all three equations. The
     1% of 54.14 would be a test of the list, which is not this
     program's.
   The test takes about 45 seconds, nearly all of it `gaussFit`.
2. **`scalar` is not the same equation in the two programs.**
   `atomRSCF` solves the equation of Koelling and Harmon (54.7);
   `basisContract` solves the Dirac problem with the matrix W
   averaged over the two j (PSEUDOCODE 51). DESIGN 28.2 says the two
   agree. They agree for l = 0 and differ for l > 0, by an amount of
   fourth order in Z/c. One electron and a bare nucleus, 2p:
   3.5e-3 Hartree at Z = 26 and 6.6 Hartree at Z = 92, where the
   Schroedinger and Dirac equations of the two programs agree to
   1e-7 of the energy. In the atoms: silicon 2p 2.9e-5, iron 2p
   2.0e-3. Not settled here; it is a question for DESIGN 25.4 and
   28.2 (TODO R49).
3. **The density of `scalar`.** `atomRSCF` builds it from the large
   and small parts together (54.7, DESIGN 28.2). The NIST tables
   build it from the large part alone. With that one change, in a
   copy that is not in the repository, `atomRSCF` gives the NIST
   scalar tables to 1e-6 Hartree; as designed it differs from them
   by 4.8e-3 Hartree in the 1s energy of silicon and 6.3 Hartree in
   that of uranium. Which density the chain wants is a question for
   DESIGN 28.2 (TODO R50).
4. **The grid and a heavy nucleus.** With the default grid the
   relativistic uranium atom is not converged to the 1e-6 Hartree
   of 54.14: orbital energies move by 4e-5 and the total energy by
   1.4e-3 when B is doubled, and by another 8e-6 and 2e-4 when it is
   doubled again. Silicon moves by 6e-8 in all three equations, and
   uranium with the Schroedinger equation by 7e-6. The cause is not
   established (TODO R51).

