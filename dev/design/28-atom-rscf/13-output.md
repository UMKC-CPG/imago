### 28.13 Output

Five files. The program refuses to overwrite any of them, as
`atomSCF` and `basisContract` do.

**`numericalPot.dat`**, the potential for `gaussFit`, in exactly the
layout `atomSCF` writes, since `gaussFit` is used unchanged: seven
labelled settings, then one line for each grid point after the
first, holding r, the potential to be fitted, and the whole
potential. The potential to be fitted is

    V_fit(r) = V(r) + Z exp(-alpha_nuc r^2) / r

that is, the whole potential with the short-range part of the
nuclear attraction taken out. What is left is smooth at the nucleus
and can be fitted by Gaussians; `basisContract` and the engine put
the short-range part back in closed form (DESIGN 25.5). `atomSCF`
does the same. *One difference:* with a charged shell, `atomSCF`
also takes out a share of the shell's potential, which nothing
later puts back. Here the shell's potential stays whole inside
V_fit.

**`numericalRho.dat`**, in the layout of `atomSCF`: r, half the
radial density, the same half again, and the whole. The two halves
are the spin-down and spin-up columns of the old file.

**`numericalOrbitals.dat`**, new: for every orbital a header line
(n, l, twice j, the number of electrons, the energy) followed by one
line for each grid point with r, P and the second function. No
program reads this file yet; its first reader will be the test that
compares it with `basisContract` (check 4), and its layout is free
to change until then.

**`atomRSCF.toml`**, the record, read with `tomllib` by tests and
scripts (ARCHITECTURE 13). It holds:

- *the statement of the physics* of ARCHITECTURE 17.6: equation,
  functional, whether exchange is corrected, the spin treatment
  (`equal`), the nucleus model and cut-off, the speed of light used,
  the shell, and every orbital with its electrons;
- the grid numbers and the number of points; the fit settings;
- whether the atom converged, in how many iterations, the last
  change of the potential, and the integrated charge;
- the terms of the total energy (28.10);
- for every orbital, the measures of 28.11;
- for the density, the measures of 28.11.

**`atomRSCF.out`**, the log, for a person: the input as read, one
line for each iteration (the change of the potential, the mixing
factor, the integrated charge and its difference from the number of
electrons), and the final tables.

