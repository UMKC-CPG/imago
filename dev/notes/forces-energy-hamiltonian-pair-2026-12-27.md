# Is the Hamiltonian the Derivative of the Reported Energy?

Date: 2026-12-27. Covers the discussion and measurements of
2026-12-25 to 2026-12-27. A working note: nothing here is binding.
It records the first topic of the theory discussion that follows
VISION Goal 10 (forces and stress), so that the DESIGN of the force
can cite where its starting assumption was tested. Decisions the
programmer made are marked DECIDED; everything else is observation
or proposal.

Lengths are in Bohr and energies in Hartree throughout. The scripts,
their outputs and the runs are under
`jobs/claude/force_matched_pair/`.

## 1. The Question

Imago computes two things separately: the total energy it reports
(`scfEnergy.F90`) and the potential it puts into the Hamiltonian
(`scfElecStatPot.F90`, `scfExchCorrPot.F90`). Nothing in the program
makes one the derivative of the other.

The self-consistent cycle stops where the wave functions of the
Hamiltonian reproduce the density the Hamiltonian was built from. It
does not look at the energy to decide where to stop.

- If every Hamiltonian matrix element equals the derivative of the
  reported energy with respect to the matching element of the
  density matrix, the place where the cycle stops is also where the
  energy is stationary. A small rearrangement of the density then
  costs no energy at first order, and a force needs only the
  explicit dependence of the energy on the atomic positions. It
  never needs to know how the density responds when an atom moves.
- If the two are not such a pair, the response of the density
  contributes to the force, and finding it is a much larger
  calculation.

"Exact pair" below means the first case.

## 2. What the Condition Is in Imago

The energy depends on the density matrix by three routes: the
kinetic energy from the wave functions, the attraction of the
valence electrons to the Gaussian-screened nuclei from the wave
functions (`nucPotTrace`), and the fitted valence charge
coefficients q. The coefficients are a least-squares fit in the
plain overlap S of the potential's Gaussians, followed by a
correction that makes the fit hold exactly the right number of
electrons.

The first two routes are an exact pair with the Hamiltonian by
construction: the same integrals appear in both. For the third,
write g for the derivative of the energy with respect to each
coefficient of q, and p for the integrals, against each Gaussian, of
the potential that the code then fits. The fitted potential is
S^-1 p, and the pair is exact when

    g = p        for every Gaussian.

## 3. What Reading the Code Showed

- **Electrostatic energy.** `sumElecStatEnergy` counts every
  interaction between two charges as one half from each side, and
  every interaction that involves the valence charge receives a
  total weight of one. Its derivative is p provided the two halves
  are numerically equal. They are computed by different routes
  (real-space sum against reciprocal-space sum; the nuclei as point
  charges in one half and as the sharpest fitting Gaussian in the
  other), so equality is to the accuracy of those routes.
- **Electron-count correction.** `fitValenceCharge` adds a multiple
  of the least-squares fit of a constant. Differentiating the energy
  through that step gives a term the Hamiltonian does not contain:
  (the average of the fitted potential) times (the fit of a
  constant). Were the fit of a constant exact, the term would shift
  every eigenvalue alike and change nothing. It is not exact.
- **Exchange-correlation energy.** The energy is
  q . S . Smesh^-1 . (mesh integrals of the energy for each
  electron), with Smesh the overlap as the mesh integrates it. If
  Smesh equals S, the fit of the energy for each electron drops out,
  the energy is the plain mesh sum of (energy for each electron)
  times (fitted density), and for a functional of the density alone
  the pair is exact. The departure is therefore governed by how far
  Smesh is from S.
- **PBE.** The potential holds second-derivative terms that equal
  the derivative of the energy only after an integration by parts,
  which a mesh satisfies approximately. Not measured.
- **Darwin correction, exchange-correlation part.** Not an exact
  pair; DESIGN 16.14 already says so. Not measured.

## 4. The Two Overlap Matrices

Compared in existing setup files for silicon, quartz and water:

- Smesh is S times one constant, 3.987135, the same to seven digits
  in all three. A constant cancels, because it multiplies the mesh
  integrals as well.
- With the constant removed, every element agrees to five digits
  except those of the broadest Gaussian of a type. In silicon these
  differ by 1.5% on the diagonal and by 0.3% and 0.06% for the two
  nearest neighbours.

## 5. The Measurement

`matched_pair_check.py` repeats the arithmetic of the engine from
the files a finished run leaves in its scratch directory. It
reproduces the printed electrostatic and exchange-correlation
energies of each run to every printed digit, and the potential of
the last iteration to the convergence of the run. It then finds g by
finite differences and compares it with p. It is coded for the
Wigner functional without spin polarization.

Runs: `01_silicon_100`, `16_water_100` and `07_knbo3_100` of
`jobs/claude/makescfpot_step6/runs_6f`. (Runs made before the Wigner
functional was recoded under DESIGN 30 cannot be reproduced with
today's formula and were not used.)

To give each departure a size, the difference g - p was applied to a
real rearrangement of the density: the change of the fitted valence
charge between the first and the last iteration of each run.

| Run | Electrostatic | Exchange-correlation | Electron count |
| --- | --- | --- | --- |
| Silicon | 2.9e-11 | -8.2e-8 | -2.0e-5 |
| Water | 2.0e-5 | 5.0e-4 | 6.3e-3 |
| KNbO3 | -3.1e-6 | -4.6e-4 | 3.0e-4 |

For scale, the same rearrangement changed the fitted part of the
energy at first order by 1.8e-4 (silicon), 2.8 (water) and 3.0
(KNbO3).

- **Electrostatic: an exact pair.** g and p differ by a multiple of
  each Gaussian's integral, which is a constant shift of the
  potential (0.22 in silicon and KNbO3, 0.007 in water) and has no
  effect on a rearrangement that keeps the number of electrons. What
  is left is at most one part in 1e5 and may be rounding.
- **Exchange-correlation: off by a few parts in 1e4,** almost all of
  it in the broadest Gaussian of each type, as section 4 predicts.
- **Electron count: the largest in silicon and water.** The energy
  at stake is the average fitted potential (-0.79 for each electron
  in silicon, -0.33 in water, -0.81 in KNbO3) times the change in
  the number of electrons that the uncorrected fit misses.

## 6. What the Departures Are Worth as Forces

Water was run with one atom displaced by 0.02 either way, converged
to 1e-9 (`water_ref`, `water_h2_xp`, `water_h2_xm`, `water_o_yp`,
`water_o_ym`; `displaced_force.py`). The two hydrogens keep sharing
one potential type when one of them is moved.

| Displacement | Finite-difference force | Curvature |
| --- | --- | --- |
| Hydrogen 2 along x | +0.10646 | 0.556 |
| Oxygen along y | -0.06916 | 0.419 |

The energies are converged to about 1e-10, so the forces are good to
about 1e-8. They are the first reference numbers for VISION Goal 10.

The error of a force formula that treats the potential of the
Hamiltonian as the exact derivative of the energy:

| Departure | Hydrogen along x | Oxygen along y |
| --- | --- | --- |
| Electrostatic | 2.4e-6 (0.002%) | 6.9e-7 (0.001%) |
| Exchange-correlation | -3.9e-6 (0.004%) | -2.0e-4 (0.29%) |
| Electron count | -2.1e-2 (20.0%) | -1.4e-2 (20.2%) |

- The number of electrons that the uncorrected fit misses changes by
  0.064 for each Bohr the hydrogen moves.
- The two figures of 20% are not independent: both displacements are
  mostly a stretch of the O-H bond.
- These are upper estimates. The measured change of the fit holds
  the part that comes from the Gaussians riding on the atoms, which
  a force formula can compute, as well as the part that comes from
  the wave functions responding, which it cannot. The runs do not
  separate the two.

## 7. Conclusions

- A force made of explicit derivatives only is sound for the
  electrostatic part, and for water with a functional of the density
  alone it is sound for the exchange-correlation part.
- The electron-count correction cannot be ignored. Two ways to deal
  with it:
  1. Add the matching term to the potential: the average fitted
     potential times the correction vector the code already has. The
     pair becomes exact and the force needs nothing extra. Converged
     energies change slightly, and should fall, because the cycle
     would then be minimizing the energy it reports. This is a
     change to the SCF potential and touches every reference energy.
  2. Leave the potential as it is and add terms to the force. The
     part from the Gaussians riding on the atoms is computable from
     integrals the force needs anyway. The part from the response of
     the wave functions remains as an error of unknown size.
- DECIDED (2026-12-27): both ways are to be explored and compared
  for speed and for correctness before one is chosen.
- The exchange-correlation departure can be removed for functionals
  of the density alone by fitting the energy with the same overlap
  as the potential. Not decided; small in water.

## 8. Observations Made Along the Way

- **The energy surface.** At the experimental geometry of water,
  Imago's own energy pushes the hydrogen outward with 0.106. With
  the measured curvature, one step along that single coordinate puts
  the minimum about 0.19 further out. This is a rough figure from
  one coordinate, with the default basis and the Wigner functional.
  It means a comparison of forces with experimental bond lengths
  cannot separate an error in a force formula from the position of
  the code's own energy minimum; only a finite difference of the
  code's own energy can.
- **A probable slip in the PBE branch.** In
  `evaluateFunctionalOnMesh`, the call of `pbe96` for the core
  density passes `exchCorrRho(10,j)` as its last density argument
  where every other argument is `exchCorrRhoCore`. Not changed; not
  yet entered in `dev/campaigns/debug.md`. (Checked 2026-12-29: the
  repair of PBE under DESIGN 39 replaced this call. The routine is
  now `pbe`, and the core-density call in `scfExchCorrPot.F90`
  passes the core density in every argument. Nothing remains to
  enter.)
- **Convergence matters separately.** The potential used to build
  the Hamiltonian and the potential that iteration's density
  produces differ by the convergence of the run. That is an ordinary
  source of force error, removed by converging further.
- **Shared coefficients.** The fitted coefficients belong to a
  potential type and are shared by its sites. A finite-difference
  test must keep the assignment of sites to types fixed while an
  atom is moved, or it differentiates a different energy.

## 9. What Is Not Yet Known

- How much of the electron-count figure in section 6 is the response
  of the wave functions. This decides how good way 2 of section 7
  can be.
- The size of the departures for PBE, for a spin-polarized run and
  for the scalar-relativistic layer.
- Whether the departures in a dense solid are as large as in water.
  Silicon's fit misses 0.10 of 8 electrons, far more than water's,
  but that number hardly moved during its SCF cycle.
