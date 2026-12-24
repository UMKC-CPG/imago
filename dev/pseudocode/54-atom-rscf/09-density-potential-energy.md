### 54.9 Density, potential and energy (`atomPotential.f90`)

    fixedPotentials:               # once
       for i >= 2:
          nucleusPot(i) = -atomicNumber / r_i
          shellPot(i)   = -shellCharge / max(r_i, shellRadius)
       point 1: both set to their value at point 2 (never used in
          an equation; set so that no array holds an undefined
          number)

    startingDensity:               # DESIGN 28.9 step 1
       d = initialDensityDecay
       radialDensity(i, 1) = numElectrons (d^3 / 2) r_i^2
                             exp(-d r_i)

    densityFromOrbitals:
       radialDensity = sum of electrons * probability over the
          orbitals with electrons > 0; coreDensity and valeDensity
          the same over the two kinds
       integratedCharge = gridIntegral(radialDensity)

    electronPotential (density -> hartreePot, xcPot, xcEnergy,
                       elecPot):
       if bareNucleusTest == 1: all four are zero; return
       inside  = runningIntegral(density)         # charge inside r
       overR(i) = density(i) / r_i for i >= 2;  overR(1) = 0
       outer   = runningIntegral(overR)
       for i >= 2:
          hartreePot(i) = inside(i) / r_i
                          + outer(numRadialPoints) - outer(i)
          rho = density(i) / (4 pi r_i^2)
          evaluateXC (..., rho, xcEnergy(i), xcPot(i, 1))
          elecPot(i, 1) = hartreePot(i) + xcPot(i, 1)
       point 1: every array takes its value at point 2

`overR(1) = 0` is the limit of n / r at the nucleus for every
equation: n falls as r^(2g) with 2g greater than 1 (28.6).

    totalEnergy:                   # DESIGN 28.10
       energyEigenSum = sum of electrons * energy
       energyHartree  = (1/2) gridIntegral(density * hartreePot)
       energyXCPot    = gridIntegral(density * xcPot)
       energyXC       = gridIntegral(density * xcEnergy)
       energyTotal    = energyEigenSum - energyHartree
                        - energyXCPot + energyXC

computed with the density and the potentials of the final pass of
54.10, which are consistent with the orbital energies to the
convergence tolerance.

For `schroedinger` only, each orbital's kinetic energy
(1/2) integral of [ G^2 + 2 P G / r + (l(l+1) + 1) P^2 / r^2 ]
(which is (1/2) integral of [ P'^2 + l(l+1) P^2 / r^2 ] with
P' = G + P/r) and its potential energy in the field of the nucleus
and the shell, the integral of P^2 (nucleusPot + shellPot), as
`atomSCF` prints them. The virial sum that `atomSCF` also prints is
NOT carried over: it needs the correlation part of the energy and of
the potential separately, which the contract of 54.5 does not
return. DESIGN 28.10 and 28.15 are amended to say so.

