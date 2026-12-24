### 54.7 The three equations as one pair (`atomRadialEq.f90`)

*Amended by 54.20 (2026-12-24, coded the same day): what is called
`scalar` below becomes `koelling_harmon`, the probability of both
becomes P^2, and `scalar` gains a second stage for l > 0. Read 54.20
with this subsection and with 54.8.*

Module `O_AtomRadialEq`. Everything that differs between the three
equations is in this module; 54.8 does not test the equation's name.

    totalPotential (i, spin)
       nucleusPot(i) + shellPot(i) + elecPotIn(i, spin)

    pairCoefficients (orb, energy, r, pot, a, b, c, d)
       # P' = a P + b Q,  Q' = c P + d Q   (DESIGN 28.2)
       schroedinger:
          a = 1/r;  b = 1
          c = l(l+1)/r^2 + 2 (pot - energy);  d = -1/r
       dirac:
          massFactor = 1 + (energy - pot) / (2 lightSpeed^2)
          a = -kappa/r;  b = 2 lightSpeed massFactor
          c = -(energy - pot) / lightSpeed;  d = kappa/r
       scalar:
          massFactor as above
          a = 1/r;  b = 2 lightSpeed massFactor
          c = l(l+1) / (2 massFactor lightSpeed r^2)
              - (energy - pot) / lightSpeed
          d = -1/r
       stop with a message if massFactor <= 0

    probabilityAt (orb, energy, r, pot, largeValue, secondValue)
       schroedinger:  largeValue^2
       dirac:         largeValue^2 + secondValue^2
       scalar:        largeValue^2 + secondValue^2
                      + l(l+1) largeValue^2
                        / (2 massFactor lightSpeed r)^2

    nucleusStart (orb, secondOverLarge)
       # The ratio of the second function to P as r -> 0, for
       #   P = 1 (DESIGN 28.6). zOverC = atomicNumber / lightSpeed.
       schroedinger:  not used; see 54.8
       dirac:   g = sqrt(kappa^2 - zOverC^2)
                kappa < 0:  zOverC / (kappa - g)
                kappa > 0:  (kappa + g) / zOverC
       scalar:  g = sqrt(l(l+1) + 1 - zOverC^2)
                l > 0:   (g - 1) / zOverC
                l = 0:   -zOverC / (1 + g)

    decayRate (energy)
       schroedinger:  sqrt(-2 energy)
       others:        sqrt(-2 energy - energy^2 / lightSpeed^2)

    tailRatio (orb, energy, r, pot, rate, secondOverLarge)
       # The second function over P where P = exp(-rate r), from
       #   the first equation of the pair with P' = -rate P:
       secondOverLarge = (-rate - a) / b

    energyStep (orb, largeAtTurn, secondOut, secondIn, norm)
       # DESIGN 28.6 step 4.
       schroedinger:  (1/2) largeAtTurn (secondOut - secondIn) / norm
       others:  lightSpeed largeAtTurn (secondOut - secondIn) / norm

The signs of `energyStep` are those of DESIGN 28.6, which says they
are to be confirmed. They follow from one argument for all three
equations: a function that satisfies the pair everywhere but has a
jump in its second function at r_t has an expectation value of the
energy that differs from the trial energy by the term the jump
contributes, and for `schroedinger` that term is
(1/2) P (P'_out - P'_in), with P' - P/r = G. Test 3 of 54.14 fails
at once if a sign is wrong.

