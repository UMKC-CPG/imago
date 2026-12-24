### 54.8 Solving one orbital (`atomOrbital.f90`)

*Amended by 54.20 (2026-12-24, coded the same day): `trial` returns two
norms and its turning point, and `solveOrbital` gains a second
stage for `scalar` orbitals with l > 0 (54.20.4, 54.20.7).*

Module `O_AtomOrbital`. Public: `solveOrbital`.

**The first grid points** (DESIGN 28.6, as amended).

    startAtNucleus (orb, energy, spin, largeFn, secondFn)
       # Sets points 2..5. Point 1 is zero for both functions.
       r2 = radialPoints(2)
       schroedinger:
          rInner = startShrink * r2
          P = 1;  G = l / rInner
       dirac, scalar:
          rInner = startShrink * min(r2,
                      atomicNumber / (2 lightSpeed^2))
          P = 1;  Q = nucleusStart(orb)
       r = rInner
       for target = 2 .. 5:
          numSteps = ceiling( ln(radialPoints(target) / r)
                              / startLogStep )
          step = ln(radialPoints(target) / r) / numSteps
          take numSteps steps of the classical fourth-order
             Runge-Kutta method in t = ln(r), where
             d(P, Q)/dt = r * (a P + b Q,  c P + d Q)
             with the coefficients from pairCoefficients at
             r = exp(t) and the potential from potentialInside(r)
          r = radialPoints(target)
          largeFn(target) = P;  secondFn(target) = Q

    potentialInside (r, spin)
       # The potential at a radius that is not a grid point, inside
       #   point 5.
       nucleus:   -atomicNumber / r        (the point model)
       shell:     its formula at r (54.9)
       electrons: elecPotIn at point 2 if r <= radialPoints(2);
                  else straight-line interpolation in r between
                  the two grid points that enclose r

The classical Runge-Kutta method is used because it needs no earlier
points (Hairer, Norsett and Wanner 1993). With P = 1 at rInner the
values at point 5 can be as large as (r_5 / rInner)^(l+1), about
1e40 for an f orbital of hydrogen with a raised speed of light;
that is far inside the range of double precision and the orbital is
normalized later.

**The step along the grid.** With f(i) = radialPoints2(i) times the
right-hand sides of the pair at point i, the Adams-Moulton formula
of four steps (fifth order; Hairer, Norsett and Wanner 1993) is

    y(k+1) = y(k) + [ 251 f(k+1) + 646 f(k) - 264 f(k-1)
                      + 106 f(k-2) - 19 f(k-3) ] / 720

for y = (P, Q). f(k+1) contains y(k+1), and because the pair is
linear the formula is solved for y(k+1) exactly, as two equations in
two unknowns, with no predictor:

    stepOutward (k):
       w = (251/720) radialPoints2(k+1)
       known = y(k) + [ 646 f(k) - 264 f(k-1) + 106 f(k-2)
                        - 19 f(k-3) ] / 720
       solve   (1 - w a) P - w b Q  = known_P
               -w c P + (1 - w d) Q = known_Q
       with a, b, c, d at point k+1; store y(k+1) and f(k+1)

    stepInward (k):
       the same formula with the sign of every f term reversed and
       the roles of k+1, k-1, ... taken by k-1, k+1, ...

`atomSCF` uses a predictor of the same family followed by a
corrector. Solving the corrector exactly is the simplification that
a linear equation allows.

**One trial energy.**

    trial (orb, energy, spin) -> status, step
       # status: tooLow, tooHigh or candidate.
       wantedNodes = n - l - 1

       # The turning point: the outermost point at which the
       #   electron is classically allowed.
       turnPoint = largest i <= numRadialPoints - minTailPoints
                   with totalPotential(i) + l(l+1)/(2 r_i^2)
                   < energy
       if there is none, or turnPoint < minTurnPoint:
          return tooLow

       startAtNucleus
       for k = 5 .. turnPoint - 1: stepOutward (k)
       numNodes = number of k in 2 .. turnPoint-1 with
                  largeFn(k) * largeFn(k+1) < 0
       if numNodes > wantedNodes: return tooHigh
       if numNodes < wantedNodes: return tooLow

       # Practical infinity, and the inward piece.
       rate = decayRate(energy)
       infPoint = smallest i > turnPoint with
                  rate * (r_i - r_turnPoint) >= tailExponent,
                  or numRadialPoints if there is none
       if infPoint - turnPoint < minTailPoints:
          stop: the orbital reaches the edge of the grid; the
          message names the orbital and says to raise R_max
       for i = infPoint, infPoint-1, infPoint-2, infPoint-3:
          inLarge(i)  = exp(-rate (r_i - r_infPoint))
          inSecond(i) = inLarge(i) * tailRatio(i)
       for k = infPoint-3 down to turnPoint+1: stepInward (k)

       # Join, and the step in energy.
       scale = largeFn(turnPoint) / inLarge(turnPoint)
       secondOut = secondFn(turnPoint)
       secondIn  = scale * inSecond(turnPoint)
       copy scale * (inLarge, inSecond) into points
          turnPoint+1 .. infPoint; zero beyond infPoint
       probability(i) = probabilityAt(...) for every i
       norm = gridIntegral(probability)
       step = energyStep(orb, largeFn(turnPoint), secondOut,
                         secondIn, norm)
       return candidate

If `inLarge(turnPoint)` is zero to rounding the join is made one
point further in; this cannot happen with the right number of
nodes unless the potential is pathological, and the code stops with
a message if it happens twice.

**The search.**

    solveOrbital (orb, spin)
       energyHigh = energyCeiling
       s = trial(energyHigh)
       if s is tooLow, or candidate with step > 0:
          orb.isBound = false; return
       # (tooHigh, or a candidate that wants to move down: there is
       #   a bound orbital below.)

       energyLow = -(atomicNumber + |shellCharge|)^2 / (2 n^2)
       repeat:
          s = trial(energyLow)
          if s is tooLow, or candidate with step > 0: exit
          energyLow = 2 * energyLow
          stop with a message if energyLow < -lightSpeed^2
             (for "schroedinger": below -1e8)

       energy = orb.energy if orb.hasEnergy and it lies inside
                (energyLow, energyHigh); else the middle
       for count = 1 .. maxOrbitalTrials:
          s = trial(energy)
          tooLow:   energyLow = energy;   energy = the middle
          tooHigh:  energyHigh = energy;  energy = the middle
          candidate:
             if |step| <= energyTolerance * max(1, |energy|):
                converged; exit
             if step > 0: energyLow = energy
             else:        energyHigh = energy
             energy = energy + step
             if energy is not inside (energyLow, energyHigh):
                energy = the middle
       stop with a message if not converged

       # The functions of the last trial are the orbital.
       divide largeFn, secondFn by sqrt(norm); probability by norm
       if largeFn(2) < 0: reverse the sign of both functions
       orb.energy = energy; orb.hasEnergy = orb.isBound = true
       orb.practicalInfinity = infPoint
       orb.cutByGrid = (infPoint == numRadialPoints)

The first trial of a later self-consistency iteration is the energy
of the iteration before. The two ends of the bracket cost one or
two trials each; that is accepted in exchange for never trusting a
narrow bracket.

**What the caller does with an orbital that is not bound** is in
54.10.

