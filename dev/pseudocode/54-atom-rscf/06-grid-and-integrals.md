### 54.6 The grid and its integrals (`atomGrid.f90`)

Module `O_AtomGrid`, using `O_RadialGrid`.

    makeGrid:
       radialMaxDist = gridMaxRadius
       aaWhatever    = gridInnerFineness
       bbWhatever    = gridPointsPerEfold
       call setupRadialGrid (atomicNumber)
       stop with a message if numRadialPoints < 50

Afterwards `radialPoints(i)` is r_i and `radialPoints2(i)` is dr/di
at point i (DESIGN 28.4). `radialIntFactors` is not used.

    runningIntegral (values, running)
       # running(i) = integral of values from r_1 to r_i.
       # g is the integrand in the point number.
       g(i) = values(i) * radialPoints2(i)
       running(1) = 0
       running(2) = (5 g(1) + 8 g(2) - g(3)) / 12
       for i = 3 .. numRadialPoints:
          running(i) = running(i-2)
                       + (g(i-2) + 4 g(i-1) + g(i)) / 3

    gridIntegral (values)
       the last entry of runningIntegral

The step from i-2 to i is Simpson's rule; the one interval from 1
to 2 uses the three-point rule for a single interval. Both are
standard (Hairer, Norsett and Wanner 1993, or any text). Every
integral of the program, the norm of an orbital included, goes
through these two routines, so that the charge of 54.9 is consistent
with the norms.

**The comments of `src/radialGrid.f90`** are replaced (ruled
2026-12-23). No statement changes and no name changes; `atomSCF` and
`contract` compile the file as before. The new comments:

- at `aaWhatever` and `bbWhatever`: what each is, in the words of
  DESIGN 28.4 ("what each number changes"), and that the names are
  kept because three programs use them;
- in place of the paragraph that says the origin of the two is
  unknown: the formula, the three bullets of "what it produces", and
  the sentence on the spacing;
- at `radialPoints2`: that it is dr/di, the spacing of the grid at
  each point, and the weight of every integral over the point
  number; the two comments that guess at this are removed;
- at `radialIntFactors`: that the factors 2 and 4 are those of
  Simpson's rule, to be divided by 3 by the caller, and that the
  pattern is not adjusted at the two ends;
- in `setupRadialGrid`: the comment that is unsure why there are two
  arrays is replaced by one line pointing to the head of the module.

