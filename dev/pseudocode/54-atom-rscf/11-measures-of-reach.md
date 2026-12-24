### 54.11 The measures of reach (`atomMeasures.f90`)

For each bound orbital, from `largeFn` and `probability` on the
grid, with cumulative(i) = runningIntegral(probability):

    numNodes, nodeRadii: each k in 2 .. practicalInfinity - 1 with
       largeFn(k) * largeFn(k+1) < 0; the radius by straight-line
       interpolation of largeFn between the two points
    peakRadius: the point of largest probability, moved to the top
       of the parabola through it and its two neighbours
    meanRadius = gridIntegral(r * probability)
    rmsRadius  = sqrt(gridIntegral(r^2 * probability))
    radius50, radius90, radius99: the radius at which cumulative
       crosses 0.50, 0.90, 0.99, by straight-line interpolation
    smallWeight = 1 - gridIntegral(largeFn^2)   (0 for schroedinger)

For each of the three densities (all, core, valence): the charge
(its grid integral); the mean radius; and the radii at which its
running integral crosses 0.50, 0.90, 0.99 and 0.999 of that charge.
A density with no charge (an atom with no core) gets no radii.

