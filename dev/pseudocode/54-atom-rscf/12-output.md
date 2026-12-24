### 54.12 Output (`atomOutput.f90`)

**`numericalPot.dat`** (DESIGN 28.13), list-directed where `atomSCF`
is list-directed, so that `gaussFit` reads it unchanged:

    COEFFS0_ALPHAS1
    1
    NUM_GAUSSIAN_TERMS
    fitNumTerms
    MIN_GAUSSIAN_ALPHA
    fitMinAlpha
    MAX_GAUSSIAN_ALPHA
    fitMaxAlpha
    NUM_NUMERICAL_POINTS
    numRadialPoints - 1
    RMS_RADIAL_WEIGHT
    0
    RADIAL_COEFF
    0
    for i = 2 .. numRadialPoints:
       r_i   fitPot(i)   wholePot(i)

    wholePot(i) = nucleusPot(i) + shellPot(i) + elecPotIn(i, 1)
    fitPot(i)   = wholePot(i)
                  + atomicNumber exp(-nuclearAlpha r_i^2) / r_i

The 1, the two zeros and their labels are named constants of the
module with a comment on what `gaussFit` does with each (DESIGN
28.16).

**`numericalRho.dat`**: for i = 2 .. numRadialPoints, r_i, half of
radialDensity(i), the same half, and radialDensity(i).

**`numericalOrbitals.dat`**: for each orbital that is bound, a line
beginning with `#` that holds n, l, twoJ, electrons and energy; then
for i = 1 .. numRadialPoints a line with r_i, largeFn(i) and
secondFn(i); then a blank line.

**`atomRSCF.toml`**, written by small routines of the kind
`contractOutput.f90` has (`writeRealEntry` and its fellows), every
real with seventeen significant figures:

    [physics]
    element, atomic_number, equation, functional, reference_only,
    exchange_relativistic, spin_treatment = "equal",
    nucleus_model, nuclear_alpha, light_speed_factor, light_speed,
    bare_nucleus_test, shell_charge, shell_radius, num_electrons

    [[physics.orbital]]        # one for each INPUT line
    n, l, electrons, kind = "core" or "valence"

    [grid]
    max_radius, inner_fineness, points_per_efold, num_points

    [fit]
    num_terms, min_alpha, max_alpha, potential_written

    [convergence]
    converged, iterations, potential_change, tolerance,
    mixing_factor_last, integrated_charge, charge_difference

    [energy]                   # only if converged
    eigenvalue_sum, hartree, xc_potential, xc, total

    [measures]
    probability = "large and small parts together"
    # DESIGN 28.11: the one difference from the measures that
    #   basisQuality.py reports (DESIGN 26.4), which use P^2 alone.

    [[orbital]]                # one for each SOLVED orbital
    n, l, two_j, kappa, electrons, kind, bound
    # and, if bound:
    energy, num_nodes, node_radii, peak_radius, mean_radius,
    rms_radius, radius_50, radius_90, radius_99, small_weight,
    practical_infinity_radius, cut_by_grid

    [density.all], [density.core], [density.valence]
    charge, mean_radius, radius_50, radius_90, radius_99,
    radius_999

With a `LIGHT_SPEED_FACTOR` other than 1, or `BARE_NUCLEUS_TEST` 1,
the first line of the record and of the log is a note saying so, as
in `basisContract` (PSEUDOCODE 51.10).

**`atomRSCF.out`**: the echo of the input (written by the reader);
the iteration lines of 54.10; then tables of the orbitals (n, l, j,
electrons, energy, mean radius, r99), of the energy terms, and of
the densities; and, for `schroedinger`, the kinetic and potential
energy of each orbital.

