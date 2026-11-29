## 3. electronPopulation_LAT (DESIGN 1.5)

```
function computeElectronPopulation_LAT(
        eigenValues, tetrahedra,
        numTetrahedra, tetraVol,
        eFermi, numStates,
        numKPoints, numSpins):
    # Computes electronPopulation_LAT(n, k, spin):
    # the LAT analog of electronPopulation for
    # integrated properties (effective charge,
    # bond order). Each entry gives the fractional
    # electron occupation of state (n, k) as
    # determined by tetrahedron integration.
    allocate electronPopulation_LAT(
        numStates, numKPoints, numSpins) = 0.0

    for spin = 1 to numSpins:
        for n = 1 to numStates:
            for T = 1 to numTetrahedra:
                corners(1:4) = tetrahedra(1:4, T)
                eps_raw(1:4) =
                    eigenValues(n, corners, spin)

                # Sort and track permutation
                sigma = argsort(eps_raw)
                eps(1:4) = eps_raw(sigma)

                # Corner integration weights for
                # occupied-state integration
                # (Bloechl eqs. 18-21, evaluated
                # at the Fermi energy)
                cornerIntgWt_LAT(1:4) =
                    bloechlCornerWeights(
                        eFermi, eps)

                # Bloechl's curvature correction
                # (DESIGN 1.3.1), added rather than
                # folded in, so the weights above stay
                # the paper's uncorrected expressions.
                # It sums to zero across the four
                # corners, so this loop's contribution
                # to the electron COUNT is unchanged
                # and only the distribution over
                # k-points moves.
                cornerCorrWt(1:4) =
                    bloechlCornerCorrection(
                        eFermi, eps)

                for i = 1 to 4:
                    ki = corners(sigma(i))
                    electronPopulation_LAT(
                        n, ki, spin) +=
                        (cornerIntgWt_LAT(i)
                         + cornerCorrWt(i))
                            * tetraVol

    return electronPopulation_LAT
```

This one routine serves BOTH consumers of the corrected
weights: the bond/effective-charge path calls it after the
SCF (DESIGN 1.5), and `populateLAT` calls it at each
converged trial Fermi level inside the SCF (DESIGN 1.6).
Adding the correction here therefore reaches both, and there
is no second insertion point to keep in step.  The DOS path
is NOT a consumer -- it uses `bloechlCornerDOSWt`, and eq. 22
corrects `w` rather than `dw/dE` (DESIGN 1.3.1).

---

