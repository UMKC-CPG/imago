## 20. Symmetrize Atom-Resolved Results (DESIGN 1.7)

Section 1's decomposition is carried onto itself by the point
group for lattices whose operations permute the mesh axes up
to sign, and not for hexagonal or rhombohedral ones.  This
closes the remainder by averaging the finished result over
the group.  It runs on the tetrahedron pathway only; the
Gaussian star average already distributes each irreducible
point's contribution evenly over its star.

**Where it does NOT go.**  Effective charge and bond order
need nothing.  `computeElectronPopulation_LAT` pools every
corner's weight onto the corner's IBZ representative and
`computeBond` spreads it back over the star divided by the
star size, which IS the star average.  Adding this there
would average an already-averaged quantity.  The quantities
that need it are the energy-resolved ones, which attach a
weight to an individual corner: the LAT PDOS of section 8.3
and the LAT optical accumulators of section 19.

```
function symmetrizeChannels(values, permTable, numOps,
                            numChannels, numEnergyPoints):

    # values(channel, energyPoint), modified in place.
    #
    # No orbit is enumerated. Summing over EVERY operation
    #   is the orbit average, because the operations
    #   carrying a channel onto a given orbit member form a
    #   coset and so contribute that member equally often.
    #   This is also why the direction of the permutation
    #   does not matter: channelPermTbl is built from
    #   invAtomPerm and partialPerm from atomPerm, and both
    #   give the same average when R runs over the group.

    # The averaged values must be built from the
    #   UNSYMMETRIZED ones, so the sum cannot go in place.
    #   One energy point at a time keeps the scratch to a
    #   single channel vector.
    allocate scratch(numChannels)

    for iE = 1 to numEnergyPoints:
        scratch = 0.0
        for R = 1 to numOps:
            for alpha = 1 to numChannels:
                scratch(alpha) += values(permTable(R, alpha),
                                         iE)
        values(:, iE) = scratch / real(numOps)


function symmetrizePairs(values, permTable, numOps,
                         numPartials, numEnergyPoints):

    # values(a, b, dim3, energyPoint), modified in place.
    #   Both indices are permuted by the same operation,
    #   which is what preserves the meaning of a pair.
    allocate scratch(numPartials, numPartials, dim3)

    for iE = 1 to numEnergyPoints:
        scratch = 0.0
        for R = 1 to numOps:
            # b OUTER, a INNER: a is the leftmost index of
            #   both the scratch slab and the store.
            for b = 1 to numPartials:
                bRot = permTable(R, b)
                for a = 1 to numPartials:
                    aRot = permTable(R, a)
                    scratch(a, b, :) +=
                          values(aRot, bRot, :, iE)
        values(:, :, :, iE) = scratch / real(numOps)
```

**Call sites, and the window each must sit in.**

- LAT PDOS: after `integratePDOS_LAT` fills `pdosComplete`
  and BEFORE the shared output phase writes it, while
  `channelPermTbl` is still allocated -- `computeDOS`
  releases that table at the end of the routine.  Applies
  to `detailCodePDOS` 1 and 2 only; mode 0 is a type-level
  sum and already invariant, and mode 3 is refused on this
  pathway (DESIGN 1.4).
- LAT optical: after the accumulators fill
  `optcCondPOPTC` and before `printOptcSpectra`, which is
  inside the window where `cleanUpPOPTCIndex` keeps
  `partialPerm` alive (19.2.1).  Applies to
  `detailCodePOPTC` 3 and 4 only; codes 1 and 2 are type
  grouped and already invariant.

**Guard, and say so out loud.**  For k-point style code 0 the
symmetry maps are never built, so `atomPerm` and therefore
both permutation tables are unallocated.  Guard on the
table's allocation, skip the averaging, and write a line to
fort.20 saying it was skipped and why.  Silence here would be
indistinguishable from having done the work.

**Report the spread before averaging.**  For each group of
channels the averaging will merge, compute the largest
deviation among them first and write the maximum over all
groups to fort.20.  An imposed equality that leaves no trace
cannot be told from an earned one, and this also gives every
run a free measurement of the residual asymmetry -- which is
what makes `SYMMETRIZE_LAT_PARTIALS 0` a rarely-needed
diagnostic rather than the only way to see the number.

**Checks.**

- Totals must not move at all.  Summing the averaged
  weights over k-points returns the original sum, so the
  TDOS and the total spectra are unchanged to round-off.
  A total that shifts means the permutation table is not a
  permutation, and that is the first thing to test.
- Symmetry-equivalent atoms must agree to round-off
  afterwards, on any lattice, including the hexagonal case
  the decomposition alone cannot fix.
- The partials-sum-to-total identity proves nothing here.
  It holds under any permutation of the indices, which is
  the same blindness sections 7a and 19 record.

---

