## 1. Generate Tetrahedra (DESIGN 1.2)

Every box is cut once per long diagonal, and each resulting
tetrahedron carries an equal share of the weight.  DESIGN 1.2
gives the reason: six tetrahedra sharing ONE diagonal is not
a decomposition the crystal point group carries onto itself,
and the average of all four cuts is.

`numTetraDiagonals` says how many to use.  It comes from the
k-point file, defaults to 4, and may be 1 for the cheaper
single-cut decomposition, which is safe for a totals-only run
and for the SCF occupation path (DESIGN 1.2).  The routine
below is written once and takes the count as data; it must
not branch on 1 versus 4.

The share of the weight is not written anywhere.  `tetraVol`
is `1 / numTetrahedra` as before, so it follows the count
automatically and every consumer stays unchanged.  Nothing
downstream needs to know how many diagonals were used, and
nothing downstream should ask.

```
# A box corner is a triple of bits. The diagonal from a
#   corner to its opposite is walked one coordinate at a
#   time; the four corners visited form a tetrahedron, and
#   the six orders of the three coordinates give the six
#   tetrahedra of that diagonal. Starting from (0,0,0) this
#   reproduces the M1..M8 table of DESIGN 1.2 exactly, which
#   is the check to run first when transcribing this.
# The four diagonals, named by the corner each starts from.
#   The opposite ends are (1,1,1), (0,1,1), (1,0,1) and
#   (1,1,0), so these four cover every diagonal once. Taking
#   the first `numTetraDiagonals` of them means the single-cut
#   setting reproduces the historical decomposition exactly,
#   which is what makes a one-diagonal run comparable with
#   anything computed before this section existed.
DIAGONAL_STARTS = [(0,0,0), (1,0,0), (0,1,0), (0,0,1)]

function generateTetrahedra(nA, nB, nC, numTetraDiagonals):
    numTetrahedra = 6 * numTetraDiagonals * nA * nB * nC
    allocate tetrahedra(4, numTetrahedra)
    t = 0
    for a = 1 to nA:
        for b = 1 to nB:
            for c = 1 to nC:
                for start in the first numTetraDiagonals
                        entries of DIAGONAL_STARTS:
                    opposite = (1,1,1) - start
                    for (first, second) in the six ordered
                            pairs of distinct axes:
                        second_corner = start with
                              coordinate `first` changed
                        third_corner = second_corner with
                              coordinate `second` changed

                        t = t + 1
                        tetrahedra(:, t) = [
                            corner(a, b, c, start),
                            corner(a, b, c, second_corner),
                            corner(a, b, c, third_corner),
                            corner(a, b, c, opposite)]

function corner(a, b, c, offset):
    # One box corner, with periodic wrapping.
    return idx(a + offset(1),
               b + offset(2),
               c + offset(3))

function idx(a, b, c):
    # Periodic wrapping, 1-based indexing
    return getIndexFromIndices(
        mod(a-1, nA) + 1,
        mod(b-1, nB) + 1,
        mod(c-1, nC) + 1)
```

**Check on the construction, not on the physics.**  Three
properties hold for any mesh and each fails loudly if the
transcription is wrong, so test them before testing any
spectrum: the number of DISTINCT tetrahedra is
`6 * numTetraDiagonals * nA * nB * nC`; no tetrahedron has a
repeated mesh point; and every mesh point belongs to the same
number of tetrahedra (24 per diagonal, so 96 at the default
on a 4x4x4 mesh).  The reference implementation of these
checks is `jobs/knbo3/o9_pdos/tetra_symmetry_remedies.py`,
which also verifies the generic diagonal walk against the six
explicit assignments of DESIGN 1.2.

**And one check on the setting itself.**  With
`numTetraDiagonals = 1` the routine must reproduce the
historical decomposition tetrahedron for tetrahedron, since
it is then walking the same M1-M8 diagonal by a general rule
instead of an explicit table.  That equality is the cheapest
possible test of the rewrite and should be the first one run,
because it separates a mistake in the general construction
from a change of physics: if it fails, the walk is wrong, and
no result from the four-diagonal setting means anything until
it passes.

---

