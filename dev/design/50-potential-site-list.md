## 50. A List of the Potential Sites in Reach of a Pair of Atoms

**Status: written 2027-01-01 from measurements of the code as it
stood (`dev/notes/lattice-sum-factorization-2026-12-31.md`,
sections 12.7 and 12.8). The programmer ruled on its three open
points the same day (50.10). PSEUDOCODE 81 specifies the
electronic stage, which is coded and checked.
The measurement asked for the order of the list that 50.7 had
left open: the list is kept nearest first, by shells (PSEUDOCODE
81.4). The 72-atom cell is 2.1 times faster in this stage, not the
3 times that 50.7 estimated, and cells of 2 to 6 atoms are 3% to
8% slower (PSEUDOCODE 81.13). The nuclear stage (50.6 as amended,
PSEUDOCODE 82) and `gaussOverlapHamPSCF` (50.11, PSEUDOCODE 83)
are coded and checked too: 2.9 and 3.6 times faster on the 72-atom
cell. The forces remain.**

*Serves VISION Goal 7 (a large problem must be within reach) by
removing work that grows as the square of the number of atoms
from the two three-centre integral stages. It changes no module
boundary and no file format, so ARCHITECTURE is not amended.*

### 50.1 What Is Wrong, in Numbers

The electronic potential integrals are the longest stage of the
setup. For one Gaussian of the fitted potential (one *term*) the
stage takes every pair of atoms, every periodic image of the
second atom, and every pair of exponents of the two atoms, and
asks which potential sites are close enough to the product of
the two orbital Gaussians to give an integral that is not
negligible. It asks by trying every site of the cell.

Measured on a quartz cell of 72 atoms, one process
(`jobs/claude/lattice_sum_factorization/kernel_runs2/`):

| Part of the stage | Seconds | Share |
| --- | --- | --- |
| Tests of whether a site is in reach | 26.5 | 63% |
| Loop over images of a site, less the integral | 2.3 | 5% |
| The integral routine `electron3CIntg` | 5.9 | 14% |
| Loops over atoms and exponents, and the rest | 7.2 | 17% |

The last row includes the products with the basis functions.

The loop made 757 million tests of a site and kept 61 million,
which is 8%. Each test calls `findLatticeVector`. In a cell of 6
atoms (rutile) the same tests are 12% of the stage. The share
grows with the cell because the number of tests grows as the
square of the number of atoms, while the number of sites that
are in reach grows only in proportion to it.

**The cure is to find the sites in reach once for a pair of
atoms, and not once for each pair of exponents.** The sites in
reach of a pair of atoms do not depend on the exponents, except
that a tighter pair of exponents reaches fewer of them.

### 50.2 What the Present Loops Compute

This is stated exactly, because the design must leave it
unchanged. All distances here are squared distances, as they are
in the code.

For one term (potential type `t`, exponent `a3`), one pair of
atoms at positions **A** and **B** (where **B** is the second
atom moved by one lattice vector), and one pair of exponents
`a1`, `a2`:

```
centre    P = B + (a1 / (a1 + a2)) * (A - B)
reach     R2(a1,a2) = (1 - |A-B|^2 / alphaDist(a1,a2))
                      * alphaPotDist(a1,a2,a3)
          alphaDist(a1,a2)       = T * (a1 + a2) / (a1 * a2)
          alphaPotDist(a1,a2,a3) = T * (a1 + a2 + a3)
                                     / ((a1 + a2) * a3)
          T = the threshold logBasisFnThresh

result    sum, over every site s of type t and every lattice
          vector L with |P - (s + L)|^2 <= R2(a1,a2),
          of electron3CIntg (a1, a2, a3, A, B, s + L)
```

The centre **P** lies on the straight line between **A** and
**B**, since `a1 / (a1 + a2)` is between 0 and 1.

The code reaches this sum in two nested loops
(`electronicPE`, `src/imago/integrals.F90`). The outer loop
takes each site of the type, finds with `findLatticeVector` the
image of the site nearest to **P**, and drops the site if even
that image is out of reach. The inner loop then walks the table
of lattice vectors (`cellDimsReal`, in order of length) and
tests each image of the site in turn.

Two flags come out of these loops and are used outside them:

- `contrib` says that at least one integral was computed for
  this pair of exponents. The caller adds the result into its
  running products only then.
- `elecPotInteraction` says the same for the pair of atoms and
  the image as a whole. When it stays 0 the caller clears one
  bit of `anyElecPotInteraction`, and every later term of the
  same potential type skips this pair of atoms and image. That
  is sound because the terms of a type are walked from the
  smallest exponent `a3` to the largest, and a larger `a3`
  reaches less.

The nuclear potential stage (`nuclearPE`) has the same two
loops, over all the sites of the cell and not the sites of one
type, with a reach that depends on the element of the site. It
is treated in 50.6.

### 50.3 The List

**Definition.** For one term, one pair of atoms and one image of
the second atom, the *site list* holds the position `s + L` of
every image of every site of the term's type that can be in
reach of any pair of exponents of the two atoms. It is a list of
points in space. A site that is in reach through two of its
images is in the list twice; a site out of reach is not in it.

**The bound of reach.** The reach `R2(a1,a2)` is largest for the
smallest exponents: both of its factors grow as `a1` and `a2`
shrink. So with `a1min` and `a2min` the smallest exponents of
the two atoms,

```
R2max = R2(a1min, a2min)
```

bounds the reach of every pair of exponents of the pair of
atoms. Every centre **P** lies on the line from **A** to **B**,
so every point in reach of some pair of exponents lies within

```
listRadius = sqrt(R2max) + |A - B| / 2
```

of the midpoint **M** of that line. The list is every image
position within `listRadius` of **M**. This is a sphere that
contains the true region (a rod with rounded ends) and is
simpler to test; the extra entries it admits cost one comparison
each in 50.3's use of the list and no integral.

**Making the list.** For each site of the type: find the image
nearest to **M** with one call of `findLatticeVector`; if that
image is beyond `listRadius`, the site gives no entry; otherwise
walk the table of lattice vectors in order of length, up to the
length that the triangle inequality allows, and add every image
within `listRadius` of **M**. This is the present pair of loops,
run once about **M** with the widest reach, and storing
positions where the present code computes integrals.

**Using the list.** For one pair of exponents, with its own
centre **P** and reach `R2(a1,a2)`:

```
for each entry e of the list
    if |P - e|^2 <= R2(a1,a2)
        add electron3CIntg (a1, a2, a3, A, B, e)
contrib = (at least one entry passed)
```

There is no call of `findLatticeVector` and no walk of the
lattice table inside the loops over exponents. The test of one
entry is three subtractions, three multiplications and a
comparison.

**An empty list.** If the list of a pair of atoms and an image
has no entry, no pair of exponents can contribute. The loops
over exponents are then skipped altogether, and the bit of
`anyElecPotInteraction` is cleared exactly as it is today when
those loops find nothing.

**Where it is made.** In `gaussOverlapEP`, inside the loop over
images of the second atom, after the tests that already skip an
image there and before the loops over exponents. It is made
again for each term. 50.8 says why it is not kept from one term
to the next.

### 50.4 That the Sum Is Unchanged

The list is a superset of what any pair of exponents needs
(50.3), and the test applied to each entry is the test of 50.2.
So the same images pass and the same integrals are computed.
Three differences remain, all at the level of rounding or below
the threshold:

1. **The order of the additions.** Today the integrals of a
   pair of exponents are added site by site and, within a site,
   image by image outward from the image nearest to **P**. With
   the list they are added in the order of the list, which is
   made about **M**. The sum of the same numbers in another
   order differs in its last digits.
2. **An image exactly at the edge of reach.** The distance is
   computed today as `|(P - s - L0) - c|^2` and with the list as
   `|P - e|^2` with `e = s + L0' + c'`. These are the same
   number computed by different steps, and can fall on opposite
   sides of `R2` by rounding. Such an image is, by the meaning
   of the threshold, one whose integral is negligible.
3. **The lattice table is finite.** Today the walk of the table
   stops at its end without a message if the reach asks for
   more than it holds. The list is made from the same table
   about a different point with a wider radius, so where the
   table is too short the two can differ. The design requires
   the maker of the list to STOP WITH A MESSAGE if its radius
   exceeds the table, as the loop over images of the second
   atom already does ("More lattice points needed"). 50.10 asks
   for a ruling on this, since it can stop a run that today
   goes on.

`contrib` keeps its meaning: today it is set when the nearest
image of some site is in reach, and then the first step of the
walk (the zero vector) computes an integral, so "a site passed"
and "an integral was computed" are the same event.

### 50.5 The Seam Inventory

Every quantity the new code consumes or produces, where it comes
from, who allocates it, who loads it and when. Line numbers are
of `src/imago/integrals.F90` at commit `337ee9e`.

**Consumed.**

- **`potSites(:)%cartPos`**, the positions of the sites.
  - Comes from: module `O_PotSites`.
  - Allocated and loaded by: that module's reader, from the
    structure input (`potSites.f90`).
  - When: once, before any stage.
- **`currPotNumber`, `currMultiplicity`** (the first site of the
  term's type and how many sites the type has), and
  **`currPotAlpha`, `currAlphaNumber`, `currPotElement`**.
  - Come from: the data of module `O_Integrals`.
  - Loaded by: `elecPotGaussOverlap`, lines 3066 to 3071.
  - When: once for each term, before `gaussOverlapEP` is called.
- **`currentPosition(:,1)`** (**A**), **`currentElements`,
  `currentAlphas`, `currentNumAlphas`**.
  - Come from: locals of `gaussOverlapEP`, allocated at its
    entry.
  - Loaded by: `initializeAtomSite`, in the loops over the two
    atoms.
  - When: once for each atom of the pair.
- **`shiftedAtomPos`** (**B**) and **`shiftedAtomSiteSep`**.
  - Come from: locals of `gaussOverlapEP`.
  - Loaded by: the loop over images `k`, lines 2647 to 2653.
  - When: once for each image. THE LIST MUST BE MADE AFTER
    THESE, so it sits inside that loop.
- **`alphaDist`, `alphaCenter`, `alphaPotDist`**, the tables of
  reach.
  - Come from: module `O_GaussianRelations`.
  - Allocated and loaded by: that module's routines
    (`gaussRelations.f90`), which also deallocate them.
  - When: before the integral stages; constant during them.
- **`cellDimsReal`, `cellSizesReal`, `numCellsReal`** and the
  routine **`findLatticeVector`**.
  - Come from: module `O_Lattice`.
  - Allocated and loaded by: the lattice initialization
    (`lattice.f90`, line 415).
  - When: once. The table is in order of length, and the
    present loops already rely on that.
- **`anyElecPotInteraction`, `matrixIndex`, `cellIndex`**.
  - Come from: the data of module `O_Integrals`.
  - Allocated by: `elecPotGaussOverlap`, which sets every bit
    at each new potential type. The two indices are set by
    `checkElecPotInteraction(i,j,k)`.
  - When: the bit is tested at the top of the loop over images
    and cleared at its foot.

**Produced.**

- **The positions of the list**, an array `(3, capacity)`, and
  **the number of entries**.
  - Owner: local to `gaussOverlapEP`.
  - Allocated: once at its entry, with the other work arrays,
    and enlarged when a list outgrows it.
  - Lifetime: one call of `gaussOverlapEP`, that is one term.
    The CONTENT is remade for each pair of atoms and image.

**Changed interfaces.** `electronicPE` receives the list and its
count as two more arguments and no longer uses `potSites`,
`findLatticeVector` or the lattice table. Nothing outside
`integrals.F90` calls it. `gaussOverlapEP` keeps its arguments.

**What the seam settles.** The terms are the outer loop and are
what the processes share out (DESIGN 9.5); the pairs of atoms
are inside one term. A list that outlived a term would therefore
have to be stored for every pair of atoms and image at once.
That is why the list is local and remade (50.8).

**The order of the exponents is assumed, and must be verified.**
`R2max` needs the smallest exponent of each atom. The present
code takes index 1 to be the smallest (it calls
`alphaDist(1,1,...)` the widest limit and stops its loops at the
first pair out of reach). The PSEUDOCODE section must confirm
this from the reader of the basis before it relies on it.

### 50.6 The Nuclear Potential Stage

`nuclearPE` differs in three ways, and the same list serves
with three additions.

- It loops over all the sites of the cell, so the list is made
  from all of them, once for a pair of atoms and an image (the
  stage has no terms).
- The reach depends on the element of the site, through
  `alphaNucDist`. The list is made with the radius of each
  site's own element, and each entry carries its element so
  that the test of 50.3 uses the right reach.
- Each site has a nuclear charge factor and a nuclear exponent
  (`initializePotSite`), and a site whose factor is below
  `smallThresh` is skipped. Such a site is left out of the
  list, and each entry carries the factor and the exponent of
  its site, so that `initializePotSite` is called while the
  list is made and not for every pair of exponents.

This stage took 2.7 s of the 72-atom run against 41.8 s, and how
its time divides was not measured. It is included so that the
two routines stay alike; 50.10 asks whether it should be done
in the same piece of work.

**Amended 2027-01-01, on taking the stage up: one list for each
potential type, in place of one list whose entries carry their
element.** The measurements of the electronic stage (PSEUDOCODE
81.12, 81.13) showed that the list pays only if a pair of
exponents can stop reading it early, and stopping early needs the
entries in order of distance with ONE reach to compare against. A
single list of all the sites mixes elements whose reaches differ,
so a reader could stop only at the largest of them. So:

- The sites of one potential type share their element, their
  nuclear charge factor and their nuclear exponent, and stand one
  after another in `potSites`. A list is made for each type whose
  charge factor is not below `smallThresh`, with the radius of
  that type's own reach, by the routine of the electronic stage.
- The lists of the types stand end to end in one pair of arrays,
  with a short table that names, for each type that has at least
  one entry, its first site and where its entries begin and end.
  A type with no site in reach has no row in the table, so a pair
  of exponents does no work for it at all: the work for a pair of
  exponents grows with the types near the two atoms, not with the
  types of the cell. (In a model where every atom is a type of
  its own that difference is the whole gain.)
- No entry carries anything but its position. The charge factor,
  the exponent and the element are read once for a type, from its
  first site.

### 50.7 Cost, and How It Grows

**Making the lists.** One test of a site for each site of the
type, for each pair of atoms and image that reaches the loops
over exponents, for each term. That removes the factor of the
number of pairs of exponents from the count of tests, which is
some hundreds. In the 72-atom cell the 757 million tests should
become a few million; the exact number is the first thing the
check of 50.9 reports.

**Using the lists.** One cheap comparison for each entry and
pair of exponents. The sphere of 50.3 and the widest reach make
the list longer than any one pair of exponents needs, so most
comparisons fail for tight exponents. If that shows in the
timing, the list can be put in order of distance from **M** so
that a pair of exponents stops early; this is not part of the
design until a measurement asks for it.

**Expected gain** in the 72-atom cell: most of the 26.5 s, and
part of the 2.3 s, of a stage of 41.8 s. In small cells the gain
is smaller, in line with the 12% measured for 6 atoms.

**Growth with the number of atoms.** The tests that remain are
still the square of the number of atoms (each pair of atoms
looks at every site of the type once for each term), with a
factor of some hundreds taken off. By estimate they stay minor
to a few thousand atoms.

**The second step, not designed here.** Sorting the sites once
into boxes as wide as the longest reach lets a pair of atoms
look only at the boxes near it, and the making of a list then
costs the same in a cell of any size. To leave room for it, THE
MAKING OF THE LIST IS ONE ROUTINE WITH ONE INTERFACE: it is
given a point, a radius and the range of sites, and it returns
entries. The loops that use the list know nothing of how it was
made. The second step would replace the inside of that routine
and touch nothing else.

**Memory.** One array of positions of the length of the longest
list, for each process. It does not grow with the cell.

**The deal among processes is untouched.** Each process makes
lists for the terms it owns; nothing is communicated.

### 50.8 What Was Rejected

- **One list for a potential type, kept through its terms.**
  The geometry is the same for every term of a type and only
  the reach shrinks, so a list made at the first term would
  serve the rest. Rejected: the terms are the outer loop and
  are dealt among processes, so the lists of every pair of
  atoms and image would have to be stored together (memory
  growing with the cell) and a process does not own every term
  of a type. The saving would be the factor of terms in a cost
  that is already small after this design.
- **The exact region in place of the sphere.** Testing the
  distance from a site to the line **A** to **B** gives a
  shorter list. Rejected for now as more arithmetic in the
  maker for entries that cost one comparison each.
- **A list by pair of exponents.** It would remove even the
  comparison, at the price of making hundreds of lists where
  one will do.
- **Keeping the present loops and making `findLatticeVector`
  faster.** It leaves the count of tests, which is the defect.
- **Boxes in space at once.** It is the right end point for
  very large cells (50.7) and is deliberately left as a second
  step behind one interface, so that the first step can be
  checked against the present code on its own.

**Noted for later exploration** (the programmer, 2027-01-01). The
first rejection above is of one way of doing it, not of the
idea. A list made at the first term of a potential type could
tell the later terms of that type more than the one bit of
`anyElecPotInteraction` does: not only whether a pair of atoms
and an image has any site in reach, but which sites, so that a
later term would begin from a list already made and only narrow
it. The two obstacles to be got round are the ones named there:
the memory of holding the lists of every pair of atoms and image
at once, and that a process does not own every term of a type.
Ways that might be looked at: keeping only a count or a short
summary for each pair and image in place of the list; dealing
whole potential types to a process in place of single terms; or
making the pair of atoms the outer loop and the terms of a type
the inner one, which is a change to the deal of DESIGN 9.5 and
to how the terms are written to the file. None of these is
designed or costed. It is to be taken up only after this design
is coded and its own gain is measured, since that gain decides
how much is left to win.

### 50.9 What Must Be Shown Before It Is Accepted

To be carried into the PSEUDOCODE section as its checks.

1. **The same integrals are computed.** A count of the calls of
   `electron3CIntg` for each case of `l1l2switch`, before and
   after, on the four structures of note section 12.7. The
   counts are to be equal, or to differ only by images at the
   edge of reach (50.4, item 2), each such difference
   explained.
2. **The same energies.** Total energies before and after agree
   to 1e-9 Hartree with equal numbers of iterations, on cells
   of few atoms with many images and on the 72-atom cell, with
   one k-point and with several, on one process and on several.
3. **The flags behave the same.** The number of pairs of atoms
   and images skipped through `anyElecPotInteraction` is the
   same before and after for every term.
4. **The time.** The stage before and after on the 72-atom
   cell, with the count of tests made while making the lists.
5. **The table of lattice vectors.** No run of the reference
   set stops with the new message of 50.4, item 3.

### 50.10 The Programmer's Rulings (2027-01-01)

1. **The stop when the lattice table is too short** (50.4,
   item 3). Today the site loops say nothing in that case; the
   design makes it an error with a message. RULED: the design
   stands.
2. **The nuclear stage** (50.6). RULED: it is done too, but
   after the electronic stage has been coded and checked.
3. **The other places with the same pattern.**
   `gaussOverlapHamPSCF` in the same file holds the same two
   loops over sites and images, written inline. The force
   routines (`forces.F90`) also walk the potential sites with
   `findLatticeVector`; they were not read for this section.
   None of these has been measured. RULED: the list is to be
   applied to every case where it is relevant. Each needs its
   own seam inventory before it is specified, and they follow
   the electronic stage in the order: nuclear stage,
   `gaussOverlapHamPSCF`, forces.
4. **The loss in small cells.** The electronic stage as coded is
   2.1 times faster for a 72-atom cell and 3% to 8% slower for
   cells of 2 to 6 atoms (PSEUDOCODE 81.13). RULED: accepted.
5. **The nuclear stage and `gaussOverlapHamPSCF` now.** RULED, on
   the commit of the electronic stage: do the same work on both,
   though they cost less. They are 50.6 as amended, 50.11, and
   PSEUDOCODE 82 and 83.

### 50.11 The Hamiltonian After the Cycle: `gaussOverlapHamPSCF`

After the self-consistent cycle the Hamiltonian is built again on
another set of k-points, from the converged coefficients of the
potential. `gaussOverlapHamPSCF` does that in one pass: for a pair
of exponents of a pair of atoms it adds the kinetic energy, then
every Gaussian of the potential of every type, each times its
coefficient, and the nuclear term of every type. So where the
cycle has one stage for each term of the potential, this routine
holds all the terms inside the loop over pairs of exponents:

```
pair of atoms, image of atom 2
   pair of exponents
      potential type
         Gaussian of that type's potential, then its nucleus
            site of the type          <- tested every time
               image of the site
```

The test of a site is therefore made once for each Gaussian of
the potential, for each pair of exponents: more often than
anywhere in the cycle.

The lists of 50.6 (as amended) serve unchanged: one list for each
potential type, made once for a pair of atoms and an image, with
the radius of the widest reach of that type. The widest reach is
that of the smallest exponent among the type's Gaussians and,
where the charge factor is not below `smallThresh`, its nuclear
exponent. Every Gaussian of the type then reads the type's list
and stops at the first entry beyond its own reach; a tight
Gaussian, and the nucleus above all, reads very few.

Two things are particular to this routine.

- **The coefficients are counted, not looked up.** The routine
  walks the coefficients of the potential with a counter that it
  advances for each Gaussian of each type in turn. Once types out
  of reach are passed over, the counter can no longer be advanced
  in step, so the place of each type's first coefficient is
  worked out once, before the loops.
- **The reach is computed from the exponents**, not read from the
  tables `alphaPotDist` and `alphaNucDist`. That is kept, and the
  radius of a list is computed by the same expression, so that
  the widest pair of exponents and its list agree to the last
  bit.

The sum is unchanged for the reasons of 50.4. The kinetic energy
and mass velocity terms do not touch the sites and are not
changed.
