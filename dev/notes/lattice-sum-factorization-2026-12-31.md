# Factorizing the Lattice Sums of the Three-Centre Integrals

Date: 2026-12-31. A working note: nothing here is binding and nothing
has been decided. It records a reading of E. E. Lafon, "A Factorizable
Formulation of Tight Binding", J. Comput. Phys. 83, 185-200 (1989),
against the integral routines of `imago`, and two extensions of the
paper's idea that came out of the discussion.

**Nothing in this note has been run.** Every count and every gain
below is derived on paper from the cutoff formulas of
`src/imago/gaussRelations.f90` and the exponents of the shipped
database. Section 9 says what would have to be measured first.

Lengths are in Bohr. "The stage" means the electronic potential
integrals, the time stamp `Electronic Potential Integrals`, which
`dev/campaigns/performance.md` calls the three-centre stage.

## 1. Summary

- Lafon's factorization is exact for the integral that dominates the
  stage, because the potential functions of `imago` are s-type
  Gaussians. It needs no approximation there.
- Its gain is the number of lattice images of a potential site that
  fall inside the cutoff. That number is large in small cells and
  about one in large cells. It would not shorten the large runs,
  where the stage costs hours; it could shorten the stage several
  times over in cells of a few atoms.
- Lafon treats rectangular cells only. The same idea extends to
  every lattice by nesting the three sums instead of separating
  them, and cells with one or two right angles fall in between.
- No rotation of the angular functions is needed, provided the
  engine chooses a suitable set of lattice vectors for the sum. Every
  path from the scripts into the engine allows this except a cell
  given as three arbitrary vectors.
- The choice between the present routine and a factorized one can be
  made inside the loop, for each alpha pair and potential site, from
  the count of images. Only the break-even count is empirical.

## 2. What Lafon Proposes

1. **Separable primitives** (his equations 4.5 and 4.6). A product
   of three Cartesian Gaussians is a product of a factor in x, a
   factor in y and a factor in z. A three-centre integral is then
   three one-dimensional tables multiplied together.
2. **Rectangular cells** (equation 5.5). When the three cell vectors
   lie along x, y and z, the sum over the images of the third centre
   separates as well: a sum over N x N x N images becomes three sums
   of N terms.
3. **Matrix elements directly** (equation 5.6). The Bloch sum over
   the images of the second atom separates the same way, so that the
   individual multicentre integrals are never formed.
4. **The nuclear term** (equations 4.12 to 4.15). The integral of
   `exp(-delta r^2)/r` does not factorize. He replaces that function
   by a fit of four Gaussians.

His test case is a copper film of 33 atoms with a potential fitted
to s-type Gaussians only, the same form `imago` uses.

## 3. How It Meets the Engine

**The electronic potential integral fits exactly.** `electron3CIntg`
in `src/imago/gaussIntegrals.f90` is the overlap of three Gaussians.
The generated code already builds a Cartesian block (`pc`, up to 20
by 20) by one-dimensional recurrences and then converts it to the 16
by 16 block of real spherical harmonics (`sh`). The Cartesian block
is the product Lafon writes down.

**The place where it would attach is narrow.** Lafon's sum over the
images of the third centre is the loop over `n` in `electronicPE`
(`src/imago/integrals.F90`, the loop that calls `electron3CIntg`).
That routine returns one block per alpha pair, already summed over
the equivalent sites and their images. A factorized sum would return
the same block, so the contraction with the basis functions, the
phase factors and the orthogonalization that follow would not change.

**The nuclear term should be left alone.** Lafon's fit cost 0.7 eV
on the 1s level of copper. An all-electron code that reports core
levels cannot accept that. The nuclear stage is also small: about
21 s where the electronic stage took 316 s in the toolchain
comparison of `dev/campaigns/performance.md`.

**The Bloch-sum form (item 3) is a larger change.** In
`gaussOverlapEP` each image of the second atom has its own screening
of the alpha pairs and is contracted before the phase factor is
applied. Equation 5.6 would have to be applied to each primitive
pair and each k-point before contraction. This note does not pursue
it.

**Other integrals.** The overlap, kinetic energy, mass velocity and
momentum integrals separate too, but they are cheap. The derivative
integral `delectron3CIntgCB` used by the forces separates in the
same way as `electron3CIntg` and would need the same treatment if
forces are computed in the runs this is meant to speed up.

## 4. Where the Gain Is

The gain of a factorized sum is about the number of images of one
potential site inside the cutoff. With the default threshold of
1e-16 and the widest silicon exponents (0.12 in the orbital list,
0.15 in the potential list) the cutoff radius is 12 to 20 Bohr,
which is a sphere of 8,000 to 33,000 cubic Bohr.

| Cell | Volume (cubic Bohr) | Images per site | Gain on the stage |
|---|---|---|---|
| KNbO3, 5 atoms | about 440 | about 10 to 75 | perhaps 5 to 20 times |
| SiO2, 243 atoms | about 20,000 | about 0.2 to 1.6 | none |
| SiO2, 1296 atoms | about 110,000 | less than 1 | none |

- **Large cells.** The cost of the stage is the number of atom
  triples times the number of primitive Gaussians, which no
  factorization of a lattice sum reduces. With one image a separated
  sum needs three exponentials where the present routine needs one.
- **Small cells.** The stage is 45 to 77 percent of a small run in
  the time map of the performance ledger. A gain of ten on the stage
  would then shorten the whole run by a factor of about 1.7 to 3.3.
  That matters for sweeps of many small cells and for nothing else.
- **Slabs.** Lafon's own case, a cell short in two directions and
  long in the third, gains in the two short directions.

## 5. The Nested Sum for a General Lattice

This section and the next two are extensions of the paper, not part
of it.

A Gaussian is the same in every orthonormal frame, so the three
factors of section 2 exist in any Cartesian frame. Suppose the sum
runs over three lattice vectors **u**, **v**, **w** such that **u**
lies on a Cartesian axis and **v** lies in a coordinate plane that
contains that axis. Take the axis as x and the plane as xy. An image
of the potential site at (n1, n2, n3) then has

- a z-coordinate that depends on n3 only,
- a y-coordinate that depends on n2 and n3,
- an x-coordinate that depends on all three.

Writing Ix, Iy and Iz for the one-dimensional tables, the sum is

```
sum over n3 of  Iz(n3) * [ sum over n2 of  Iy(n2,n3)
                           * [ sum over n1 of  Ix(n1,n2,n3) ] ]
```

and it is carried out in three levels:

1. **The row sum.** For fixed n2 and n3, add the x tables along the
   row of images in the direction of **u**. A table is at most 4 by
   4: powers 0 to 3 on each of the two orbitals.
2. **The plane sum.** Multiply each finished row by its y table and
   add over n2.
3. **The final sum.** Multiply each finished plane by its z table
   and add over n3.

With N images along each direction:

| Method | Work at each step | Number of steps |
|---|---|---|
| Present | a Cartesian block up to 20 by 20, and its conversion | N^3 |
| Nested | one x table, at most 4 by 4 | N^3 |
| | one product per row | N^2 |
| | one product per plane | N |
| Lafon, rectangular | one table | 3N |

The number of images visited is unchanged; what each visit costs is
much less for d and f functions. For a pair of s functions the block
is one number and the arithmetic does not shrink.

Two further properties:

- **Fewer exponentials.** Along a row the Gaussian factor of
  successive images obeys a recurrence of two terms, so a row needs
  two or three exponentials instead of one for each image. The
  performance ledger found the stage limited by the rate at which
  exponentials can be evaluated, so this may count for as much as
  the smaller tables, and it helps s functions too.
- **The spherical cutoff can be kept.** Each row meets the cutoff
  sphere in one interval of n1. The nested sum can therefore visit
  exactly the images the present loop visits, and the two should
  agree to rounding.

## 6. Cells with One or Two Right Angles

Between the rectangular cell and the general one, part of the sum
separates. Count the right angles among **u**, **v** and **w**, the
vectors chosen for the sum (section 7), not among the cell vectors as
stored:

| Right angles | One-dimensional tables |
|---|---|
| Three | 3N |
| Two | N + N^2 |
| One | about N^2 to 2N^2 |
| None | N^3, nested |

The lattices of each kind:

- **Three:** orthorhombic, tetragonal, cubic.
- **Two:** hexagonal, trigonal in the hexagonal setting, monoclinic,
  and the primitive cell of a base-centred lattice.
- **One:** the primitive cells of the face-centred and body-centred
  cubic lattices.
- **None:** triclinic, rhombohedral.

How each kind is summed:

- **Two right angles** always mean one vector perpendicular to the
  other two. That direction separates completely, as in Lafon, and
  only the oblique plane is nested. Quartz is of this kind.
- **One right angle.** Either the two perpendicular directions
  separate within each layer of the third vector (body-centred
  cubic), or one row sum serves a whole plane of rows (face-centred
  cubic).
- **The stored angles undercount.** The primitive cell of the
  face-centred cubic lattice has three angles of 60 degrees as
  written, and one right angle among the vectors of section 7.

A direction that separates is summed over a box and not over the
cutoff sphere. The result then differs from the present routine by
the images in the corners of the box, which is a difference at the
level of the threshold, 1e-16.

## 7. The Orientation of the Cell, and Why No Rotation Is Needed

The angular functions are fixed in the Cartesian frame of the input.
If the nested sum needed the stored cell vectors to be aligned with
that frame, a cell that was not aligned would require the block of
each shell to be rotated. It does not need that.

**What the scripts hand to the engine.** The engine reads
`CELL_VECTORS` as written and never reorients them
(`readRealCellVectors` in `src/imago/lattice.f90`). The one writer is
`_print_structure` in `src/scripts/makeinput.py`, from `real_lattice`
of `src/scripts/structure_control.py`. That array is filled by:

- **`cell`, triclinic:** **a** on x, **b** in the xy plane.
- **`cell`, monoclinic** (three settings): two vectors on axes, the
  third in a coordinate plane.
- **`cell`, orthorhombic, tetragonal, cubic:** all three on axes.
- **`cell`, hexagonal, and trigonal in the hexagonal setting:**
  **c** on z; **a** and **b** at 60 degrees either side of x,
  neither on an axis.
- **`cell`, rhombohedral:** **a** and **b** either side of x in the
  xy plane; **c** in the xz plane.
- **Primitive cell** (`reduceLatticeVectors` in
  `applySpaceGroup.f90`):
  half-sums of the conventional vectors.
- **LAMMPS import, and the surface cut:** **a** on x, **b** in the
  xy plane.
- **Supercell, reordering, `make_ortho`:** a scaling, a relabelling,
  or components set to zero; no reorientation.
- **`cellxyz`, and the readers of structure files:** exactly as
  given, so arbitrary.

So "**a** on x and **b** in the xy plane" is not guaranteed. The
description of the `cell` keyword in the skeleton documentation of
`structure_control.py` states it for every `cell` input, which is
wrong for the hexagonal and trigonal cells and for one monoclinic
setting. That is a defect of the documentation to be corrected
separately.

**What the nested sum needs.** Only that the lattice contain some
vector on a Cartesian axis and a second vector in a coordinate plane
with it. A lattice sum may run over any set of three vectors that
generates the same lattice, so the engine can choose one:

- hexagonal: **a** + **b** = (a, 0, 0) lies on x; use
  {**a** + **b**, **b**, **c**};
- rhombohedral: **a** + **b** lies on x as well;
- face-centred cubic, primitive:
  {(a, 0, 0), (a/2, a/2, 0), (0, a/2, a/2)};
- body-centred cubic, primitive:
  {(a, 0, 0), (0, a, 0), (a/2, a/2, a/2)}.

Choosing other vectors for the sum only renumbers the images.
Exchanging Cartesian axes only renames the three tables. Neither
touches the angular functions. The engine would look for such a set
once, at the start of the run. A cell in which none exists, one
given by `cellxyz` in an arbitrary orientation, would keep the
present routine throughout.

## 8. Choosing the Routine

A fixed cell size is a poor test, because the cutoff radius depends
on the element and on the alpha pair: one cell can be small for its
widest functions and large for its tightest. The choice can instead
be made where the work is done.

In `electronicPE` the cutoff (`threeAlphaDist`) is known for each
alpha pair and potential site before the loop over images begins.
From it and the vectors of section 7 the number of images along each
direction follows at once. The rule would be:

1. At the start of the run, classify the lattice by section 6, or
   find that no suitable vectors exist.
2. For each alpha pair and potential site, compare the count of
   images with a break-even count. Above it, use the factorized or
   nested sum; otherwise use the present loop.

Consequences:

- Each triple of Gaussians gets the routine that suits it.
- A slab is handled by its actual counts, with no special case.
- A large cell has one image, never takes the new path, and cannot
  become slower.

The one empirical quantity is the break-even count: the ratio of the
costs of the two routines. It probably depends on the angular
momenta of the pair, so it may be a small table. A suite of test
runs would set it. Because it is a property of the two routines and
not of a cell, it should hold from one system to the next.

A second routine for the same integral is also a check on the first.
The generated integrals have had defects before (BUG-033 and BUG-034).

## 9. Open Questions, and What to Measure First

- **The real counts.** A counter on the loop over images in
  `electronicPE`, in a scratch build under `jobs/claude/`, run on a
  few of the cells the sweeps would use, gives the number of images
  for each site directly. That is the upper limit of the gain and
  costs little to obtain. It should come before any design.
- **The cost of the routines.** Only a trial version of the nested
  sum, timed against `electron3CIntg` for each pair of angular
  momenta, will give the break-even count and show whether the gain
  for s and p functions is worth having.
- **Which cells the sweeps use.** If they are mostly primitive cells
  of centred lattices, the cases of one right angle in section 6
  carry the work.
- **Agreement between the routines.** Where a direction separates,
  the two differ at the level of the threshold. Tests that compare
  them need a tolerance.
- **Forces.** Whether `delectron3CIntgCB` must follow.
- **The search for the vectors of section 7** has not been worked
  out as an algorithm. The examples there were found by hand.
- **The level of the chain.** If this goes forward it begins at
  ARCHITECTURE (a second route through the three-centre stage and
  the rule that chooses between them) and DESIGN (the sums of
  sections 5 and 6), with an inventory of what `electronicPE`
  receives and returns before any pseudocode.
