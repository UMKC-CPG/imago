# Factorizing the Lattice Sums of the Three-Centre Integrals

Date: 2026-12-31. A working note: nothing here is binding and nothing
has been decided. It records a reading of E. E. Lafon, "A Factorizable
Formulation of Tight Binding", J. Comput. Phys. 83, 185-200 (1989),
against the integral routines of `imago`, and two extensions of the
paper's idea that came out of the discussion.

**Nothing in this note has been run.** Every count and every gain
in sections 1 to 9 is derived on paper from the cutoff formulas of
`src/imago/gaussRelations.f90` and the exponents of the shipped
database. Section 9 says what would have to be measured first.

Section 10 was added later the same day. It concerns the routine
that computes one integral, apart from any lattice sum, and it
corrects several statements made in the discussion before they were
checked. Its counts of operations were made on the generated source,
and the one timing in it is of a stand-alone program, not of the
engine.

Section 11 was added after that. It lists every power with an
exponent that is not a whole number in the Fortran sources, with
what the compiler makes of each form and what each costs. Its
timings too are of stand-alone programs.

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
- For one integral, with no lattice sum, the separated form costs
  about the same arithmetic as the present recurrences (section 10).
  It makes the lattice sums possible; by itself it is not faster.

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
  factorization of a lattice sum reduces. A sum separated by
  direction evaluates one exponential for each image along each
  direction: 3N of them, where the present routine evaluates one for
  each of the N^3 images. That is 9 against 27 for three images
  along each direction, and 3 against 1 for a single image, which is
  why a large cell must stay on the present routine. (For a single
  image the form of section 10.5 keeps one exponential in front of
  the three tables, so it loses nothing, but it gains nothing.)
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
- **For section 10:** a count of calls for each case of
  `l1l2switch` in a few typical materials; a profile of the stage
  that separates the tests, the exponential and power calls, and the
  arithmetic; and the vector overlap routine timed again with the
  wider instructions and the vector math routines enabled.

## 10. The Routine for One Integral

The discussion went on from the lattice sums to the routines of
`src/imago/gaussIntegrals.f90` themselves: the vector versions tried
before the move to `imago`, the chain of tests on `l1l2switch`, and
whether the recurrences should be written out as explicit terms.
Several first answers were too strong. This section records the
corrected positions. All of it comes from reading the sources and
counting; none of it is timed.

### 10.1 The Order of the Tests on `l1l2switch`

**First statement, withdrawn:** that the present order of the tests
is probably wrong. **Corrected:** for a material with s and p
orbitals only, the present order is already the best one.

- The switch is set from the two exponents of the pair, not from the
  material. Each exponent carries the highest angular momentum that
  uses it. The widest exponents of an atom are used by all of its
  orbital types, the tightest by s alone.
- A pair of wide exponents reaches third centres out to 12 to 20
  Bohr; a pair of tight ones reaches only the nearest. Most calls
  therefore come from wide pairs, and wide pairs carry the highest
  angular momentum the two atoms have.
- In `electron3CIntg` the order of the tests is 34, 17, 33, 65, 129,
  18, 66, 130, 20, 36, 68, 132, 24, 40, 72, and 136 last. Case 34 is
  p with p, case 68 is d with d, case 136 is f with f.

So in a material of s and p orbitals the commonest case is tested
first. With d orbitals the commonest case is tested eleventh, and
with f orbitals last. The order is poor only for the less common
materials. The chain is expected to be cheap in any case: the value
does not change within the loop over images, so the processor
guesses the outcome of each test correctly, and each call also makes
one exponential and one power call that should cost more than the
whole chain.

Two changes remain worth considering. The switch depends on the
alpha pair alone, yet it is recomputed and tested inside the
innermost loop over images in `electronicPE`. One routine for each
case, chosen once for the alpha pair and given the whole list of
third centres, would remove the tests and allow the quantities of
section 10.6 to be computed once. A `select case` on an index from 1
to 16 is the small interim change.

### 10.2 The Vector Routines and the Cache

`src/imago/gaussIntegrals.vec.f90` is the file of the old tree
(`v34/src/olcao`) with a licence header added. Of its routines only
`overlap2CIntgVec` was ever called, from `integralsSCF.vec.F90`;
`electron3CIntgVec` has no caller. The earlier test was therefore
made on the cheapest stage.

The routine computes one element for every alpha pair, then the next
element for every alpha pair, with arrays `pc(pairs,20,20)` and
`sh(pairs,16,16)`.

**First statement, withdrawn:** that these arrays, 1.4 MB and 0.9 MB,
fall out of the fastest memory and that this explains the slow
result. Those sizes are for f with f and all 441 pairs of two atoms
with 21 exponents each. **Corrected:** only the columns that are
touched count.

- The compute nodes (Xeon Gold 6252) have 32 KB of the fastest
  memory for each core, which is 4,096 double-precision numbers, and
  1 MB at the next level, which is about three times slower to
  reach.
- For s and p only, about 47 columns are touched: 16 Cartesian
  elements, 16 results, and the work arrays. With 441 pairs that is
  about 166 KB; with the hundred or so pairs that survive the test
  on distance it is about 38 KB.
- With d orbitals it is about 640 KB for 441 pairs, and with f
  orbitals more than 2 MB.

For the common case the cache is at most a small cost. The larger
cost is expected to be this: the present routine computes the 16
elements of an s and p pair in about 30 operations on values the
processor holds internally, with almost no traffic to memory, while
the vector routine reads two or three columns from memory and writes
one for every element. The caller adds to it by building lists of
segments for every atom pair and image and by scattering the results
through a list of indices.

If the kernels are vectorized again, the loop to vectorize is the
one over third centres for a single alpha pair. Every third centre
takes the same path through the code, so no segments are needed and
the arrays stay small.

### 10.3 The Width of the Vectors and the Math Routines

- A processor can apply one instruction to several numbers at once.
  The instructions that every 64-bit Intel or AMD processor has
  handle two double-precision numbers. Later processors handle four,
  and these nodes handle eight. Unless told otherwise the compiler
  uses only the two-wide instructions, so that the program runs on
  any such processor. The option `-march=native` lets it use all
  that the build machine has; the executable then fails on an older
  node.
- The exponential and the general power are routines of the math
  library, not instructions of the processor. The library has
  versions that take several numbers in one call, and the file that
  tells gfortran of them is present on this system
  (`/usr/include/finclude/math-vector-fortran.h`). As far as is
  known here, gfortran uses them only when allowed to relax the
  strict rules of rounding (`-ffast-math` or a narrower option).
  Whether the gfortran 15.2 of the conda environment finds that file
  has not been checked.

The release build for gfortran is `-O3` alone (`CMakeLists.txt`). The
earlier vector test is therefore expected to have run two numbers at
a time, with the exponential still called once for each pair. That
limits the gain to less than a factor of two before the costs of
section 10.2 are counted.

### 10.4 An Array Element or a Written-Out Expression

The question was whether, at low angular momentum, a line such as

```fortran
pc(1,20) = PB(3)*pc(1,7) + inv_2zeta*(2*pc(1,4))
```

would be better with `pc(1,7)` and `pc(1,4)` replaced by their own
expressions, in the way a sort changes to a simpler method for a
short list.

**First statement, withdrawn:** that the cost of the present form is
a chain of dependent loads and stores. **Corrected:** the compiler
treats the two forms almost alike, and there is no size at which the
written-out form wins.

- An element of a local array with fixed indices is not a costly
  reference. Once `pc(1,4)` has been assigned, the compiler knows
  the value and uses it directly where `pc(1,7)` needs it.
- Every lower element is itself a required result of the same case:
  `pc(1,4)` and `pc(1,7)` are outputs of case 129. Writing their
  expressions into `pc(1,20)` either repeats the arithmetic or, if
  the compiler recognises the repeat, gives the same machine code.
- Writing an expression out helps only where the intermediate value
  is needed nowhere else, which does not happen in these routines.

The count for f with f in `overlap2CIntg` is 794 multiplications and
316 additions for 400 elements, fewer than three operations for each
element. The recurrences are already economical.

### 10.5 The Separated Form, by Example

**First statement, withdrawn:** that the separated form is a better
routine for one integral. **Corrected:** it costs about the same.

The present code reaches the element "xy on atom 1, xyz on atom 2"
of the overlap in two steps, each of which refers to complete
three-dimensional elements:

```fortran
pc(2,11) = PA(1)*pc(1,11) + inv_2zeta*(pc(1,10))
pc(8,11) = PA(2)*pc(2,11) + inv_2zeta*(pc(2,9))
```

The separated form first fills three small tables, one for each
direction, indexed by the power on each atom:

```fortran
X(1,1) = PA(1)*PB(1) + inv_2zeta
Y(1,1) = PA(2)*PB(2) + inv_2zeta
Z(0,1) = PB(3)
Z(0,2) = PB(3)*PB(3) + inv_2zeta
Z(0,3) = PB(3)*Z(0,2) + inv_2zeta*(2*Z(0,1))
```

and every element is then one entry of each table multiplied
together:

```fortran
pc(8,11) = preFactorOL * X(1,1) * Y(1,1) * Z(0,1)
pc(1,20) = preFactorOL * Z(0,3)
```

The results are the same. The last line of the tables is the
recurrence for `pc(1,20)` of section 10.4, in one direction.

- **Arithmetic.** About 800 multiplications for the 400 elements and
  about 100 operations for the tables, against the 794 and 316
  counted above. No saving worth the name.
- **Form.** Recurrences occur only in three tables of 16 entries.
  The 400 elements become one short loop over a fixed list of
  indices, where the generated code has several hundred lines for
  each case. With `powX`, `powY` and `powZ` holding the powers of x,
  y and z of each of the 20 Cartesian functions (for function 8,
  which is xy, they are 1, 1 and 0), the whole block is

  ```fortran
  do fn2 = 1, lastFn2
     do fn1 = 1, lastFn1
        pc(fn1,fn2) = preFactorOL &
              & * X(powX(fn1),powX(fn2)) &
              & * Y(powY(fn1),powY(fn2)) &
              & * Z(powZ(fn1),powZ(fn2))
     enddo
  enddo
  ```

  and the 16 cases of `l1l2switch` differ only in `lastFn1` and
  `lastFn2`, which are 1, 4, 10 or 20 for s, p, d or f. Whether the
  references through the lists of powers make this slower than the
  straight lines of the present code for the small cases is not
  known. It serves the integrals that are products by direction:
  the overlap and the electronic potential, and with three such
  products the kinetic energy and the momentum. The nuclear
  potential is not of this kind.
- **Lattice sums.** The tables are the quantities that sections 2, 5
  and 6 add over images. This is the one place where a saving
  appears.

### 10.6 The Power 1.5 and Other Repeated Work

- `(pi/(a1+a2))**1.5` depends on the pair of exponents alone, and
  for three centres `(pi/(a1+a2+a3))**1.5` depends on the triple.
  Both can be computed once and stored. `alphaPotDist` in
  `gaussRelations.f90` is already a table over those triples, so a
  second table of the same shape fits the code as it stands.
- A power with a whole-number constant, such as `x**2`, is turned
  into multiplications by gfortran. A power with a real exponent,
  such as `x**1.5`, becomes a call to the general power routine,
  which costs far more. Writing it as `x*sqrt(x)` in the generator
  avoids the call with no compiler option, because the square root
  is an instruction of the processor. This one point was timed, in a
  stand-alone program (`jobs/claude/lattice_sum_factorization/`
  `pow_test/`, gfortran 15.2, `-O3`, one call after another): 63 ns
  for the real power, 15 ns for `x*sqrt(x)` and 19 ns for one
  exponential, each including about the same small cost of the loop.
  The two forms differed by at most 2.2e-16 of the value, which is
  one unit in the last digit.
- `electron3CIntg` is called once for each third centre, and on
  every call it recomputes the sum of the two exponents, `xi` and
  the weighted centre `P`, which depend on the alpha pair and the
  two atoms only.

For materials of s and p orbitals, removing the power call and this
repeated work is the change most likely to pay, and it is the
simplest of those discussed.

### 10.7 The Deal Across Processes

The electronic potential stage is dealt to processes by potential
term: each process runs the whole of `gaussOverlapEP` for its terms.
A factorized sum would lie inside `electronicPE`, two levels below
the deal, so the deal, the mask of excluded cells and the writing of
each term would be unchanged. For sweeps of small cells, separate
jobs run side by side are expected to use the cores better than one
job divided among them.

## 11. Real Powers Throughout the Source

Section 10.6 found that `x**1.5` is a call to the general power
routine of the math library. This section records a search of every
Fortran source under `src/` for powers of that kind. Nothing has
been changed. The generator of the integrals and its output are
named in the claim of another session (`force_frame`), and the
programmer has said they will be released to this work.

### 11.1 What the Compiler Makes of Each Form

One small function for each form was compiled with gfortran 15.2 at
`-O3` and the machine code was read (`pow_forms.f90` in
`jobs/claude/lattice_sum_factorization/pow_test/`):

| Written as | Becomes |
|---|---|
| `x**2`, `x**3`, `x**5` | multiplications |
| `x**2.0_double` | one multiplication |
| `x**3.0_double` | a call to the general power routine |
| `x**0.5`, `x**1.5`, `x**0.25` | a call to the general power routine |
| `x**(1.0_double/3.0_double)` | a call to the general power routine |
| `x**n`, `n` an integer variable | a call to a helper that multiplies |

A whole-number exponent is therefore safe only when it is written as
an integer. The value 2.0 is the one exception.

### 11.2 What Each Costs

Timed as in section 10.6, with `pow_test.f90` and `root_test.f90` in
the same directory: one call after another, each figure including
about the same small cost of the loop.

| Power | Time | Special form | Time |
|---|---|---|---|
| `x**1.5` | 63 ns | `x*sqrt(x)` | 15 ns |
| `x**0.5` | 59 ns | `sqrt(x)` | 9 ns |
| `x**0.25` | 59 ns | `sqrt(sqrt(x))` | 15 ns |
| `x**(1/3)` | 60 ns | `cbrt(x)` | 37 ns |

The square root is an instruction of the processor. The cube root is
not, and Fortran has no intrinsic function for it; `cbrt` is the
routine of the C math library, reached through a short interface
block. The sums of the two forms agreed to every printed digit in
each of the four tests.

The engine is built through `h5pfc`, and these programs were built
with plain `gfortran`. The times should be confirmed in the engine.

### 11.3 Where They Occur

**Once for every call of an integral routine.** This is the only
place where a gain in run time is expected.

- `**1.5` in nine routines of `src/imago/gaussIntegrals.f90`:
  `overlap2CIntg`, `kinetic2CIntg`, `electron3CIntg`,
  `momentum2CIntg`, `massvel2CIntg`, `dipole3CIntg`,
  `dkinetic2CIntg`, `doverlap2CIntg` and `delectron3CIntgCB`. The
  nuclear routines do not contain it.
- `Koverlap2CIntg` writes a square root as a power: `(zeta)**0.5`
  seven times and `(pi/zeta)**0.5` once.
- The same lines are in the templates of the generator: 25 in
  `src/scripts/osrecurintgana.py` and 2 in
  `src/scripts/osrecurintgnum.py`. They are also in
  `src/imago/gaussIntegrals.vec.f90` (4 lines) and in the test
  program `src/imago/auxiliary/gaussIntgTest.f90`.

**Once for every mesh point in every iteration**
(`src/xcFunctionals.f90`).

- Cube roots and four-thirds powers in `ceperleyAlder`, in the von
  Barth and Hedin routine near line 1074, in `exchangeUnpol`, in
  `exchangeRelCorrection`, in `pbeExchange` and in `pbeCorrelation`.
- The spin-polarized routines make four calls on
  `1 + spinFraction` and `1 - spinFraction`: two four-thirds powers
  and two cube roots. A four-thirds power is the number times its
  cube root, so two calls would serve.
- `pbeCorrelation` takes the cube roots of two quantities of which
  one is a constant divided by the other. One cube root and a
  division would serve.
- What share of the `Make SCF Potential` stage these calls take is
  not known. A profile should come before any change here.

**Once for each pair of exponents, during setup.** These lie outside
the lattice sums and will not show in the time of a run.

- `src/imago/elecStat.f90`, lines 442 and 1632.
- `src/imago/coreCharge.f90`, lines 424 and 494.
- `src/imago/darwin.f90`, lines 150, 353 and 401.
- `src/imago/potential.f90`, line 179.
- `src/imago/kpoints.f90`, line 1664.

**The other programs,** all of which run for a short time.

- `src/atomSCF/exchCorrSubs.f90` has `x**3.0_double` in six places.
  Written `x**3` it would be two multiplications.
- `src/atomSCF/computeElectPot.f90`, `src/atomicBasis/atomXC.f90`,
  `src/contract/normalization.f90` and `src/gaussFit/gaussFit.f90`
  have cube roots or fourth roots written as powers.
- The powers `**2.0_double` in `src/atomSCF/` are harmless, by the
  table of section 11.1.

**Integer variables as exponents.** `src/imago/mathSubs.f90`, lines
361 to 363 (the rotation functions used for the bispectrum), and
`src/atomicBasis/radialTerms.f90`. These use the helper that
multiplies and are of no concern.

### 11.4 The Order of Work

1. The generated integrals, by changing the templates of the
   generator and generating `gaussIntegrals.f90` again, once those
   files are released.
2. `src/xcFunctionals.f90`, after a profile of the stage.
3. The setup routines and the other programs, for the sake of
   uniform style only.

Every such change moves a result by about one unit in its last
digit (section 10.6 measured 2.2e-16 of the value for `x**1.5`), so
a comparison with stored values needs a tolerance. Each file is to
be checked against the claims of the other sessions before it is
edited, and a change to the generated integrals needs the governing
PSEUDOCODE section to state the form of the prefactor first.

Step 1 is done: PSEUDOCODE 77, commit `c90b52b`, finding HOT-002 of
`dev/campaigns/performance.md`.

Steps 2 and 3 were done together on 2027-01-01, for the sake of
what students read and not for speed (section 11.5): PSEUDOCODE 79.
The cube root and the power 3/2 are functions of `O_MathSubs`, whose
file moved to `src/mathSubs.f90`. The sites listed in 11.3 are at
other line numbers since.

### 11.5 The Profile of the Functionals (step 2)

**The answer: the functionals are 1% to 3% of a run, and their
powers are not worth changing for speed.** The time of the stage is
somewhere else, and that is the finding of this section.

**How it was measured.** Clock readings were added to a copy of
`scfExchCorrPot.F90` in an export of the sources
(`jobs/claude/lattice_sum_factorization/tree/`), never to `src/`.
They time the loop over the potential sites and three parts of it:
forming the densities at the mesh points, the two calls to
`evaluateFunctional` (at the total density and at the core density),
and adding the answers to the running integrals. The deck is the one
of PSEUDOCODE 77.8: quartz repeated 2 x 2 x 2 (72 atoms), gamma
point, one process, run once for each functional
(`profile_runs.sh`; the lines the engine wrote are in
`profile_runs/collected/`). One run of each, on a shared node.

**Seconds in one iteration**, in this order: the whole `Make SCF
Potential` stage; the loop over the sites; of that loop, the
densities, the functional and the accumulation; and what is left of
the loop, which is the three reads from the HDF5 file made for every
site (the count of points, the weights, and the values of the
potential Gaussians at the points, `exchRhoOp`).

- Wigner (code 100): 0.605; 0.339; 0.013, 0.060, 0.014; 0.252.
- Ceperley and Alder (101): 0.679; 0.413; 0.013, 0.136, 0.013;
  0.251.
- Hedin and Lundqvist (102): 0.626; 0.362; 0.013, 0.085, 0.013;
  0.251.
- von Barth and Hedin, spin polarized (151): 0.732; 0.461; 0.019,
  0.171, 0.018; 0.253.
- PBE (200): 4.494; 2.499; 0.125, 0.364, 0.046; 1.964.

**The functional's share.**

- Of the stage: Wigner 10%, Hedin and Lundqvist 14%, Ceperley and
  Alder 20%, von Barth and Hedin 23%, PBE 8%.
- Of the whole run (83 s, 83 s, 82 s, 104 s and 138 s): 0.7%, 1.0%,
  1.6%, 1.6% and 2.9%.
- For each mesh point (306,912 points; 629,680 for PBE), both calls
  together: 197 ns, 277 ns, 442 ns, 556 ns and 578 ns.

The powers are a large part of the functional's own time: Wigner
makes three calls of about 60 ns in each evaluation, which is most
of its 98 ns. But the most that could be saved is a part of a share
that is itself under 3% of the run. Fortran has no cube root
function; the one of the C library measured 37 ns against 60 ns
(section 11.2), so the saving would be about a third of the
functional's time, or less than 1% of a run. Fewer calls in the
spin-polarized routines (section 11.3) would save a little more of
the same small share.

**Where the time of the stage is.** Three quarters of the loop is
reading from the file: 0.25 s of 0.34 s for Wigner and 1.96 s of
2.50 s for PBE, in every iteration, for values that do not change
from one iteration to the next. For PBE the array read is four
times as large (the values of the Gaussians and their three
derivatives) and the mesh has twice the points. A further 0.27 s of
the stage (2.0 s for PBE) lies outside this loop and was not divided
by these clocks.

**What follows.**

- Step 2 of 11.4 is withdrawn as a matter of speed. If the powers
  of `src/xcFunctionals.f90` are changed, it is for uniform style,
  with step 3.
- The reads of the mesh in every iteration are the larger target of
  this stage: keeping the mesh arrays in memory between iterations
  where they fit. This is a question for ARCHITECTURE (memory
  against time, and each process holds its own sites), and nothing
  is proposed here beyond naming it.
- The part of the stage outside the loop is not yet measured.

## 12. Speed Actions Not Yet Taken

Written 2027-01-01, after PSEUDOCODE 77 and 79 were coded. Every
item is something this note found or proposed and that has not been
done. They are ordered within each group by expected gain against
effort, as judged that day; the judgments are estimates where the
item says so.

### 12.1 Measured Already, Not Acted On

1. **Keep the exchange-correlation mesh in memory between
   iterations.** Three quarters of the loop over the potential
   sites in the `Make SCF Potential` stage is reading mesh arrays
   from the HDF5 file, in every iteration, though they do not
   change: 0.25 s of 0.34 s for Wigner and 1.96 s of 2.50 s for PBE
   on 72 atoms (section 11.5). It trades memory for time, and each
   process holds its own sites, so it is a question for
   ARCHITECTURE first. This is not an integral, but it is the
   largest known waste that this work found.
2. **Divide the rest of that stage.** About 0.27 s in each
   iteration (2.0 s for PBE) lies outside the loop that was timed.

### 12.2 The Lattice Sums (sections 2 to 8)

None of these has a DESIGN section. All four serve sweeps of small
cells and do little for large ones.

3. **Lafon's separation for rectangular cells.** The sum over N^3
   images becomes 3N. The electronic potential stage gains 10 to 75
   times for cells of about five atoms, and nothing for cells of
   243 atoms or more (section 4).
4. **The partial cases by right angles** among the re-based lattice
   vectors: two right angles give N + N^2, one gives about N^2 to
   2 N^2 (the primitive cells of fcc and bcc). Re-basing is needed,
   rotation is not (sections 6 and 7).
5. **The nested sum for general cells,** with the recurrence along
   a row that reduces the number of exponentials (section 5).
6. **A local choice between the present routine and the separated
   one,** by the number of images for each pair of exponents and
   each site, with the break-even number found from test runs
   (section 8).

### 12.3 The Routine for One Integral (section 10)

7. **The measurements that were put off:** a count of the values of
   `l1l2switch` in real runs; a division of the time inside the
   electronic potential stage among the exponential, the prefactor,
   the recurrences and the loops around them; and the old
   vectorized overlap routine timed again. Items 9 to 12 should not
   be chosen without these.
8. **Compiler flags.** The release build is `-O3` alone.
   `-march=native` would permit AVX-512 on the present machine, and
   the header of the vector math library is installed. It costs one
   build and one pair of runs to find out, and needs a decision
   about the machines a binary must run on. The cheapest item here.
9. **Work out once what depends only on the pair of exponents.**
   After section 77 the prefactor still takes a square root and a
   division for every integral, and the same pair of exponents
   recurs for every image and every site. A table for each pair
   would take both out of the loop over images.
10. **Exponentials in batches.** The exponential of the Gaussian
    product (19 ns) is now the largest single call in an integral.
    Gathering the arguments over the loop of images and calling a
    vector exponential is the one place where vectorization looks
    promising, unlike vectorizing the recurrences element by element
    (section 10.2).
11. **Explicit terms in place of references to earlier elements**
    for low angular momentum. The recurrences were found lean
    already (sections 10.4 and 10.5), so little is expected; not
    measured.
12. **A routine for each value of `l1l2switch`** in place of the
    chain of tests. The order of the chain is already the best for
    s and p (section 10.1), so the gain is expected to be small
    unless the count of item 7 shows d and f leading somewhere.

### 12.4 How the Work Is Shared and Where It Is Cut Off

13. **Deal pairs among the processes by their cost.** Task F31
    measured 2.6 times on four processes for the pair walks of the
    force; the same applies to the integral stages.
14. **Looser or graded cut-offs.** The thresholds are 1e-16
    throughout. A looser one for the far images of diffuse pairs
    would reduce the number of images directly. It changes results,
    so it needs a study of convergence first.

### 12.5 Where to Begin

Item 8, because it costs so little. Then item 7, because it decides
among items 9 to 12. Items 3 to 6 are the large gain for sweeps of
small cells, and are a design project of their own.

The build tree and the engine with clocks that items 7 and 8 could
reuse are in `jobs/claude/lattice_sum_factorization/` for as long as
that directory is kept.

### 12.6 The Compiler Flags (item 8), Measured 2027-01-01

**The answer: one flag, `-march=x86-64-v3`, makes the electronic
potential stage 16% faster and the run 9% faster, and a binary built
with it should run on every kind of node of the cluster.
`-march=native` gave nothing beyond it.**

Three engines were built from the same sources (`build_flags.sh`),
with gfortran 15.2 and the release flags of the package, differing
in one added flag. Each ran the 72-atom quartz cell (gamma point,
Wigner, one process) three times, in turn with the others
(`flag_runs.sh`, results in `flag_runs/`), on a Xeon Gold 6252.
Seconds, as the mean of three; the repeats of a stage differ by 0.7 s
at most.

| Stage | `-O3` alone | `x86-64-v3` | `native` |
| --- | --- | --- | --- |
| Electronic potential integrals | 51.3 | 43.0 | 43.4 |
| Nuclear potential integrals | 3.3 | 2.8 | 2.8 |
| Exchange-correlation mesh | 4.1 | 3.7 | 4.1 |
| Make SCF potential (10 calls) | 6.3 | 6.3 | 6.3 |
| Whole run (wall clock) | 94.4 | 85.3 | 86.1 |

The three total energies agree to 1.8e-11 Hartree, with the same
number of iterations. They are not equal to the last digit: with
these flags the compiler joins a multiplication and an addition
into one instruction that rounds once.

**What the flag means.** `x86-64-v3` is a named level of the
processor family: everything up to AVX2 (vectors of four double
precision numbers) and the fused multiply and add. Intel processors
have had it since 2013 and AMD processors since 2015 or so.
`native` means whatever the building machine has, which here adds
AVX-512.

**Why `native` adds nothing here.** On this processor gfortran
chooses vectors of four numbers even when vectors of eight are
allowed, because the wider instructions slow the clock of these
Intel processors. The native engine holds four instructions on the
wide registers in all.

**Forcing the wide vectors makes it slower.** A fourth engine was
built with `-march=native -mprefer-vector-width=512`
(`build_w512.sh`; it holds 6,743 instructions on the wide registers)
and run three times in turn with the first two (`flag_runs_w512/`,
same node). Seconds, mean of three:

| Stage | `-O3` alone | `x86-64-v3` | native, width 512 |
| --- | --- | --- | --- |
| Electronic potential integrals | 51.2 | 43.6 | 48.5 |
| Nuclear potential integrals | 3.3 | 2.8 | 3.2 |
| Whole run (wall clock) | 95.5 | 87.1 | 92.9 |

So on this processor the compiler's own choice of the narrower
vector is the right one, and the wide vectors give back most of the
gain. Its energy agrees with the others to 1e-11 Hartree. A build
made ON a Sapphire Rapids or an AMD Zen 4 node, where the wide
instructions cost less, was not tried.

**On an AMD node** (an EPYC 7713, which has AVX2 and FMA and no
AVX-512; job 20392435, `flag_runs_amd/`, two runs of each engine):

| Stage | `-O3` alone | `x86-64-v3` |
| --- | --- | --- |
| Electronic potential integrals | 37.4 | 32.5 |
| Nuclear potential integrals | 2.5 | 2.45 |
| Whole run (wall clock) | 72.2 | 67.3 |

The engine of level `x86-64-v3`, built on the Intel node, runs there
and gains there: 13% on the stage and 7% on the run, with the same
energy as the plain engine on that node to every printed digit. The
engine built with `-march=native` on the Intel node stops there at
once: "Program received signal SIGILL: Illegal instruction". That is
the hazard of `native` on a mixed cluster, seen and not only
predicted.

**The nodes of the cluster**, from `sinfo`: AMD nodes of 96, 128
and 256 processors, and Intel nodes named Skylake, Ice Lake and
Sapphire Rapids. The Skylake kind and one AMD kind (128 processors)
have now run the engine of level `x86-64-v3`. The other kinds are of
that level by their make and were not run on.

**Where the gain is not.** The secular equation (23.7 s of the run)
is in the LAPACK library of the system and is untouched by a flag of
ours; that is a question of which library is linked. The potential
stage is reads from the file (12.1).

**What was done about the build.** The programmer ruled on
2027-01-01 that the level is a setting of the build with
`x86-64-v3` as its default. It is `IMAGO_MARCH` in the top-level
`CMakeLists.txt`, described in ARCHITECTURE 4.3 and in `BUILD.md`.

- One build for all nodes at that level takes the whole measured
  gain and puts nothing in a user's way on this cluster. Separate
  builds for each kind of node are not made: the only wider choice
  measured was slower.
- A machine older than the level (an engine built for it stops
  there with "Illegal instruction") sets `-DIMAGO_MARCH=none`. The
  machines of nanoHUB have not been looked at.
- The setting acts for gfortran on x86-64, and needs gfortran 11 or
  later for that name; for ifort the like flag is `-xCORE-AVX2` and
  is not wired in.
- The setting was tried by configuring in this work's directories:
  the default adds `-march=x86-64-v3`, `none` adds nothing, and a
  name the compiler does not know is reported and left out. The
  fourth engine above was built through it (`IMAGO_MARCH=native`).
  The installed programs are unchanged until they are rebuilt.

### 12.7 The Kernel Measurements (item 7), 2027-01-01

All in
`jobs/claude/lattice_sum_factorization/`: `kernel_runs.sh`,
`kernel_more.sh`, `add_kernel_counters.py`, `kernel_bench/`.

**The answer so far: the routine for one integral is a small part
of the electronic potential stage. In the 72-atom quartz cell it is
13% of the stage; 87% is the loops around it. The work on the
routine itself (items 9 to 12) is therefore aimed at the smaller
part, and the loops are the target.**

**How it was measured.** The engine of level `x86-64-v3` with
counters in a copy of `integrals.F90`, run as it is and again with
the call of `electron3CIntg` left out (the block it returns set to
zero, all else the same). The counts of the two runs are equal in
every structure, so the loops took the same path. Seconds in the
"compute" part of the stage, one process:

| Structure | With the call | Without | In the routine |
| --- | --- | --- | --- |
| silicon, 2 atoms | 0.410 | 0.286 | 30% |
| quartz, 72 atoms | 44.1 | 38.3 | 13% |
| rutile TiO2, 6 atoms | 2.19 | 1.63 | 25% |
| CeO2, 3 atoms | 1.81 | 1.31 | 28% |

One run of each, so the small cells are rough.

**The counts (quartz, 72 atoms).** 21.0 million pairs of exponents
reach `electronicPE`. For them the loop over potential sites makes
757 million tests, each with a call of `findLatticeVector`, and
keeps 61 million (8%). The loop over images then makes 169 million
tests and 69.4 million calls of the routine: 1.1 calls for each site
kept. So in a cell of this size nearly every test of a site is
wasted, and there is about one image for each site, as section 4
said. In silicon (2 atoms) it is 534 thousand site tests, 325
thousand kept, 3.2 million image tests and 1.5 million calls: 4.7
calls for each site kept.

**The cases of `l1l2switch`**, as shares of the calls:

| Case | silicon | quartz | rutile | CeO2 |
| --- | --- | --- | --- | --- |
| 34 (p, p) | 2% | 51% | 50% | 50% |
| 36 and 66 (d with p) | 28% | 40% | 37% | 5% |
| 68 (d, d) | 70% | 9% | 13% | 0.4% |
| 40 and 130 (f with p) | | | | 29% |
| 72 and 132 (f with d) | | | | 4% |
| 136 (f, f) | | | | 11% |

No case with an s shell alone occurs at all: every exponent of
these bases is used by p functions at least. **This corrects section
10.1**: silicon in the default basis carries d functions on its
wide exponents, and its commonest case (d with d, 70%) is the
eleventh test of the chain, not the first.

**The time of one call** (`kernel_bench`, the same objects as the
engine, third centre varied from call to call; nanoseconds, two
runs where they differ):

| Case | ns | Case | ns |
| --- | --- | --- | --- |
| s, s | 34 | d, d | 104 |
| p, p | 43 to 58 | f with p | 82 to 98 |
| d with s | 39 to 47 | f with d | 211 to 220 |
| d with p | 64 to 95 | f, f | 436 to 443 |

The opening lines of the routine alone take 33 ns: 15 ns for the
sums, the three divisions and the centres; 2 ns for the square
root form of the prefactor; 16 ns for the exponential. So for the
commonest case (p, p) the opening lines are three quarters of the
call and the recurrences one quarter; precomputing what depends on
the pair of exponents (item 9) and batching the exponential (item
10) act on those three quarters, but of a routine that is 13% to
30% of the stage. (A value of the switch that matches no case runs
the f, f code, which is the last `else`; it does not time the chain
of tests, and the chain was not timed apart.) The calls counted in
quartz times these figures give 4 to 5 s, against 5.9 s measured in
the engine.

**The old vector routines are set aside.** The programmer ruled on
2027-01-01 that `gaussIntegrals.vec.f90` is not the way forward and
is not to be analysed further; the file is likely to be removed. A
timing of its overlap routine made that day before the ruling found
it slower than the present routine, which agrees with his old test,
and nothing more is recorded of it. The third measurement of item 7
is closed by this.

**The division of the time around the routine** (finished after
the interim text above; `kernel_runs2/`). Two more runs of the
counting engine: one with the whole loop over images left out
(`IMAGO_KERNEL_SKIP=2`), and one with the tests of the loop over
potential sites made a second time to no effect
(`IMAGO_KERNEL_DRY=1`), so that the added time is the cost of those
tests. The counts of pairs and of sites kept are the same in all
runs. Seconds of the "compute" part and shares of it:

| Part | quartz, 72 atoms | rutile, 6 atoms |
| --- | --- | --- |
| Whole (this set of runs) | 41.8 | 2.19 |
| Tests of the loop over sites | 26.5 (63%) | 0.26 (12%) |
| Loop over images, less the routine | 2.3 (5%) | 0.63 (29%) |
| The routine `electron3CIntg` | 5.9 (14%) | 0.56 (25%) |
| Outside `electronicPE` | 7.2 (17%) | 0.74 (34%) |

The routine's time is taken from the first pair of runs, and the
last row is what remains: the loops over atoms, images of the
second atom and pairs of exponents, and the products with the basis
functions. The second pass over the sites may not cost exactly what
the first does, so the shares are good to a few points, not to the
digit. One test of a site costs about 35 ns, most of it in
`findLatticeVector`.

So in the 72-atom cell nearly two thirds of the stage is spent
finding out that a potential site is out of reach, and in a small
cell that part is minor and the time is spread among the image
loop, the routine and the loops outside.

**What it points to** (not designed, and for the programmer to
rule on): the loop over potential sites is run for every pair of
exponents though the sites within reach depend on the pair of atoms
and the image; a list of the sites in reach, made once for the pair
of atoms at its widest exponents, would replace 757 million tests
by something near the 61 million kept. That belongs with item 13 of
12.4 and comes before any work on the routine.

### 12.8 How a List of the Sites in Reach Would Scale

An analysis, 2027-01-01, in answer to the programmer's question.
Nothing here is measured beyond 72 atoms; the figures for larger
cells are estimates from the counts of 12.7.

**The answer: the list helps more as the cell grows, but in its
simple form it is still quadratic in the number of atoms. Sorting
the sites into boxes in space is the second step that makes the
stage linear.**

**What scales how today.**

- The useful work is linear in the number of atoms. Each atom has a
  bounded number of neighbours within reach, and each such pair
  reaches a bounded number of potential sites.
- The tests of sites are quadratic. For every pair of atoms in
  reach, every pair of exponents and every term of the potential,
  the loop walks all the sites of the cell. The runs show it: the
  tests are 12% of the stage at 6 atoms and 63% at 72. At a few
  hundred atoms they would be nearly all of it.

**Step 1: a list for each pair of atoms.** The sites in reach are
found once for a pair of atoms (and the image of the second), at
its widest exponents, and every pair of exponents and every term
walks that list.

- The tests fall by the number of pairs of exponents times the
  number of terms, which is in the thousands. For 72 atoms the 757
  million tests become well under a million made while building the
  lists, and a cheap comparison of distance for each site listed.
- The list can hold the lattice vector found when it was built, so
  that `findLatticeVector` is not called again inside the loops.
- Building the lists is still quadratic: each pair of atoms looks at
  every site once. By estimate this stays minor up to a few thousand
  atoms, is about a sixth of the stage at ten thousand, and leads
  towards a hundred thousand.
- Memory does not grow with the cell. A list is made for one pair of
  atoms, used and discarded.
- It fits the present deal among processes: each process makes lists
  for its own pairs of atoms only.

**Step 2: boxes in space.** The sites are sorted once into boxes
about as wide as the longest reach. A pair of atoms then looks only
in the boxes near it, so the cost of its list does not depend on
the size of the cell, and the stage is linear. This is the usual
method of molecular dynamics programs. It matters only past a few
thousand atoms.

**Two cautions.**

- The outer loop over pairs of atoms is quadratic as well: every
  pair is tested for reach. It is one cheap test for each pair and
  is small today, but the same boxes would cure it, and the other
  integral stages share that loop.
- For very large cells the secular equation takes over in any case,
  since it grows as the cube of the size of the basis. The integral
  stages matter most from tens of atoms to a few thousand, and in
  that range step 1 alone gives nearly all the gain.

**Suggested shape.** Design step 1 so that the loops which use the
list do not know how it was made; step 2 can then replace the making
of it and touch nothing else. This would begin at DESIGN, with an
inventory of what `electronicPE` and its caller receive and return
(the nuclear potential stage has the same loop in `nuclearPE`).
