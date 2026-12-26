## 31. Full Precision in the Output of `applySpaceGroup`

*Written 2026-12-25 on the programmer's word, after the shipped
example `skl/silica` was found not to run (TODO R53; ARCHITECTURE
19.14). A repair of one defect in an existing program; it is not a
design of that program, which has no other section in the chain.
Coded the same day by PSEUDOCODE 56; results in 31.6. Not
installed.*

### 31.1 The Defect

`makeinput` does not apply a space group itself. It writes the
cell and the listed atoms to a file `sginput`, runs the program
`applySpaceGroup`, and reads the full (or primitive) cell and all
of its atoms back from a file `sgoutput`
(`StructureControl.apply_space_group` in `structure_control.py`).
Everything `makeinput` later writes about the structure, the
engine's `structure.dat` included, is built from what came back.

`applySpaceGroup` holds the lattice and the positions in double
precision and writes them to `sgoutput` with eight significant
figures (`e20.8`). So the structure the engine is given is the
structure rounded to eight figures.

For a cubic cell this is not seen: an edge of 4.0240 Angstrom, or
half of 5.4307, needs fewer than eight figures. For a hexagonal
cell it is. The second component of the lattice vectors of quartz
(`skl/silica`, a = 4.913 Angstrom) is a sqrt(3)/2 =
4.254782808792947 Angstrom and comes back as 4.2547828, wrong by 2
parts in 10^9.

### 31.2 Why It Stops the Engine

`makeinput` writes the k-point file from a copy of the lattice
taken before `applySpaceGroup` ran (the conventional lattice, at
full precision), and the symmetry operations with it. The engine
turns each operation into a Cartesian matrix on the lattice of
`structure.dat` and tests that the matrix is orthogonal, to 1e-10
(`computeXyzPointOps` in `kpoints.f90`, added 2026-08-08). An
operation of the exact hexagonal lattice is not quite a rotation
of the rounded one: the test finds 3e-9 and the engine stops with
"rotations are not orthogonal".

The test is right and its limit stays. Its comment reasons that
the matrices are "built from a handful of multiplications of
numbers of order one"; that holds only if the lattice it is given
is good to machine precision, which this repair makes true.

### 31.3 The Repair

`applySpaceGroup` writes the three lattice vectors and the
fractional positions of the atoms with seventeen significant
figures, which is what a double-precision number needs to be read
back as the same number (IEEE 754 binary64). The descriptor is
`es25.16`: one figure before the point and sixteen after, in a
field wide enough that two neighbours are always separated by
blanks.

Nothing else in the program changes: not what it reads, not what
it computes, not the order or the layout of `sgoutput` (three
lines of lattice, the count of atoms, one line to an atom: element
number, species number, three positions).

### 31.4 The Seam

- **Lattice in `sginput`.** Written by `apply_space_group` in
  Python's shortest exact form, so at full precision already; read
  by `readLattice`, list-directed.
- **Positions in `sginput`.** Written by `apply_space_group` as
  the skeleton gave them; read by `readAtomicData`, list-directed.
- **Lattice in `sgoutput`.** Written by `writeLattice` as
  `3e20.8`; read by `apply_space_group`.
- **Positions in `sgoutput`.** Written by `writeAtomicData` as
  `2i5,3e20.8`; read by `apply_space_group`.

What follows from the code on each side:


- The reader splits on blanks and converts with `float()`, so it
  takes the wider fields and the changed form of the number (a
  leading figure where there was a leading zero) without change.
  `makeinput.py` only moves the two files aside afterwards.
- `apply_space_group` is the one reader of `sgoutput`. Every
  script that applies a space group does it through
  `StructureControl` (`makeinput`, `basis_gen`, `condense`,
  `cif2skl` and the others); none parses the file itself.
- The positions are limited before `applySpaceGroup` ever writes
  them, by two things this section does not touch: the figures of
  the skeleton, and the translations of the space-group database,
  which carry eight decimals (0.33333333, 0.66666667). Quartz's
  0.66666666 is 0.33333333 of the skeleton added to 0.33333333 of
  the database, not a loss in the write. Writing the positions in
  full keeps what the program computed, no more.

### 31.5 What Changes for a User

- A structure whose lattice needs more than eight figures gets a
  `structure.dat` that differs from before in the ninth figure,
  and so results that differ at about that level. Hexagonal,
  trigonal and any cell with an angle other than 90 degrees are
  such structures; so is a primitive cell cut from a centred one
  where the halving of an edge needs a ninth figure.
- A structure whose numbers fit in eight figures is unchanged.
  The reference runs of ARCHITECTURE 19.14 (silicon, KNbO3, gold,
  iron, water) are expected to be of this kind; 31.6 checks it,
  and nickel oxide, with its angle of 33.557 degrees, is expected
  not to be.
- Hexagonal and trigonal cells that stopped in the engine since
  2026-08-08 run.

### 31.6 Checks

1. `skl/silica` runs through `makeinput` and the engine's
   self-consistent cycle, where it stopped before.
2. The lattice of its `structure.dat` agrees with the exact
   a sqrt(3)/2 to fifteen figures.
3. For each skeleton of the reference runs, `structure.dat` made
   with the repaired program is compared byte for byte with the
   one in the reference. Any that differs is named, since its
   reference run then no longer stands for the current tools.
4. The test suite passes as before (one known failure,
   `test_element_data.py::TestLJPairCoeffs::test_silicon_coeffs`).
5. A new test: a hexagonal skeleton read through
   `StructureControl` gives a lattice whose second component is
   a sqrt(3)/2 to a relative 1e-14.

**Results, 2026-12-25** (changed program built in
`jobs/claude/sg_precision/cmake_build`, overlay
`jobs/claude/sg_precision/bin`):

1. Quartz runs: code 100 at a k-point density of 50 converges in
   10 iterations and 7 seconds (`jobs/claude/sg_precision/
   quartz_100`).
2. The lattice of its `structure.dat` holds 8.040374120552082005
   Bohr where a sqrt(3)/2 is 8.040374120552082005; before, it held
   8.040374103935821637.
3. Silicon, KNbO3, gold, iron and water: `structure.dat`, the
   k-point file and the starting potential are the same byte for
   byte (`jobs/claude/sg_precision/structures`). Nickel oxide's
   `structure.dat` differs, in the ninth figure of its lattice. Its
   reference run was made again (`14c`, ARCHITECTURE 19.14). That
   run ends unconverged at the limit of 50 iterations, and there
   the two differ in the fourth decimal of the total energy: a
   cycle that is not converging magnifies the change of input.
4. 2022 passed, 1 expected failure, and the one known failure.
5. The new test fails with the old program and passes with the
   changed one.

### 31.7 Not Done Here

- The translations of the space-group database stay at eight
  decimals. A third written as 0.33333333 puts an atom off its
  site by 3 parts in 10^9 of the cell edge. Whether that matters
  and whether the database should be regenerated is a separate
  question (TODO R53).
- The abort of the local-environment job on the rhombohedral cell
  of nickel oxide (TODO R53) is not examined.
