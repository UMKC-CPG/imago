## 56. Full Precision in the Output of `applySpaceGroup`
## (DESIGN 31; TODO R53)

*Written 2026-12-25. Governs one change to
`src/applySpaceGroup/applySpaceGroup.f90` and one new test. The
rest of that program has no pseudocode and this section does not
supply it.*

### 56.1 `writeLattice`

```
subroutine writeLattice (fileUnit)
   for each lattice vector a, b, c in turn:
      write its x, y, z components on one line,
         each as es25.16
```

Before: each as `e20.8`. The comment of the routine says why
seventeen figures: the file is read back by `makeinput` and
becomes the engine's structure, and a double-precision number is
recovered exactly from seventeen (DESIGN 31.3).

### 56.2 `writeAtomicData`

```
subroutine writeAtomicData (fileUnit)
   write numSymmAtoms                        (unchanged)
   for each atom i of numSymmAtoms:
      write symmElementID(i), symmSpeciesID(i) as 2i5,
            symmFractABC(1..3, i) each as es25.16
```

Before: the three positions as `e20.8`.

### 56.3 The Format Is Named Once

The descriptor is held in one character parameter of the module
that both routines use, so the two cannot come to differ:

```
character (len=*), parameter :: fullPrecision = 'es25.16'
```

### 56.4 The Reader

No change. `StructureControl.apply_space_group` reads each line
with `split()` and `float()` (DESIGN 31.4). Its docstring gains
one sentence: that `sgoutput` carries seventeen figures and why.

### 56.5 The Test

In `src/tests/test_structure_control_io.py`, beside the tests that
already read skeletons through `StructureControl`:

```
test_hexagonal_lattice_keeps_full_precision:
   take the hexagonal structure the tests already read through
      StructureControl, which runs applySpaceGroup (the fixture
      for BeO: cell 2.694 2.694 4.393 90 90 120, full cell)
   the second component of lattice vector b, in Angstrom, equals
      2.694 * sqrt(3) / 2 to a relative 1e-14
   the second component of lattice vector a equals minus that
```

With the old format the same quantity is wrong by 2e-9, so the
test fails before the change and passes after.

### 56.6 Order of Work

1. The change and the test, built in a separate tree under
   `jobs/claude/sg_precision/`.
2. Checks 1 to 3 of DESIGN 31.6 with an overlay of that build.
3. The suite.
4. Results into DESIGN 31.6; TODO R53.
5. Installing waits for the programmer's word.
