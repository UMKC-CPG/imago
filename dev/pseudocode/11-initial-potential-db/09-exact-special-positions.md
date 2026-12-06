### 11.9 Exact special positions in `cif2skl` (DESIGN 5.7)

`cif2skl.py` turns a CIF into a skeleton that keeps the space
group: it writes the atoms the CIF lists (the asymmetric unit)
with a space-group name, lets the skeleton reader expand them,
and accepts the name only when the expansion reproduces the
CIF's own full list of atoms. It had no section of its own until
a defect made one necessary.

**The defect** (found 2026-12-06, on alpha-quartz). An atom on a
special position has a coordinate that is an exact fraction, and
a CIF can print a third only approximately: `0.3333`, `0.33333`.
The space-group program applied by the skeleton reader treats
two images of an atom as one atom only when they agree to about
1e-6. An atom at z = 0.3333 that a symmetry operation sends to
z = 2/3 - 0.3333 = 0.33337 is therefore kept twice. The count
comes out wrong, every candidate name fails the check, and the
file is refused as "could not resolve the space group". Five
quartz entries of the database were refused this way (1011097,
9009666, 9012600, 5000035, 9005017). Writing the one number as
`0.33333333` in a copy of 9009666 made it convert. Halves,
quarters and eighths do not suffer: a decimal number states them
exactly.

**The repair.** When, and only when, no candidate is accepted
with the coordinates as the CIF gives them, the candidates are
tried a second time with every coordinate that lies close to a
multiple of one sixth set to that exact value. The same check
decides: the expansion must reproduce the CIF's full list.

```
SNAP_TOLERANCE = 5.0e-4     # a third given to three digits
                            #   (0.333) is 3.3e-4 from the truth
SNAP_DENOMINATOR = 6        # thirds and sixths

function snapped(value) -> float:
    nearest = round(value * SNAP_DENOMINATOR) / SNAP_DENOMINATOR
    if |value - nearest| < SNAP_TOLERANCE:  return nearest
    return value

function cif_to_skeleton(cif_path, space_override, title,
                         cell_mode):
    read the CIF; candidates = the space-group names to try
                                          # all as before
    exact_frac = [ (snapped(x), snapped(y), snapped(z))
                   for (x, y, z) in asym_frac ]
    changed    = number of coordinates where exact differs from
                 authored by more than 1e-12
    attempts   = [ (asym_frac, False) ]
    if changed > 0:  attempts.append( (exact_frac, True) )

    for (frac, was_snapped) in attempts:
        for token in candidates:
            build the skeleton as "full" from frac and token
            expand it with the skeleton reader     # as before
            if the expansion matches the CIF's full list:
                if was_snapped:
                    print to standard error, one line:
                      "cif2skl: <cif_path>: <changed> coordinates
                       within 5e-4 of a multiple of 1/6 were set
                       to the exact fraction, as the space group
                       needs"
                return the skeleton (with the caller's cell
                       choice) and token
    refuse as before; when changed > 0 the message adds that the
    exact fractions were tried as well
```

Points of the design:

- **The authored coordinates are always tried first,** so every
  file that converts today converts to the same skeleton as
  today. The second attempt can only turn a refusal into a
  conversion.
- **The check is not loosened.** A snapped skeleton is accepted
  on the same terms as any other: the right number of atoms,
  each within 1e-3 of an atom of the CIF's own expansion.
- **A coordinate that is not on a special position may be
  moved** in the second attempt, if it happens to lie within
  5e-4 of a sixth: about one coordinate in 170. The move is at
  most 5e-4 of a cell edge, some thousandths of an Angstrom,
  and below the precision of a coordinate given to three
  digits. It is accepted for that reason, and the line printed
  says how many coordinates were changed.
- **A third given to two digits (`0.33`) is not repaired, and is
  not caught either.** It is 3.3e-3 from the truth. At that
  distance ASE's expansion keeps the atom twice as well, so the
  reference list is wrong in the same way as the skeleton's, the
  two agree, and the file converts on the first attempt to a
  cell with too many atoms (quartz: twelve, with six silicon).
  Nothing is printed. This was so before the repair and the
  repair does not change it (measured 2026-12-06 in
  `jobs/claude/first_wave/pin/quartz_trial/two_digit`: `0.33`
  and `0.332` both give twelve atoms). The check compares one
  expansion with another and has no independent count. One
  exists in many CIFs -- the formula with the number of formula
  units, or the multiplicity column of the atom list -- and
  using it is task AB19. None of the sixteen first-wave entries
  is affected: each was checked by its atom count.
- **Twelfths are not covered.** Positions at 1/12 or 5/12 exist
  in a few space groups; none has been met. Widening the
  denominator doubles the chance of moving a general
  coordinate, so it waits for a case.

**Seam inventory** (read in `cif2skl.py`, 2026-12-06).

- `asym_frac` comes from `_read_cif`: floats, converted by ASE's
  CIF parser from the `_atom_site_fract_*` columns with any
  uncertainty in brackets removed. The number of digits the CIF
  printed is not kept, which is why the tolerance is a fixed
  number and not the file's own precision.
- It is consumed in one place, the candidate loop of
  `cif_to_skeleton`, by `_skeleton_lines`, which writes ten
  decimals; an exact sixth therefore reaches the space-group
  program as 0.3333333333, inside its 1e-6.
- The CIF's full list (`full_symbols`, `full_frac`) comes from
  ASE's own expansion, which merges images within its own, wider
  tolerance; that is why ASE finds 9 atoms where the skeleton
  reader found more. `_expansion_matches` compares against it
  and is unchanged.
- Callers of `cif_to_skeleton`: `convert` in this module, and
  through it the command line and `materialize_structure` in
  `reference_structures.py`. The returned pair is unchanged, so
  no caller changes.

**Tests** (`src/tests/test_cif2skl.py`, added to): `snapped`
moves 0.3333, 0.33333, 0.6667, 0.1667 and 0.8333 to the exact
fraction, moves 0.333 as well, and leaves 0.33, 0.25, 0.4697
and 0.0 alone (no test fixes the behaviour of a quartz file
with `0.33`, which is wrong today and is AB19's to change); a
quartz CIF with z = 0.3333 converts to nine atoms, with the line printed on standard error and z written as
0.3333333333; the same CIF with z = 0.33333333 converts with
nothing printed and its coordinates as authored; a CIF that
fails for another reason is still refused, and its message says
the exact fractions were tried.
