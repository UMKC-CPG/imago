## 43. The Real-Space Sum of the Residual-Charge Potential

Repairs BUG-037 of `campaigns/debug.md`. Parent: ARCHITECTURE 5
(the existing electrostatic infrastructure); the routine is
`residualQ` of `src/imago/elecStat.f90`. Found while DESIGN 42.10
was written, and repaired ahead of the force work at the
programmer's direction (2026-12-30). Lengths in bohr.

### 43.1 The Sum

After the fitted charge of each potential type has been balanced
against its nucleus, a small residual charge is left on the type,
carried by its broadest Gaussian. Its potential is long-ranged and
is summed in two parts in the manner of Ewald: a part over the
periodic images in real space, which dies away with distance, and
a part over the reciprocal lattice. Only the first is at issue
here.

For a Gaussian of exponent a on site s and a site t whose type has
broadest exponent `b1`, the real-space part adds, for every
periodic image of t at a distance `d > 0` from s,

    C [ erf(sqrt(m) d) - erf(sqrt(m0) d) ] / d

with `m = a b1 / (a + b1)`, `m0 = a a_min / (a + a_min)`, `a_min`
the smallest potential exponent in the system, and C a constant of
the pair (DESIGN 42.10 gives it). An image is negligible when both
error functions have reached one to within the electrostatic
cut-off, which the routine tests as

    sqrt(m) d > T   and   sqrt(m0) d > T,     T = sqrt(logElecThresh)

Since `m0 <= m` or `m <= m0` according to the exponents, the
distance beyond which an image is negligible is

    d_cut = T / min( sqrt(m), sqrt(m0) )

### 43.2 The Fault

The images are reached through the list of lattice vectors of
`O_Lattice`, which `makeLattice` sorts by the length of the vector.
The distance from s to the image at lattice vector R is
`d = |r - R|`, with r the separation of the two sites reduced to
its nearest image. The loop left (`exit`) at the first R whose
image was negligible.

That is right only if every later image is at least as far, and it
is not: `|r - R|` is not in the order of `|R|`. For two vectors of
equal length on opposite sides, one image is at about `|R| + |r|`
and the other at about `|R| - |r|`, and vectors of equal length are
listed in the order the nested loops of `makeLattice` made them. So
the far image can come first, end the loop, and take the near image
and everything after it with it.

Measured on the reference decks (`jobs/claude/force_plain_case/`):
nothing lost in water, silicon, gold or iron; images worth about
3e-4 hartree in quartz and 3e-6 in KNbO3, at fixed charge. The
entry BUG-037 holds the evidence.

### 43.3 The Repair

Two tests in place of one.

- **A single image that is negligible is skipped,** and the loop
  goes on to the next lattice vector.
- **The loop leaves when no later image can matter.** By the
  triangle inequality `|r - R| >= |R| - |r|`, so once

      |R| > d_cut + |r|

  the image at R is negligible, and so is that of every later
  vector, because the list is in order of `|R|`. The test is on
  the sorted quantity itself, which is what makes leaving safe.
  It is the form the integral stages already use
  (`cellSizesReal(k) > maxLatticeRadius`, then `cycle` on the
  single separation).

The image at `d = 0` (the same site in the home cell) keeps its
own closed-form term and is untouched.

**The sum that results** is: every image with `d <= d_cut` that the
list of lattice vectors contains. The list was made for the range
of the basis functions and the potential Gaussians
(`negligLimitReal`), which is of the same size as `d_cut + |r|` and
can be a little shorter for the broadest Gaussians and the most
widely separated sites. An image missing for that reason is within
a short distance of `d_cut`, where a term is of the size of the
cut-off; it is the behaviour of the old loop as well, and is left
as it is.

**Cost.** The old loop left early, often after very few vectors,
which is the fault. The repaired loop visits every vector out to
`d_cut + |r|`. The electrostatic setup is one of the heavier
once-per-run stages for large cells (PSEUDOCODE 28), so the change
of its time is measured with the repair and reported.

### 43.4 What Changes for a User

- The electrostatic energy and potential of any structure from
  which images were being dropped. The converged total energy
  changes with them. Structures from which nothing was dropped are
  unchanged to rounding.
- Of the standing reference runs, the quartz and KNbO3 ones are
  expected to change, by about the amounts in 43.2, and the others
  not. Which runs change, and by how much, is recorded with the
  repair.
- The stored operator `nonLocalResidualQ` in the setup file of an
  earlier run is the old sum. The routine skips its work when the
  file says the stage is complete, so a run restarted on an old
  setup file keeps the old operator. A structure that the fault
  touches has to be set up again to get the repaired energy.

### 43.5 Tests

1. The operator the repaired engine stores for quartz equals the
   complete sum rebuilt outside the engine
   (`residual_exit_validate.py`), and no longer the truncated one.
2. Water and silicon: the stored operator and the converged energy
   are unchanged from the engine before the repair.
3. Quartz and KNbO3: the converged energies before and after, with
   the difference compared against the estimate at fixed charge.
4. The time of the electrostatic stage before and after, on the
   largest of these decks.

### 43.6 Alternatives Rejected

- **No early exit at all:** every lattice vector for every pair.
  Correct, and needlessly slow where the list is long.
- **Sorting the images of each pair by distance.** Also correct;
  more work than the bound, for the same sum.
- **Leaving the loop as it is and giving the force the same
  exit.** The energy would stay wrong and would keep its jumps as
  atoms move.
