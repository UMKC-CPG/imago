## 27. The Potential the Added Functions Are Solved In

DRAFT, SET ASIDE. Written 2026-12-21 at the programmer's direction
after the first basis-quality reports. It designs no code and
nothing is to be coded from it. Its measurements (27.1 to 27.4)
stand. Its choices (27.5) and the rulings it asks for (27.7) were
overtaken on 2026-12-22, when the programmer stepped back to ask
what each kind of basis function is for and how a user should choose
a basis. That wider question, with the later trials this section
lacks (every element, a confining wall, iron), is recorded in
`dev/notes/basis-strategy-2026-12-23.md`, and R33 to R37 of
`todo/relativistic-corrections.md` are its tasks. When the question
is taken up again this section is to be rewritten from that note or
replaced. Serves VISION Principle 17 (a stable basis for each
element) and continues DESIGN 25 and 26.

### 27.1 The Problem

`basisContract` solves every function of an element in one potential,
that of the neutral atom (DESIGN 25.5). The orbitals the neutral atom
occupies are bound in that potential. The functions the full and the
extended basis add (for silicon 4s, 4p, 3d, then 5s, 5p, 4d) are not:
each has a positive energy. DESIGN 26 measures the result. In silicon
5s lies inside 4s, 5p inside 4p and 4d inside 3d, and the two d
functions have bends an orbital does not have (6 inflections where 2
are expected, 5 where 3 are).

The first thing tried was the list. The smallest exponent was lowered
from 0.12 to 0.10, the modest step the programmer chose (0.08 had
proved too small in the Grasp2K fitting work). Mean radii in Bohr,
energies in Hartree, `jobs/claude/basis_contract/alpha_min/si_0.10`:

| Function | Mean, 0.12 | Mean, 0.10 | Energy, 0.12 | Energy, 0.10 |
| --- | --- | --- | --- | --- |
| 3s | 2.152 | 2.164 | -0.3985 | -0.3989 |
| 4s | 3.460 | 3.810 | +0.196 | +0.131 |
| 5s | 2.511 | 2.789 | +1.340 | +1.040 |
| 3p | 2.629 | 2.697 | -0.1514 | -0.1539 |
| 4p | 3.512 | 3.890 | +0.286 | +0.214 |
| 5p | 2.585 | 2.857 | +1.295 | +1.031 |
| 3d | 3.635 | 3.958 | +0.115 | +0.097 |
| 4d | 3.163 | 3.437 | +0.495 | +0.412 |

The occupied orbitals gained: the 99% radius of 3p went from 5.37 to
5.71 Bohr (Grasp2K has 6.52) and 3s is no longer pressed against the
list. The unoccupied functions all moved outward by the same factor,
9 to 11%, which is the square root of 0.12 / 0.10. Nothing changed
place. The same three pairs are inverted and the d functions have
the same bends.

### 27.2 Why the List Cannot Settle the Order

A function with positive energy is not held by the atom, so the atom
gives it no size. What holds it is the list: the widest Gaussian is
the wall of a box, and the unbound functions are the states of that
box. The lowest takes the most spread-out shape the box allows. The
next must differ from it everywhere, and the only room left is
further in, with more oscillation and a higher energy. Make the box
larger and every state in it grows in proportion, which is the
uniform stretch of 27.1.

So the inverted order is a property of what these functions are and
not of how wide the list is. A function gets a size of its own only
by being bound, and it is bound only in a potential that attracts it
at long range, as an ion's does. This is what the ions do in the
Grasp2K route.

### 27.3 The Trials of 2026-12-21

**An ion's potential through the existing programs.** `atomSCF` takes
the occupation of each valence orbital as input, so it gives an ion's
potential with no change, and `gaussFit` fits it as well as it fits
the neutral atom's. The fit moves its exponents freely (the neutral
fit ends with a smallest exponent of 0.019, the ion fits with 0.0007)
and follows -q / r over the whole grid, to 80 Bohr: beyond 1 Bohr the
largest difference between fit and potential is 1.1e-3 Hartree for
the ions against 6e-4 for the neutral atom. *An earlier form of this
paragraph said a sum of Gaussians cannot follow -q / r and that the
fit failed. That was wrong; the programmer questioned it and the
fits were then measured.*

The fits have one defect. Each ends with a pair of terms whose
exponents are next to zero (1e-9 to 1e-11) and whose coefficients are
large and opposite (+8077 and -8077 for charge 2). Together they are
a small, nearly constant term. For charges 2 and 3 one exponent of
the pair came out slightly negative (-2e-10), and `basisContract`
refuses a negative exponent. With the sign of that one number
removed (a change of under 1e-3 Hartree inside 10 Bohr), the runs go
through: `jobs/claude/basis_contract/ion_potential/si_q1`,
`si_q2_abs`, `si_q3_abs`. Same list, smallest exponent 0.12:

| Function | neutral | q = 1 | q = 2 | q = 3 | Grasp2K, q = 3 |
| --- | --- | --- | --- | --- | --- |
| 4s energy | +0.196 | -0.037 | -0.285 | -0.559 | |
| 4s mean | 3.46 | 3.48 | 3.48 | 3.43 | 3.92 |
| 5s energy | +1.340 | +1.062 | +0.753 | +0.410 | |
| 5s mean | 2.51 | 2.56 | 2.65 | 2.76 | 6.73 |
| 4p energy | +0.286 | +0.057 | -0.185 | -0.449 | |
| 4p mean | 3.51 | 3.62 | 3.68 | 3.67 | 4.34 |
| 5p mean | 2.59 | 2.65 | 2.76 | 2.90 | 7.34 |
| 3d energy | +0.115 | -0.120 | -0.396 | -0.733 | |
| 3d mean | 3.64 | 3.30 | 2.86 | 2.45 | 2.47 |
| 3d inflections (2 expected) | 6 | 4 | 2 | 2 | |
| 4d energy | +0.495 | +0.248 | -0.010 | -0.282 | |
| 4d mean | 3.16 | 3.38 | 3.64 | 3.80 | 5.03 |
| 4d inflections (3 expected) | 5 | 5 | 5 | 3 | |

At charge 3 both d functions are bound, have the inflections an
orbital has, and stand in the right order; the 3d has the mean radius
of the Grasp2K orbital of the same ion. 5s and 5p stay unbound and
inverted at every charge.

**How far any combination of the list can reach.** The combination of
the s Gaussians with the largest possible mean-square radius was
computed, whatever its other properties (it has 20 nodes and is no
orbital). It is the ceiling for every s function of the list:

| Smallest exponent | Mean radius | 99% radius |
| --- | --- | --- |
| 0.12 | 4.24 | 6.14 |
| 0.10 | 4.62 | 6.70 |

Gaussians of opposite sign and larger exponent do push a function
outward, by cancelling its inner part: this ceiling is 1.7 times the
mean radius of the widest Gaussian alone. But the ceiling is hard.
The Grasp2K 4s of the charge-3 ion has a 99% radius of 7.24 Bohr and
its 5s has 11.8; neither fits under 6.14 or 6.70.

**A model of the ion.** Made before the fits above were understood,
and kept because it shows what the long-range pull does on its own. A
calculation written for this purpose only
(`jobs/claude/basis_contract/ion_potential/prototype/`, outside
`src/`) solves the Schroedinger atom in the same list in the neutral
atom's fitted potential plus

    V_tail(r) = -q (1 - exp(-beta r^2)) / r

which is -q / r far out and zero at the nucleus. Its integrals with
the functions of DESIGN 25.3 are two of the moments `basisContract`
already computes. With q = 0 the calculation reproduces
`basisContract` for silicon to every digit printed (energies, mean
radii, inflections), which is the check on it. Smallest exponent
0.12, beta = 0.25 (the tail sets in at about 2 Bohr, the radius of
the valence shell):

| Function | q = 0 | q = 1 | q = 2 | q = 3 |
| --- | --- | --- | --- | --- |
| 4s energy | +0.196 | -0.054 | -0.303 | -0.554 |
| 4s mean | 3.46 | 3.45 | 3.44 | 3.43 |
| 5s energy | +1.340 | +1.076 | +0.813 | +0.551 |
| 5s mean | 2.51 | 2.53 | 2.54 | 2.56 |
| 4p energy | +0.286 | +0.044 | -0.198 | -0.440 |
| 4p mean | 3.51 | 3.57 | 3.60 | 3.62 |
| 5p energy | +1.295 | +1.035 | +0.776 | +0.518 |
| 5p mean | 2.59 | 2.61 | 2.64 | 2.67 |
| 3d energy | +0.115 | -0.146 | -0.416 | -0.691 |
| 3d mean | 3.64 | 3.42 | 3.22 | 3.05 |
| 3d inflections (2 expected) | 6 | 4 | 2 | 2 |
| 4d energy | +0.495 | +0.240 | -0.010 | -0.254 |
| 4d mean | 3.16 | 3.36 | 3.52 | 3.65 |

A tail that sets in further out (beta = 0.06, about 4 Bohr) binds
less and does not cure the d functions: 3d keeps 8 inflections at
every charge. Where the tail begins matters as much as its charge.

### 27.4 What the Trials Establish

1. **The d functions are cured by binding them.** At charge 2 and
   above 3d is bound, has exactly the inflections an orbital has, and
   lies inside 4d. In the ion's own potential at charge 3 the 4d is
   cured as well, and both of the d findings of 27.1 go.
2. **4s and 4p become bound and do not change shape.** Their mean
   radii move by less than 0.1 Bohr from q = 0 to q = 3. They are
   still as far out as the list lets them be. The Grasp2K 4s of the
   charge-3 ion has a 99% radius of 7.24 Bohr; the list ends at 5.8.
3. **5s and 5p are never bound, and stay inverted, at any charge
   tried.** A real 5s of the charge-3 ion has a mean radius of 6.7
   and a 99% radius of 11.8 Bohr (the Grasp2K run `q3_5s`). A list
   whose smallest exponent is 0.10 to 0.12 ends near 6 Bohr and
   cannot hold it. What the list returns under the name 5s is a
   squeezed function whose energy the squeezing has pushed above
   zero.

The third point is the hard one. With the smallest exponent held at
0.10 or above, for the reasons of cost and linear dependence in the
solid, a fifth s orbital and a fifth p orbital of silicon do not fit
in the list at any charge up to 3. The order of 5s and 4s cannot then
be put right by the potential alone: either the extended s and p
functions are something other than the next orbital, or the limit on
the list is relaxed for them, or the inversion is accepted and
stated.

### 27.5 The Choices

**A. One tail term, on the neutral atom's potential.** Add V_tail of
27.3 to the potential for the functions a basis adds, with q and beta
as input. Core and minimal-basis functions stay in the neutral
potential. It needs one more term in the potential matrix of
`basisContract`, built from moments it already has, and no change to
`atomSCF` or `gaussFit`. It is a model of an ion and not an ion:
q and beta are chosen, not computed.

**B. The ion's own potential.** Run `atomSCF` and `gaussFit` for the
ion, as they are, and give `basisContract` a second `gauss.fit` for
the functions a basis adds. 27.3 shows the existing programs do this
already. What it needs: a second potential file for each element; a
rule in `basisContract` for which functions are solved in which; and
`gaussFit` kept from ending on a negative or vanishing exponent. The
potential is computed and only the ion's charge is chosen. It gave
the better result in 27.3 (4d cured as well as 3d).

**C. A different definition of the extended s and p functions.**
Point 3 of 27.4 says no potential makes 5s and 5p fit. They could be
taken from a more highly charged ion, in which they are small enough
to fit; or be built as the most diffuse function of the list made
orthogonal to those below it; or the extended basis could add no
fifth s and p at all for an element like silicon. Each is a change
to what "extended basis" means and reaches VISION Principle 17 and
the test programme of `dev/todo/atomic-basis.md`.

A and B settle the d functions and make 4s and 4p bound. Neither
settles 5s and 5p; that needs C or a wider list.

### 27.6 Seams Already Known

Not a full inventory; that is written with the design that follows
the rulings.

- **The two groups must stay orthogonal.** Functions solved in two
  different potentials are not orthogonal to each other, as the
  solutions of one solve are. The engine orthogonalizes valence to
  core, but a 4s that is not orthogonal to 3s raises the overlap
  between basis functions of one atom, which is the linear dependence
  the list limit exists to avoid. Either the added functions are
  solved in the space orthogonal to those kept, or the overlap is
  measured and stated; `basisQuality.py` already prints the table.
- **The basis file has one list of exponents for an element.** Both
  groups use it, so nothing changes in `waveFn.dat` or in the
  engine's reader.
- **`basisContract.toml` records one potential.** It would have to
  name the tail (q, beta) and say which functions were solved in it,
  and `basisQuality.py` reads that record for the energies.
- **The energies of the added functions are then energies in the
  ion's potential.** The "unbound" finding of DESIGN 26.5 compares
  with zero and would need to know which potential a function came
  from.
- **`gaussFit` can end on a negative exponent.** For the ions it
  returned a pair of exponents next to zero, one of them negative for
  charges 2 and 3, with a return code of zero. The fit itself is
  good; the pair stands for a small constant. A Gaussian with a
  negative exponent grows without limit, so the file is not safe to
  use as it stands, and B needs this settled in `gaussFit`.

### 27.7 For the Programmer's Ruling

NOT AWAITED as written (see the head of this section). Item 5 was
done on 2026-12-22 with a wall in place of an ion; the result is in
the note.

1. A, B, or neither, for the functions the full basis adds.
2. If A: how q and beta are set (one rule for every element, or a
   value for each), remembering that the charge of the ion was left
   as the programmer's own judgment in the Grasp2K route.
3. What the extended s and p functions are to be (C), or whether the
   inversion of 5s and 5p is accepted for now and reported.
4. Whether 0.10 replaces 0.12 as the smallest exponent for silicon on
   the strength of the gain in 3s and 3p alone, which is separate
   from all of the above and needs an engine run to cost.
5. Whether the trials should be repeated for iron, where the bends
   were first seen, before anything is designed.
