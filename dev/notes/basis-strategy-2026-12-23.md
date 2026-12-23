# What a Basis Set Should Be, and How a User Chooses One

Date: 2026-12-23. Covers the discussion and trials of 2026-12-21 to
2026-12-23. A working note: nothing here is binding. It records
where the question of basis quality stood when work turned to
`atomRSCF`, so that it can be picked up again. Decisions the
programmer made are marked DECIDED; everything else is observation
or proposal. The task entries are R33 to R37 of
`todo/relativistic-corrections.md`.

Lengths are in Bohr and energies in Hartree throughout. All runs are
under `jobs/claude/basis_contract/`. Unless stated, a basis is made
by `basisContract` with the Schroedinger equation, in the shipped
fitted potential of the neutral atom, with the shipped Gaussian list
(a geometric series whose smallest exponent is 0.12).

## 1. The Terms

- **Three sizes of basis.** Minimal holds the orbitals the atom
  occupies. Full adds one more function for each angular momentum in
  use and usually one new angular momentum (silicon: 4s, 4p, 3d).
  Extended adds one more of each again (5s, 5p, 4d).
- **Three kinds of function**, which is the more useful division:
  the core orbitals (1s, 2s, 2p in silicon), which the engine
  orthogonalizes against and which must be the engine's own; the
  occupied valence orbitals; and the added functions, whose only job
  is to give a solid freedom the atom's own orbitals lack.
- **Order** always means position: a function of higher n should lie
  further out than the one below it with the same angular momentum,
  by its mean radius and by the radius of its largest peak. It never
  means energy. Labels are handed out by energy, so the energy order
  is right by construction.
- **Bends** are inflections of P(r) beyond the number an orbital
  has, which is (n - l - 1) + 1 for s and (n - l - 1) + 2 otherwise.
- **r99** is the radius that holds 99% of the electron.

## 2. What Was Measured

### 2.1 Every element, neutral atom

102 elements solved (`survey_neutral/`; nobelium refused, see 6).

| Question | Result |
| --- | --- |
| Energy order wrong | 0 of 1,431 pairs |
| Node count wrong | 0 of 1,772 functions |
| Core inside core, out of order | 0 of 554 pairs |
| Minimal against core | 0 of 269 |
| Full against minimal | 82 of 290 |
| Extended against full | 307 of 309 (all but Fr, Ra 6d/7d) |
| Unbound: minimal | 25 of 306 functions |
| Unbound: full | 304 of 309 |
| Unbound: extended | 309 of 309 |
| Functions with extra bends | 150: minimal 26, full 79, extended 45 |

Every pair that is out of order has an unbound upper function. Of
the 26 minimal functions with extra bends, 20 are d and 6 are p, and
only 6 are unbound: the cause of bends in a bound d function of the
minimal basis is NOT known.

### 2.2 Why the added functions come out as they do

An added function has a positive energy in the neutral atom's
potential. Nothing holds it, so its shape is set by where the
Gaussian list ends: it is a standing wave in a box whose wall is the
widest Gaussian. Such waves are not ordered by size; the one with
more nodes is squeezed inward to fit them. Silicon's 4s has 78% of
its electron in its outermost lobe, 5s only 20%.

Lowering the smallest exponent from 0.12 to 0.10 moves every added
function out by 9 to 11% (the square root of the ratio) and changes
no order (`alpha_min/si_0.10`). It does help the occupied orbitals:
silicon 3p r99 goes from 5.37 to 5.71.

With a list whose smallest exponent is a, no combination of the s
list has an r99 beyond about 2.13 / sqrt(a): 6.14 at 0.12, 6.70 at
0.10.

### 2.3 Three remedies tried on the added functions

1. **The ion's own potential** (`ion_potential/`; `atomSCF` and
   `gaussFit` make it with no change of code). At charge 3 silicon's
   d functions are bound, in the right order and free of extra
   bends, and 3d has a mean radius of 2.45 against 2.47 for the
   Grasp2K orbital of the same ion. Charge 2 already cures 3d. The
   order of s and p is unchanged. Robust: nothing needed adjusting.
2. **A wall, (r / r_wall)^power, on every function** (`wall/`). The
   d functions are cured, but a steep wall (power 6 or 12) does it
   at r_wall = 6 only, and a gentle one (power 2) squeezes the
   occupied 3p until it is unbound. The order of s and p is
   unchanged. Not usable.
3. **A gentle wall (power 2) on the added functions only.** The d
   bends are cured over r_wall = 7 to 5 in silicon and 8 to 4 in
   iron, and the d order is right for the tighter walls (by mean
   radius from 7 inward in iron, by peak from 5 inward). The order
   of s and p is unchanged or worse. The one clear positive result.

| Remedy | Added d | Order of added s, p |
| --- | --- | --- |
| 1. Ion, charge 3 | cured | unchanged |
| 2. Wall on all | cured, at a price | unchanged |
| 3. Gentle wall on added only | cured | unchanged or worse |

For the third remedy the added functions must be solved in the space
orthogonal to the functions that are kept. Taken straight from the
walled atom they overlap the occupied ones: 0.1 to 0.3 for silicon's
4s and 4p, 0.05 to 0.13 for iron's 4d against its occupied 3d.
Solved in the orthogonal space the overlap is zero and the benefit
to the d functions survives (iron's 4d moves in by about 0.1 Bohr
and keeps its 3 inflections).

Nothing tried puts 5s outside 4s. For confined functions that may
simply be the wrong thing to ask.

A new angular momentum (silicon's d) and a further function of an
occupied one (4s, 5s) behave differently and probably need different
recipes. An untested third idea for the second kind: make the added
s and p by splitting the occupied orbital (its outermost Gaussians
freed) and not as the next solution of any atom.

### 2.4 Against Grasp2K

Silicon, the programmer's survey runs for charges 0 to 3
(`quality_si_grasp/`, `quality_si_fitted_grasp/`). Occupied
orbitals agree closely (overlap 3s 0.9992, 3p 0.9937). Added
functions agree only with the ion of charge 3 and only for 4s, 4p
and 3d (0.95, 0.91, 0.86). The basis fitted to Grasp2K by the other
route overlaps better (4s 0.973, 4p 0.960) but shows ripples: 4p has
18 inflections where 4 are expected and three inner peaks. The
programmer looked at these curves and judged them not good. The
suspected cause, a fit pressed against the limit of the list, is
untested. The comparison with Grasp2K was then SET ASIDE.

### 2.5 How far the functions reach, against how far apart atoms are

| Element | Outermost occupied: mean / r99 | Added: r99 |
| --- | --- | --- |
| O | 2p 1.27 / 3.69 | 5.7 to 6.2 |
| Si | 3p 2.63 / 5.37 | 5.8 to 6.5 |
| Fe | 4s 2.77 / 5.21 | 5.6 to 6.5 |
| Cs | 6s 3.57 / 5.78 | 5.3 to 6.6 |
| Pb | 6p 3.08 / 5.63 | 5.7 to 6.5 |
| U | 7s 3.58 / 5.78 | 5.6 to 6.9 |

The outer edge is the same for every element because the 0.12 limit
sets it. Caesium's occupied 6s and uranium's 7p come out unbound:
the list cannot hold them. Nearest-neighbour distances (from memory
of standard crystal data, not checked): UO2 U-O 4.5, silicon 4.4,
iron 4.7, uranium metal 5.2 to 5.4, lead 6.6, CsCl 6.7, caesium
metal about 10. In dense solids the neighbours supply the missing
tail; in open solids of large atoms, at surfaces and in molecules
nothing does. One smallest exponent for the whole table is therefore
the wrong shape of rule.

## 3. The Strategic Position

- DECIDED: the basis should align with the engine. Grasp2K has exact
  exchange and no correlation, so its orbitals (a carbon 1s, say)
  are not what the engine's own Hamiltonian produces, and the core
  orthogonalization is exact only with the engine's own core
  orbitals. The orbital-swap runs of 2026-12-20 agree: the energy
  gap between the fitted and the shipped basis traced to the
  outermost core shell. Grasp2K stays as the outside reference.
- DECIDED: do not hunt for a just-right solution of the constrained
  problem. Ask first what each kind of function is for.
- OPEN: whether the radial order of added functions is a
  requirement at all.
- OPEN, and the real judge of everything in 2.3: a small fixed set
  of solids on which a candidate basis is scored for total energy,
  empty bands, conditioning of the overlap matrix and cost. No
  `basisContract` basis has yet been run in the engine (R23).

## 4. How a User Chooses a Basis (the programmer's proposal)

1. DECIDED: the basis is still made when `makeinput.py` builds the
   input, not stored ready-made, so that a user can experiment
   without a database insertion first. (`basisContract` takes well
   under a second for an element.)
2. Today an experiment means copying a `contract` input in the
   database under a new name and passing `-subbasis`. That fills the
   database with poorly named files. PROPOSED in its place: a
   `basis` keyword, in the skeleton file or on the command line of
   `makeinput.py`, with these values.
   - **Range.** `old_style`: today's smallest exponent for each
     element. `standard`: a smallest exponent for each element, set
     by a rule that appeals to physics and to the element.
     `adaptive`: the standard value moved up or down after looking
     at the geometry.
   - **Exchange and correlation.** One functional through the atom,
     the basis and the engine's starting value.
   - **Growth.** Whether minimal to full to extended grows first by
     n or gives priority to a new angular momentum.
   - **Components.** Which equation the functions come from.
3. The input of `basisContract` for each element is copied from the
   database into the temporary input directory and run there. A user
   may change values in it, which calls for a file format that is
   easier to read and change than the present one.

Points settled in discussion:

- DECIDED: an `adaptive` basis must stay fixed through a study, or
  energy differences between structures carry a change of basis.
  That is the user's responsibility. No code will enforce it.
- DECIDED: the fitted potentials for each supported functional are
  computed ahead of time and stored. Only `basisContract` runs when
  the input is made. The fit is the fragile step (see 6).
- DECIDED: the functionals must be reconciled along the whole chain,
  `atomRSCF` to `basisContract` to the engine. Today they are not:
  every shipped atom was made with `atomSCF` code 1 (Wigner),
  whatever the engine is told, and `atomSCF` has its own list of
  codes 0 to 6 while the engine's `xc_code.dat` also has PBE.
- DECIDED (agreed): the keyword should not restate what `-xccode`
  already fixes. One row of `xc_code.dat` gives functional, spin and
  relativity together; the basis follows that row, and the keyword
  carries range and growth. Spin polarization is not a property of
  the basis (both spins use the same radial functions); the choices
  of equation are the four `basisContract` has.
- PROPOSED, not answered: the database file stays read-only and a
  small file in the run directory states only what differs (TOML),
  so that the run records its own departure from the default.
- Seams to name when this is designed: the stored-result cache and
  the guidance database key on the physics of a run, and the basis
  choice must enter that key; each run should keep the resolved
  definition and the `basisContract` record.

## 5. The Rule for the `standard` Range (not yet made)

The programmer's starting point: the covalent and ionic radii, for
example 2 * average(R_covalent, R_ionic). Observations so far:

- A target reach R gives the exponent through 2.2: a = (2.13 / R)^2.
- The factor must be larger than 2. Silicon: covalent radius 2.10,
  ionic (4+) about 0.76; twice the average is 2.9, which gives 0.55,
  but the occupied 3p needs 5.4, about 2.6 covalent radii.
- An ionic radius means different things for different elements: for
  a cation it describes the atom after the electrons in question
  have left (Cs+), and for an anion it exceeds the covalent radius.
- A candidate: reach = the smaller of what the atom's own outermost
  occupied orbital needs (known from the atom, and made with the
  chosen functional) and a multiple of a tabulated radius. The
  second term stops the alkali metals asking for too much.
- Offered and not yet done: a table for every element of the reach
  its outermost orbital needs, its radii, and the smallest exponent
  each candidate rule gives beside today's value. It needs the
  atom's numerical orbitals, so it waits naturally for `atomRSCF`.

## 6. Defects Found Along the Way

- `gaussFit` is non-linear and fits an ion's potential as well as a
  neutral one (within 1.1e-3 beyond 1 Bohr, following -q/r to 80
  Bohr). It can, though, end on a pair of exponents next to zero
  with large opposite coefficients, one exponent slightly negative,
  and return success. A Gaussian with a negative exponent grows
  without limit.
- Nobelium's shipped `gauss.fit` has two negative exponents.
- `basisQuality.py` has no finding for too many peaks, and it counts
  ripples of negligible height as peaks.
- Everything in section 2 is the Schroedinger equation. The other
  three equations were not surveyed.

## 7. Where the Work Went Next

On 2026-12-23 the programmer directed that `atomSCF` be brought up
to `atomRSCF` first (R26), since the rule of section 5 and the
alignment of section 3 both need an atom solved with the engine's
functional. This note is the place to resume from afterwards.

## 8. Directories That Hold the Evidence

All under `jobs/claude/basis_contract/`: `survey_neutral/`,
`alpha_min/`, `ion_potential/`, `wall/` (throwaway scripts in
`wall/prototype/`, results printed and not stored), and the
`quality_si_*` report directories. None is in the repository. They
can be removed once sections 2 and 5 are no longer in question.
