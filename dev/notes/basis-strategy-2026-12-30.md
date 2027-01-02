# The Orbital Basis and the Potential Functions: a Strategy

Date: 2026-12-30. Follows `basis-strategy-2026-12-23.md`, which it
does not replace: that note holds the survey of the atoms and the
three remedies tried on the added functions. A working note: nothing
here is binding. Decisions the programmer made are marked DECIDED;
everything else is measurement or proposal. The one thing promoted
into the chain so far is VISION Principle 18. The task entries are
R25, R33 to R35 and R37 of `todo/relativistic-corrections.md`.

Lengths are in Bohr. Energies are in thousandths of a Hartree (mHa)
unless a full value in Hartree is given. Every run is under
`jobs/claude/basis_reach/`; section 9 says which directory holds
what. Unless stated, a run uses the shipped basis and potential
database, the Wigner functional (code 100) and a rough k-point mesh
(`makeinput.py -xccode 100 -kpd 200`), and the engine built from
commit `825c3a2`.

## 1. The Terms

- **The orbital list** of an element is its list of Gaussian
  exponents for the basis: a geometric series, for silicon 21 terms
  from 0.12 to 200,000. Each angular momentum uses the first
  so-many of them, counted from the widest.
- **The potential list** of an element is a second list of
  Gaussians, on which the engine fits the charge density and builds
  the potential: for silicon 16 terms from 0.15 to 1,000,000.
- **Minimal, full, extended** are the three sizes of basis, as in
  the earlier note. The **added functions** are those of the full
  and extended bases beyond the atom's own occupied orbitals.
- **A free basis** has every Gaussian of the orbital list as a
  basis function by itself. It is the limit that any set of atomic
  functions made in that list approaches.
- **The charge missed** is the number the engine prints as
  "Unconstrained Vale Electron Fit Error": how many electrons the
  fit of the charge fails to hold before it is constrained to the
  right total. It measures the total only, not the shape.
- **r99** of an orbital is the radius that holds 99% of it.
- **"Shipped"**, wherever this note uses it, means the basis and
  potential databases as they are installed today (`atomicBDB`,
  `atomicPDB`), before any change this note discusses: the current
  database. It never means a proposed one. From section 13 on the
  word used is "current".

## 2. The Strategy

DECIDED, in the programmer's words: "we want to be good and
recognize the physics now, but we will optimize later." The lists
and the construction of the basis are to be put on a physical
footing now, to within "pretty close". The exact values for each
element are to be refined afterwards with the force and relaxation
tool that is being built (TODO F28 of `todo/forces-and-stress.md`).
What is established now is the reference point that later
optimization starts from; that optimization may alter the basis or
the potential lists.

Three things are decided together, because each constrains the
others (sections 4 to 6):

1. **The range of the orbital list** serves the occupied orbitals
   and is set from the atom.
2. **The construction of the added functions** has a setting of its
   own and does not depend on where the orbital list ends.
3. **The potential list** must be able to draw the charge that the
   orbital list produces, must stay small enough for the fit to
   work, and costs a set of three-centre integrals for every term.

DECIDED: the occupied orbitals stay the atom's own, made with the
Hamiltonian the engine uses. Everything that must match the engine
depends on them alone: the core that the engine orthogonalizes
against, and the atomic density and potential a calculation starts
from. The added functions have no such requirement and may come
from a second solve under a different condition.

DECIDED: a candidate construction is judged by scores on a fixed
set of solids against a reference (section 7), not by argument.

DECIDED (VISION Principle 18): the basis must serve interpretation
and spectra, not only energy.

DECIDED: an adapted basis is the user's choice, case by case.
Comparing systems across a change of basis is close to meaningless,
which is the pressure against adapting; within one series of
calculations an adapted and then fixed basis may be useful and must
stay reachable. VISION Principle 17 stands as written.

## 3. What the Atom Says About the Orbital List

`atomRSCF` was run for all 103 elements with the occupations of the
shipped `atomSCF.dat`, with the three equations (`reach_table.py`;
`table.txt`, `table_dirac.txt`, `percent_table.txt`,
`valence_table.txt`). Every `schroedinger` and `scalar` atom
converged with its outermost orbital bound.

- **The free atom asks for more than the list can give.** By r99 of
  the outermost occupied orbital, 80 elements need a smallest
  exponent below today's 0.12 and 65 need one below 0.10. The
  alkali metals ask for 0.03 to 0.05.
- **What today's 0.12 does** is told by the share of the outermost
  orbital that lies inside its reach (6.15): carbon, oxygen,
  silicon, iron and copper 98% or more; titanium, molybdenum and
  lead about 95%; the lanthanides and actinides 86 to 94%;
  potassium 77%, rubidium 74%, francium 69%, caesium 66%. A rule of
  90% or 95% would cut the elements that work today; only 98 to 99%
  leaves them where they are.
- **Relativity matters from the 4d row down.** The outer s orbital
  contracts by 0.1 (3d row), 0.3 (4d row), 0.5 to 1.1 (lanthanides
  to gold) and 1.0 to 1.35 (actinides). The reach must be taken
  from the `scalar` atom. The two j partners of the `dirac` atom
  differ by up to 1.2 for 6p; the scalar orbital lies between them.
- **The 99% radius of the whole valence charge is not usable** as
  the measure. It depends on which orbitals the shipped atom calls
  valence, and jumps between neighbours for that reason alone (tin
  5.49 with 4d in the valence, antimony 6.15 without).
- The shipped element data has no ionic radii, and no covalent
  radius from radon on except for thorium and uranium.

## 4. What the Engine Says About the Orbital List

The smallest exponent of one element was changed, one element at a
time (`trial/results.txt`). The numbers of this section were made
with the shipped potential lists and the core apart; section 6 says
what of them survives.

- **The large effects exist only in the full basis.** Quartz with
  oxygen's widest Gaussian dropped: minimal -5, full -127, extended
  +18. Water the same: +9, -31, -4. In the full basis each angular
  momentum has one added function, and its shape is whatever the
  wide end of the list makes it.
- **The energy does not follow reach.** Adding one wider Gaussian
  to silicon's list, with every other exponent unchanged, raises
  the energy of the silicon crystal by 5. The basis is a set of
  fixed atomic functions, so a change of the list reshapes every
  one of them.
- **Potassium metal is the exception.** Widening its list to 0.08
  gains 38 in the minimal basis: there the occupied orbital itself
  is cut off. In potassium chloride, where the cation has given the
  electron up, the same change gains under 1.
- **What an element needs depends on its surroundings.** Oxygen
  gains in quartz and water and is indifferent in magnesium oxide.
  Chlorine as an anion, and hydrogen in water, are worse with a
  shorter list.
- Nothing failed below 0.10: potassium and caesium ran at 0.06 and
  0.08 with no warning and no extra cost.

So one number, the smallest exponent, does two jobs: it limits how
far the occupied orbitals can be drawn, and it sets the size of the
added functions. The two jobs pull in different directions, which
is the reason for item 2 of section 2.

## 5. The Added Functions

The earlier note found that nearly every added function is unbound
in the neutral atom and takes its shape from the widest Gaussian.
What was added on 2026-12-30:

- **They are worth their weight, as corrections.** No electron sits
  in one basis function. An occupied state of a solid is a mixture
  of all of them, and the added functions are the only freedom the
  basis has to let an occupied orbital swell, shrink or lean toward
  a neighbour. Minimal to full lowers quartz by 672 per cell.
  Charge transfer makes them more important: an atom that has
  gained charge is not well drawn by the neutral atom's orbitals.
- **They are not to be judged as states of the atom.** Whether an
  added function is bound, or lies outside the one before it, is
  not what a solid uses. On this evidence the open question of the
  earlier note, whether radial order is a requirement, is answered
  no. (Proposal; not yet ruled.)
- **Three constructions** are the candidates, each with one setting
  of its own: a confining wall at a chosen radius; the positive ion
  of a chosen charge; and a split, in which the outer part of an
  occupied orbital is offered as a second function. The split is
  the long-established way in Gaussian basis sets for molecules
  (Ditchfield, Hehre and Pople, J. Chem. Phys. 54, 724 (1971)) and,
  with a split radius, in numerical atomic orbitals (Junquera, Paz,
  Sanchez-Portal and Artacho, Phys. Rev. B 64, 235111 (2001)). A
  related method chooses each added function from a pool by the
  energy it gains (Blum and co-workers, Comput. Phys. Commun. 180,
  2175 (2009)).
- **An idea the programmer found interesting:** split functions for
  the full basis, which serves the ground state, and orbitals of
  the ion for the extended basis, which serves spectra and already
  contains the full basis. An excited atom, or one with a hole in
  its core, does hold the orbitals that the neutral atom does not,
  so there the ion's orbitals are real states. A new angular
  momentum (silicon's d) has no occupied orbital to split and might
  be taken from the ion in both.
- **A split function takes the next label.** The outer part of
  silicon's 3p is written as "4p", so no two functions share
  quantum numbers and the sequence still rises. The engine uses
  the principal quantum number of a valence function only as a
  label (`atomicTypes.f90`, `dos.F90`); the fixed table of
  `populate.F90` concerns the core orbital of a near-edge
  calculation. The Python tools that read those labels have NOT
  been checked.
- **It costs no extra integrals.** The engine computes each pair of
  Gaussians once and then multiplies by the coefficients of each
  function (`integrals.F90`), so a function that uses three of the
  21 Gaussians adds no integral that the occupied orbital did not
  already need.

## 6. The Potential List

Found while the free basis was being checked as a reference
(`trial/free/validate.txt`, `potfit.txt`).

**A wider free basis raised the energy.** Adding one Gaussian
(0.059) to the free basis of silicon raised the energy by 126,
which a basis that contains the old one can never do. The cause was
the fit of the charge: the charge missed went from 0.046 to 0.29 of
28 electrons. With one wider term in the potential list (0.053) the
charge missed is 0.00004 and the wider free basis is lower by 1.2,
as it must be.

**The wide ends of the two lists are tied.** The product of two
orbital Gaussians of exponent a is a charge of exponent 2a. A
potential list that ends at 0.15 draws the charge of orbital
Gaussians down to about 0.075.

**How much the shipped potential lists miss**, with the core in the
valence, full basis:

| Solid | Charge missed | Error of the energy, per atom |
| --- | --- | --- |
| Silicon | 0.046 of 28 | -16 (energy too high) |
| Quartz | 0.11 | +9 (energy too low) |
| Water | 0.005 | -4 |
| Magnesium oxide | 0.0005 | under 1 |
| Potassium metal | 0.0008 | under 0.5 |

The error has either sign: with a poor fit the energy is not
bounded by the true value. Silicon is converged to 0.2 per atom
(three different enlargements agree), water to 0.3, quartz only to
about 0.5. These are errors of the absolute energy. A difference
between two structures of one material, which is what the lists
were chosen for, will carry much less; how much was not measured.

**The gain is at the wide end.** One wider term recovers silicon
completely. Doubling the density of the list without widening it
does not.

**The list cannot simply be enlarged.** The fitting step fails
("Fitting dposvx failed") for magnesium oxide with two wider terms,
for quartz with three, for water with three at doubled density. In
quartz with two wider terms at doubled density the cycle does not
converge in 50 iterations. Dense solids fail soonest.

**Cost** (the programmer's point, and measured): every term of
every type adds a set of three-centre integrals. Quartz takes 16 s
with the shipped lists, 48 s with two wider terms, 106 s with two
wider terms at doubled density, and the iterations rise from 11 to
26 to more than 50.

**Hydrogen's potential list is very coarse**: 6 terms from 0.2 to
1000, each 5.5 times the last, where oxygen has 16. That is why the
water runs looked erratic until carried far enough.

**How the shipped lists were chosen** (the programmer's account):
by a long series of calculations by hand with the orbital basis
taken as fixed. Crystals were relaxed with a conjugate-gradient
method that coupled OLCAO to GULP, and each element's smallest and
largest exponent and number of terms were chosen to give the best
lattice fits on average over a diverse set of materials.

**Energies can be compared across potential lists only with the
core in the valence** (`makeinput.py -nocore`). With the core apart
the printed energy leaves out, by design, the kinetic energy of the
core, its interactions within one site with its own nucleus and
with itself, and its own exchange-correlation energy
(`scfEnergy.F90`). Those are the same for every structure, but the
core charge is fitted with the potential list (`coreCharge.f90`),
so the terms that are kept move when the list changes. Silicon's
printed energy moved by 148 to 344 between lists that each fitted
the charge well; with the core in the valence the same lists agree
to 0.4. This is not a fault and nothing in ordinary use is wrong.
Making the energy absolute would add four terms for each atom in
the energy step of `makeSCFPot`; it was judged not quick and left.

**What survives of section 4** once the potential list is adequate:

| Trial | Shipped lists | Adequate lists |
| --- | --- | --- |
| Quartz, oxygen's widest Gaussian dropped | -127 | -48 |
| Silicon, one wider Gaussian added | +5.0 | +5.7 |
| Potassium metal, list widened to 0.08 | -17.5 | -16.0 |

Sixty percent of the quartz result was the fit of the charge: a
shorter orbital list for oxygen made its charge easier to draw. The
conclusions of section 4 stand in direction, with a smaller size
for the oxide. A guess made along the way, that the fit explained
why silicon is worse with a wider list, was wrong: that effect is
unchanged, and so belongs to the shapes of the atomic functions.

## 7. The Yardstick

**The reference** is the free basis. It needs no change to the
engine: a work script writes one function for each Gaussian into
the input (`trial/free/free_basis.py`). For silicon with the
shipped lists it gives minimal 38.5, full 13.0 and extended 1.3
above the free basis, per cell of two atoms.

**It is stable against small changes** (identical when repeated and
when every coefficient is doubled; 0.004 for a change of 0.4% in
the smallest exponent), although every free run prints the warning
that the overlap matrix is close to singular (1e-17 to 1e-21).
With a potential list of 33 terms and the wider free basis the
cycle did not converge: there the near-dependence does break the
calculation.

**The conditions under which it may be used:** the core in the
valence; potential lists enlarged at the wide end until the charge
missed is below about 0.0001; the charge missed reported with every
energy.

**An error then splits in two.** The list's error is the free basis
in a candidate list against the free basis in a generous list. The
contraction's error is the actual basis against the free basis in
its own list. The first says the list is too short or too thin, the
second that the atomic functions are the wrong shapes, and the
constructions of section 5 are compared by the second.

**The set of solids** (approved 2026-12-30): silicon; quartz;
magnesium oxide; potassium chloride; potassium metal; a water
molecule in a box; copper; and gold in a second round. Each at two
volumes, for an energy difference. Iron is left out (its reference
runs end with a return code of 1, and it is magnetic).

**The scores:** energy above the reference for each atom, in the
three sizes; the error of the energy difference between the two
volumes; the lowest empty states; the engine's measure of
near-dependence; the charge missed; cost (wall time, and the number
of Gaussian pairs within range); and a spectral measure, for which
the optical sum rule is proposed but what the engine's optical
output provides has not been looked at.

**Cost of a free reference**, measured with the shipped lists:
silicon 29 s, water 26 s, magnesium oxide 87 s, potassium metal
8 s, quartz 968 s.

**Thinning the lists** uses the logic `interFit.py` already has for
the Grasp2K fits (search for the smallest list that passes), with
two judges: the atom on the grid from `atomRSCF`, which is exact
and costs under a second, and then the solids. The engine allows p
to use fewer Gaussians than s (TODO R25); silicon's three narrowest
p Gaussians are worth 0.001.

**The first scores of the shipped basis** under these conditions
(`trial/free/yardstick.txt`): energy above the free basis in the
same orbital list, for each atom. Each solid was run with two
enlarged potential lists; the last column is how far the scores
differ between them.

| Solid | Minimal | Full | Extended | Between lists |
| --- | --- | --- | --- | --- |
| Silicon | 35.8 | 6.4 | 1.1 | 0.1 |
| Magnesium oxide | 19.1 | 2.3 | 1.0 | 0.1 |
| Potassium metal | 41.0 | 1.2 | 0.2 | 0.2 |
| Water molecule | 60.6 | 23.2 | 10.5 | 0.3 |

The potential lists were: one and two wider terms for silicon and
potassium; two and three wider terms for water; one wider term,
and doubled density, for magnesium oxide. The absolute energies
differ between the two lists by up to 1.4, but reference and
candidate move together. The extended basis is within about 1 of
the limit of its list in the three solids. The full basis is
uneven. Water is far off at every size. The shipped potential
lists had flattered the minimal basis: silicon's scored 19 for
each atom with the shipped list. No run with the shipped basis
printed the warning of a near-singular overlap. A reference costs
12 to 87 s where the extended basis costs 1 to 9 s.

These scores are the contraction's error alone. Oxygen's orbital
list has no d Gaussians and silicon's no f, so the reference lacks
them as well; the list's error needs a second reference in a more
generous list, not yet run.

**The error of an energy difference.** Each system was run at a
second geometry: the lattice constant shortened by 3%, and for
water the two O-H bonds lengthened by 5%. The table gives the
change of energy from the first geometry to the second in the
reference, and how far each basis is from that, for each cell
(two atoms for silicon and magnesium oxide, one for potassium,
three for water).

| System | Reference | Minimal | Full | Extended |
| --- | --- | --- | --- | --- |
| Silicon | +5.74 | +6.84 | +2.02 | +0.17 |
| Magnesium oxide | +2.87 | +2.90 | +0.73 | +0.30 |
| Potassium metal | -5.42 | -0.34 | -0.48 | -0.01 |
| Water molecule | -0.55 | -22.6 | -11.3 | -6.1 |

In the three solids the error of the difference is several times
smaller than the error of the energy, and the extended basis is
within 0.3. In the minimal and full bases it is not small against
the difference itself: silicon's minimal basis more than doubles
it. Water is wrong at every size, in the direction of a bond that
is too long.

**Which element limits water.** With the functions of one element
free and the other in its shipped basis, at the first geometry,
above the reference for the molecule:

| Oxygen | Hydrogen | Above the reference |
| --- | --- | --- |
| extended | extended | 31.5 |
| free | extended | 19.6 |
| extended | free | 3.5 |
| full | free | 4.0 |

Hydrogen's functions are what is missing. With hydrogen free,
oxygen's full basis is as good as its extended. Two cautions. The
free functions of hydrogen sit 0.96 Angstrom from the oxygen and
so serve it too; the test says the region of the bond is poorly
drawn, more than it says whose functions should draw it. And the
run of the third row did not converge in 50 iterations (its energy
had settled to 0.002); the run with oxygen free and hydrogen in
its full basis stopped with "Total energy is positive", not
explained.

**The first comparison of constructions: hydrogen** (2026-12-31;
`trial/free/hydrogen.txt`, script `h_basis.py`). Hydrogen's
shipped added functions lie outside the molecule: mean radius 3.15
for its 2s and 3.42 for its 2p, where the O-H bond is 1.81 long
and the 1s has 1.64. Only the two functions that the full basis
adds to hydrogen were replaced; the 1s stayed the atom's own and
oxygen kept its shipped full basis. Water: above the reference for
the molecule, and the error of the difference between the two
geometries.

| Added s | Added p | Above | Difference |
| --- | --- | --- | --- |
| shipped | shipped | 69.7 | -11.3 |
| shipped | wall at 1.5 | 68.6 | |
| split, 2 Gaussians | shipped | 38.4 | -5.2 |
| split, 2 Gaussians | field response | 33.8 | -4.8 |
| split, 2 Gaussians | wall at 2 | 26.5 | -5.1 |
| split, 2 Gaussians | wall at 1.5 | 21.4 | -4.2 |
| split, 2 Gaussians | one Gaussian, 1.157 | 20.5 | -3.5 |
| split, 1 Gaussian | one Gaussian, 1.157 | 22.6 | -4.0 |
| wall at 3 | one Gaussian, 1.157 | 30.8 | -5.6 |
| (shipped extended basis, five functions) | | 31.5 | -6.1 |
| (hydrogen free) | | 4.0 | |

"Split, k Gaussians" is the widest k Gaussians of the 1s with the
coefficients they have in it. "Wall at rc" is the second s state,
or the lowest p state, of the atom's own potential plus (r/rc)^6
Hartree; with no wall the script reproduces the shipped functions
and the atom's 1s energy (-0.2337 against -0.2347). "Field
response" is the p function that a weak uniform field mixes into a
hydrogen 1s, (r + r^2/2) exp(-r), fitted in the list.

- **The s function matters most, and the split is what works.**
  It gains 31 with the shipped p. A compact p gains almost nothing
  beside the shipped s (1) and 17 beside the split s.
- **Three functions built this way beat the five shipped ones**,
  in energy and in the difference between geometries.
- **The p function wants a mean radius near 1.1**: a wall at 1.5
  or one Gaussian of exponent 1.157, close to the exponents long
  used for molecules (0.727 in Dunning, J. Chem. Phys. 90, 1007
  (1989); 1.1 in Hariharan and Pople, Theor. Chim. Acta 28, 213
  (1973); both quoted from memory). The field response is too wide
  (mean radius 2.98).
- **A scan with one Gaussian as each function** gave the same
  picture: best with 0.12 for s and 1.157 for p (22.6); a second s
  of 0.544, which repeats the 1s, is the worst (70).

Lithium hydride (rock salt, 4.083 Angstrom from memory), where
hydrogen is an anion, as the check that one basis can serve both.
Its shipped potential lists are adequate (charge missed 0.000002)
and no enlarged list passed the fit. For each cell of two atoms:

| Added s | Added p | Above | Difference |
| --- | --- | --- | --- |
| shipped | shipped | 1.50 | +0.16 |
| shipped | one Gaussian, 1.157 | 1.36 | +0.12 |
| split, 2 Gaussians | one Gaussian, 1.157 | 2.03 | +0.24 |
| split, 2 Gaussians | wall at 1.5 | 2.00 | +0.25 |
| (shipped minimal / extended) | | 5.06 / 0.68 | +0.84 / +0.01 |

The split costs the hydride 0.5 where it gains water 49. One
hydrogen basis can serve both. Not yet done: the extended basis
of hydrogen; a solid in which hydrogen is bonded as in water;
the same test on another element.

**The same comparison for oxygen** (`trial/free/oxygen.txt`,
script `el_basis.py`, which reproduces oxygen's shipped functions
and the atom's orbital energies). Oxygen's occupied 2s and 2p have
mean radii 1.15 and 1.27; its shipped added 3s and 3p, 3.46 and
3.73. "Split k" takes the widest k Gaussians of the 2s and of the
2p. Water, above the reference for the molecule, with hydrogen as
shipped and with hydrogen's best basis from above (split of 2
Gaussians, one Gaussian of 1.157 for p):

| Oxygen's added s and p | Hydrogen shipped | Hydrogen best |
| --- | --- | --- |
| shipped | 69.7 | 20.5 |
| split 1 | 38.7 | 14.2 |
| split 2 | 55.1 | 10.8 |
| split 3 | 75.8 | 15.1 |
| split 4 | 83.4 | 24.8 |
| split 2, s only | 68.3 | 19.4 |
| split 2, p only | 66.0 | 14.1 |
| wall at 3 | 63.6 | 14.9 |
| wall at 4 | 50.4 | 15.4 |

With both atoms split the full basis is 10.8 above the reference,
against 31.5 for the shipped extended basis, and the error of the
difference between the geometries is -1.5, against -11.3 for the
shipped full basis. For oxygen the p function carries the gain.

**A construction must be judged beside a good partner.** Beside
the shipped hydrogen, oxygen prefers its widest function; beside
the better hydrogen, a more compact one. Wide functions on one
atom do the work of a poor basis on its neighbour, and a score
rewards that. Quartz showed it again, for each cell, against
oxygen as shipped:

| Oxygen's added s and p | Silicon shipped | Silicon free |
| --- | --- | --- |
| split 1 | -93.7 | -9.5 |
| split 2 | +5.1 | -13.5 |
| wall at 4 | -38.0 | -6.3 |

With silicon's own functions no longer the weak point, oxygen's
choice matters seven times less and its preference is the same as
in water. The large effects of oxygen's list in quartz, here and
in sections 4 and 6, were mostly oxygen covering for silicon.
Freeing silicon's functions lowers quartz by 189 for each cell,
63 for each silicon atom, where the silicon crystal lacks 6.4 for
each atom in the same basis: silicon's shipped full basis is far
weaker in the oxide than in its own crystal. (The lists were two
wider terms for every type; a run with silicon free takes about
five minutes.)

**The same comparison for silicon** (`trial/free/silicon.txt`,
`silicon_quartz.txt`). The full basis adds a 4s, a 4p and a 3d to
silicon, shipped with mean radii 3.46, 3.51 and 3.63; the d has no
occupied orbital to be split from. The silicon crystal is scored
above its reference for each cell of two atoms; quartz above the
run with silicon free, for each cell of nine atoms, with oxygen
split (2 Gaussians) throughout.

| Added s and p | Added d | Silicon crystal | Quartz |
| --- | --- | --- | --- |
| shipped | shipped | 12.8 | 207.6 |
| shipped | wall at 3 | 4.9 | 44.5 |
| shipped | wall at 3.5 | 3.3 | |
| shipped | wall at 4 | 3.7 | 52.0 |
| shipped | wall at 5 | 5.6 | |
| shipped | one Gaussian, 0.50 | 9.4 | 87.2 |
| split 1 | wall at 3 (quartz), 4 (crystal) | 9.4 | 31.6 |
| split 2 | the same | 11.4 | 41.5 |
| split 3 | the same | 24.4 | 90.7 |
| wall at 4 (quartz), 6 (crystal) | the same | 3.3 | 51.1 |
| split 2 | shipped | 26.3 | 230.6 |

- **Silicon's fault is its d function.** A d confined by a wall at
  3 to 4 (mean radius 1.8 to 2.3) removes 163 of the 208 in quartz
  and 9 of the 13 in the crystal. With it the full basis of the
  crystal (3.3) is close to the shipped extended basis (2.2).
- **The split does little for silicon's s and p.** The shipped
  functions are as good or better in the crystal; in quartz the
  widest split gains 13 and a narrower one loses. Silicon's 3s and
  3p already reach as far as the list allows, so "the widest k
  Gaussians" is a different thing here than for oxygen: a split at
  a chosen radius would be the fair test and was not made.
- **The partner effect again:** beside the shipped d the split
  looks harmful (26 and 231), beside the walled d it does not.
- A walled function for a new angular momentum, a split for one
  that has an occupied orbital: that is what the three elements
  have in common. The wall is second best for s and p everywhere
  and best for d.

Not done for silicon: the second geometry, the extended basis, and
a full reference for quartz with an adequate potential list.

## 8. What Is Open

- The scores so far cover three solids and a molecule. Quartz,
  potassium chloride and copper, the list's error, and the lowest
  empty states have not been scored.
- Why the shipped basis of hydrogen falls so far short in water,
  and whether the same holds for hydrogen in a solid.
- Whether a potential list can be found for quartz, and for dense
  solids, that is adequate and still lets the fit and the cycle
  work. The range between too small and too large is narrow.
- The lattice constants of magnesium oxide (4.212 Angstrom),
  potassium chloride (6.29), potassium metal (5.33) and caesium
  chloride (4.123) are from memory, not from a source.
- No construction of section 5 has been scored. A split basis can
  be written into the input by a work script, and ion functions can
  be made with the existing programs, so the first comparison needs
  no change under `src/`.
- Band gaps and empty states were not compared in any trial.
- VISION Principle 17 asks that a revision be justified by tests it
  could have failed and "not from closer agreement with one
  experiment". Choosing lists by lattice fits, as before and as
  planned with the force tool, is agreement with experiment
  averaged over many materials. How the two fit together is the
  programmer's to say.
- ARCHITECTURE 17 does not yet hold any of this. The sections to be
  checked against Principle 18 are listed in TODO R33.
- Defects found along the way, in TODO R37: the shipped nobelium
  atom has 5f with one electron; `atomRSCF` with `dirac` stops on
  thallium.

## 9. Directories That Hold the Evidence

All under `jobs/claude/basis_reach/`. None is in the repository.

- `reach_table.py`, `valence_table.py`, `percent_table.py` and
  their tables; `runs/<equation>/<element>/`, the 308 atoms.
- `trial/`: `run_one.sh`, `change_list.py`, `skeletons/`,
  `results.txt`, `runs/` (the trials of section 4).
- `trial/free/`: `free_basis.py`, `free_run.sh` (the free basis);
  `pot_extend.py`, `c_run.sh` (an enlarged potential list);
  `validate.txt`, `potfit.txt`; one directory for each run. Runs
  named `p_...` have the core apart, `n_...` the core in the
  valence, `v_...` and `..._free` a free basis. `y_free.sh`,
  `yardstick.txt` (the first scores); `h_basis.py`, `el_basis.py`,
  `hydrogen.txt`, `oxygen.txt`, `silicon.txt`,
  `silicon_quartz.txt` (the comparisons of constructions).
- Scratch: `$IMAGO_TEMP/imago/jobs/claude/basis_reach/`.

## 10. Proposal: How the Added Functions Are Made

Written 2026-12-31 for the programmer's review. Nothing in this
section is decided. It rests on three elements (hydrogen, oxygen,
silicon) in five systems, at the full basis only, and says so
where a rule comes from two cases.

### 10.1 The three kinds of function

1. **An occupied orbital** (core or valence). The atom's own, from
   the atom solved with the engine's Hamiltonian. No setting. This
   is the minimal basis, and it is as decided in section 2.
2. **A split function**: an added function of an angular momentum
   that has an occupied valence orbital. It is the outer part of
   that orbital. It takes the next label (the split of oxygen's 2p
   is "3p").
3. **A confined function**: an added function of an angular
   momentum that no occupied valence orbital has (hydrogen's p,
   silicon's d). It is the lowest state of that angular momentum
   in the atom's own potential with a confining wall added.

The full basis adds one split function for each angular momentum
of the valence, and one confined function of the next angular
momentum where the element has one today. The extended basis is
not proposed here (10.5).

### 10.2 The setting of each, and what would fix it from the atom

**The split function: its size.** In the trials it was "the widest
k Gaussians of the orbital", which is a setting that means
different things for different elements. The proposal is to state
it as a size and let the number of Gaussians follow: the split
function's mean radius is a fixed multiple of the occupied
orbital's. What the trials gave:

| Orbital | Its mean radius | Best split | Ratio |
| --- | --- | --- | --- |
| H 1s | 1.64 | 2.24 | 1.4 |
| O 2s | 1.15 | 1.74 | 1.5 |
| O 2p | 1.27 | 2.54 | 2.0 |
| Si 3s | 2.15 | (shipped 4s: 3.46) | (1.6) |
| Si 3p | 2.63 | (shipped 4p: 3.51) | (1.3) |

A ratio of about 1.5 covers the first three within the coarseness
of the trial (the next choice on either side was worse by 2 to 5
for the molecule). It also explains silicon: the widest function
its list can hold has a ratio of 1.2 for p, short of 1.5, and the
shipped functions, at 1.3 to 1.6, are the nearest thing on offer.
On this reading silicon's split is not a failure of the split but
of the list's reach, which is the question of 10.3.

**The confined function: the wall's radius.** The two cases:

| Element | Best wall | Its mean radius | Occupied peak |
| --- | --- | --- | --- |
| H (p) | 1.5 | 1.13 | 1.07 (1s) |
| Si (d) | 3 to 3.5 | 1.82 to 2.04 | 1.77 (3s), 2.10 (3p) |

"Occupied peak" is the radius at which the outermost occupied
orbital has its maximum. In both, the confined function sits at
that radius, which is where a function that reshapes the occupied
orbital should be. The proposed rule: choose the wall so that
the confined function's mean radius equals the radius of the
maximum of the outermost occupied orbital. Two cases are not a
law; the rule is a starting value.

Both settings are then numbers of the atom (a ratio, and a peak
radius that `atomRSCF` already reports), not of any solid, and one
value of each would serve every element. That is what makes them
a reference point: the later refinement with forces adjusts two
numbers, or a few for each element, and not the Gaussian lists.

### 10.3 The orbital list is then set by the occupied orbitals

With the added functions made this way the smallest exponent no
longer shapes them, and it can be chosen for its other job alone:
to hold the outermost occupied orbital of the `scalar` atom to a
stated share (section 3: 98 to 99% leaves today's good elements
where they are), and to hold the split function of 10.2. The
second is the stricter for silicon, and it is what the list should
be tested against there.

### 10.4 What the engine and the tools would need

- **The engine: nothing.** It takes any coefficients, uses the
  principal quantum number as a label, and computes each pair of
  Gaussians once whatever the functions are (section 5).
- **`basisContract`** would gain the two constructions. The split
  needs only the coefficients it already has. The confined
  function needs the atom's potential on the grid, which
  `atomRSCF` provides, and a wall; DESIGN 27 (set aside) already
  describes a potential for added functions and is the place to
  look before writing anything.
- **The contract input** would gain the two settings in place of
  nothing: today the added functions have no setting at all.
- **The Python tools that read orbital labels** have to be checked
  for an assumption that a label names an atomic state.

### 10.5 What the proposal does not cover

The programmer's response to this list (2026-12-31): none of it is
a second-class issue. Accurate spectra are a main attraction of
the code, they rest on the extended basis and the empty states,
and a change to the basis that harms them may be very hard to put
right afterwards. So the items below are conditions of the
proposal and not its remainder: it is not ready for a ruling until
the empty states and a spectrum have been compared and the
extended basis has been treated with the same care as the full
basis. The shipped basis stays reproducible throughout, so that
any change can be undone.

- **The extended basis.** Not tested. The idea on the table is the
  full basis plus functions of the atom that has lost charge or
  has a core hole, for spectra (section 5).
- **Metals, and elements with d or f electrons.** None tested.
  Potassium metal is the one case where the occupied orbital
  itself was cut by the list.
- **Anions.** In lithium hydride the split cost 0.5 for each cell;
  one case.
- **The potential list.** The tie between the two lists (section
  6) stands whatever the construction; a more compact added
  function should make the charge easier to fit, and that was not
  measured.
- **Empty states and spectra.** Principle 18 asks that a
  construction be tested on more than energy. Every score so far
  is an energy. A compact added function may serve the lowest
  empty states less well than a wide one, and the extended basis
  is where that would be answered.
- **Ionic radii.** The element data has none. If a setting turns
  out to need the size of an ion, the source is Shannon, Acta
  Cryst. A 32, 751 (1976), which the programmer has to hand; the
  rules of 10.2 do not need it.

### 10.6 The checks that would come before any ruling

1. Make the split at a stated size (10.2) and repeat the three
   elements: does a ratio of 1.5 reproduce the best scores?
2. Give silicon a list that can hold a split of that size, with a
   potential list that can draw it, and see whether its split then
   gains as oxygen's does.
3. Apply both rules, unchanged, to elements that were not used to
   find them (magnesium, potassium, chlorine, copper), in the
   solids of section 7. This is the test the rules could fail.
4. Score the lowest empty states for the old and the new full
   basis in silicon and quartz.

### 10.7 Checks 1 and 3: the rules of 10.2 do not hold as stated

Run 2026-12-31 (`trial/free/rules.txt`; kinds `splitr` and `meanr`
of `el_basis.py`). The split at a stated size was made as in
numerical orbitals: the occupied function unchanged beyond a
radius and r^l (a - b r^2) inside it, fitted in the list, the
radius found so that the mean radius has the stated ratio.

**Check 1: no one ratio serves.** Water, above the reference, with
the other atom at its best basis of section 7:

| Function varied | Ratio 1.2 | 1.35 | 1.5 | 1.65 | 2.0 |
| --- | --- | --- | --- | --- | --- |
| Hydrogen's split s | 19.5 | 13.3 | 31.6 | 26.3 | |
| Oxygen's split s | | | 12.1 | | |
| Oxygen's split p | | | 16.4 | | 14.0 |

(11.4 with the widest-two-Gaussians split for all three; the run
at 1.5 for hydrogen did not converge.) Hydrogen wants 1.35 and
loses 6 to 18 a step away; oxygen's s takes 1.5; oxygen's p wants
about 2 and is still 2.6 short of the cruder split. With one ratio
for everything water scored 28.0 (1.3), 29.0 (1.5), 37.3 (1.75)
and 59.1 (2.0), against 10.8 for the best of section 7. The
silicon crystal: 10.3 (1.2), 3.8 (1.35), 10.7 (1.5), against 3.3
with its shipped s and p. The size is not a robust setting: the
score is sharp in it, and the best value differs from orbital to
orbital by more than the sharpness allows.

**The wall rule held for the two elements it came from**: hydrogen
11.4 with the rule against 10.8, silicon 3.3 with the rule against
3.3 at the best wall.

**Check 3: neither rule transfers to magnesium or potassium.**

| System | Change from the shipped full basis | Above |
| --- | --- | --- |
| Magnesium oxide | none | 4.62 |
| | oxygen split | 4.35 |
| | and magnesium's d by the wall rule (2.60) | 3.95 |
| | and magnesium's d at a mean radius of 2.0 | 2.26 |
| | and magnesium's s and p split, 1.35 | 5.70 |
| Potassium metal | none | 1.17 |
| | s split, 1.35 | 1.63 |
| | p by the wall rule (3.38) | 10.47 |
| | d by the wall rule (3.38) | 1.17 |

- The list cannot hold a split of magnesium's 3s or potassium's 4s
  at any ratio above 1 (the search for the split radius ran to its
  limit), and what it made is worse than the shipped function.
- The wall rule gives magnesium's d a small gain and a smaller
  radius a larger one; for potassium's p it is harmful.
- For these two solids the shipped full basis is already within
  1 to 2 for each atom, and nothing tried improves it by much.

**What the two checks leave standing.** The shipped added
functions are too wide for small, compact atoms (hydrogen,
oxygen, and silicon's d in an oxide), and a compact replacement
gains tens for each atom there. They are about right for large,
electropositive atoms, where their size happens to suit. That is
the one-number-for-every-element fault of section 4 seen from the
other side: 0.12 sets one size of added function for the whole
table. A construction with a size of its own is still what is
needed (section 2), but its size is not given by one ratio or by
the peak rule. It has to come either from a quantity of the
element that tracks how compact it is, or from a score.

**A gap in 10.1.** The shipped minimal basis is not only occupied
orbitals. It holds empty orbitals of the valence shell as well:
magnesium's 3p, potassium's 3d, copper's 4p. The three kinds of
10.1 do not say what those are or how they are made, and the
added functions of the same angular momentum (magnesium's 4p)
then have an empty orbital, not an occupied one, below them.
Potassium chloride and copper were not run: they have no
reference yet, and for copper the rules do not say what to do.

## 11. Empty States and the Optical Spectrum

Run 2026-12-31 (`trial/free/spectra.txt`; `optc_run.sh` runs the
self-consistent cycle and the optical job in one basis;
`levels.py` reads the levels from the post-SCF file and
`spectrum.py` the dielectric function). Levels are measured from
the highest occupied level of the same run, because the zero of
energy differs: with an enlarged potential list every level is
shifted by a large constant (silicon's highest occupied level
reads -4.7 eV with the shipped list and -9836 eV with two wider
terms; not traced). The reference is the free basis with as many
states as the extended basis keeps; the free-basis script leaves
`NUM_STATES_TO_USE` at the minimal basis's value, which has to be
raised by hand. The k-point mesh is rough, so the spectra are
spiky and a level that moves by a tenth of an eV moves a spike:
the difference of two curves overstates the error, and the static
dielectric constant and the sums are the steadier measures.

**Silicon** (reference: gap 0.773 eV, static dielectric constant
15.80). "Levels" is the largest deviation of an empty level, in
eV, among those within 5 and within 5 to 10 eV of the top of the
valence band; "valence" the same for the top four occupied bands.

| Basis | Gap | Valence | Levels 0-5 | 5-10 | Dielectric |
| --- | --- | --- | --- | --- | --- |
| minimal | 1.801 | 0.445 | 3.61 | 3.76 | 7.58 |
| full | 0.789 | 0.270 | 0.21 | 0.33 | 15.13 |
| extended | 0.775 | 0.012 | 0.03 | 0.23 | 15.95 |
| full, d walled | 0.908 | 0.020 | 0.75 | 2.53 | 14.15 |
| extended, d walled | 0.792 | 0.008 | 0.12 | 0.86 | 15.54 |
| extended, shipped potential list | 0.943 | 0.078 | 0.20 | 0.60 | 14.68 |
| extended, the ordinary way | 0.963 | 0.091 | 0.20 | 0.63 | 14.58 |

All but the last two rows have the core in the valence and two
wider terms in the potential list. "The ordinary way" is the core
apart and the shipped potential list.

- **The shipped extended basis is very good for silicon's empty
  states**: within 0.03 eV for the first 5 eV, 0.23 to 10 eV, and
  1% in the dielectric constant. Above 10 eV it degrades (2 eV by
  20 eV), as does the reference's own meaning.
- **The walled d function, which won on energy, damages the empty
  states.** In the full basis it brings the energy from 12.8 to
  3.3 and the occupied bands from 0.27 to 0.02 eV, and it raises
  the gap by 0.12 eV, the error of the empty levels from 0.21 to
  0.75 eV (2.5 eV by 10 eV), and takes the dielectric constant
  from 15.13 to 14.15. In the extended basis, where the shipped d
  of the next level is still present, the harm is smaller and
  still there. A wide d is what the conduction band of silicon
  needs. This is the risk of 10.5, measured.
- **The shipped potential list costs silicon 0.17 to 0.19 eV in
  the gap and 8% in the dielectric constant**, whichever way the
  core is treated. That is a larger error in the spectrum than the
  step from the full to the extended basis, and it comes from the
  fit of the charge (section 6), not from the orbital basis.

**Magnesium oxide** (reference: gap 4.614 eV, dielectric constant
3.11, with one wider term in the potential lists):

| Basis | Gap | Valence | Levels 5-10 | 10-20 | Dielectric | Sum to 40 eV |
| --- | --- | --- | --- | --- | --- | --- |
| minimal | 4.435 | 0.474 | 3.66 | 12.9 | 2.26 | 49% |
| full | 4.712 | 0.052 | 0.29 | 2.82 | 2.83 | 78% |
| extended | 4.722 | 0.017 | 0.20 | 0.79 | 2.99 | 90% |
| extended, the ordinary way | 4.741 | 0.014 | 0.22 | 0.81 | 2.97 | 89% |

The gap is 0.1 eV too large in the full and the extended basis
alike. The extended basis holds the levels to 0.2 eV up to 10 eV
above the valence band and loses a tenth of the absorption below
40 eV. The shipped potential lists of magnesium oxide are adequate
and the ordinary way agrees with the other.

**What this says for the strategy.** The energy and the spectrum
ask different things of an added function: the ground state wants
compact functions where atoms are small, the empty states want the
wide ones that are shipped. That is the case for the idea of
section 5 in a firmer form: compact functions as the full basis,
with the shipped wide functions kept in the extended basis, and it
argues against replacing any shipped function. It was not tested
in that form. And for silicon the first thing wrong with the
spectrum is the potential list.

**The combined form, tested** (kind `wide3` of `el_basis.py`).
The full basis takes the compact functions. The extended basis is
that full basis plus the shipped wide functions of the full basis,
which take the places of the functions the shipped extended basis
adds for the same angular momenta; the number of functions is
unchanged. For silicon the compact function is the d (mean radius
2.10) with s and p as shipped; for magnesium oxide, oxygen's split
s and p and magnesium's d (mean radius 2.0). "Energy" is above the
reference for each cell, in thousandths of a Hartree.

| Silicon | Energy | Gap | Valence | Levels 0-5 | 5-10 | Dielectric |
| --- | --- | --- | --- | --- | --- | --- |
| reference | 0 | 0.773 | | | | 15.80 |
| full, shipped | 12.8 | 0.789 | 0.270 | 0.21 | 0.33 | 15.13 |
| full, compact | 3.3 | 0.908 | 0.020 | 0.75 | 2.53 | 14.15 |
| extended, shipped | 2.2 | 0.775 | 0.012 | 0.03 | 0.23 | 15.95 |
| extended, combined | 1.1 | 0.779 | 0.007 | 0.04 | 0.20 | 15.81 |

| Magnesium oxide | Energy | Gap | Valence | Levels 5-10 | 10-20 | Dielectric |
| --- | --- | --- | --- | --- | --- | --- |
| reference | 0 | 4.614 | | | | 3.11 |
| full, shipped | 4.6 | 4.712 | 0.052 | 0.29 | 2.82 | 2.83 |
| full, compact | 2.3 | 4.605 | 0.009 | 3.80 | 5.31 | 2.65 |
| extended, shipped | 2.0 | 4.722 | 0.017 | 0.20 | 0.79 | 2.99 |
| extended, combined | 1.6 | 4.599 | 0.008 | 0.17 | 2.06 | 2.98 |

- **The combined extended basis is as good as the shipped one for
  the spectrum, and better for the energy, the occupied bands and
  the gap** (magnesium oxide's gap error goes from +0.108 to
  -0.015 eV). Its one loss is in magnesium oxide between 10 and 20
  eV above the valence band (2.06 against 0.79 eV), where the
  functions it gave up were doing work; keeping those too would
  cost three more functions for each atom and was not tried.
- **The compact full basis is better for the ground state and
  worse for the spectrum**, in both solids. That matches how the
  bases are used already: the self-consistent cycle defaults to
  the full basis, the optical and near-edge jobs to the extended.
  It would make a spectrum computed in the full basis worse than
  it is today, which has to be weighed.

**One function for both roles: a scan of size** (2027-01-01;
`trial/free/scan.txt`). The question was whether a single added
function, of a size between the shipped and the compact, can
serve the ground state and the empty states together, so that the
full basis need be no larger than today. Silicon's d, with s and p
as shipped, in the full basis; its mean radius is varied by the
wall. The last column is quartz, above the run with silicon free.

| Mean radius | Energy | Gap | Valence | Levels 0-5 | 5-10 | Diel. | Quartz |
| --- | --- | --- | --- | --- | --- | --- | --- |
| reference | 0 | 0.773 | | | | 15.80 | |
| 3.63 (shipped) | 12.8 | 0.789 | 0.270 | 0.21 | 0.33 | 15.13 | 208 |
| 3.3 | 8.1 | 0.779 | 0.141 | 0.11 | 0.53 | 15.69 | 148 |
| 3.0 | 6.7 | 0.770 | 0.081 | 0.06 | 0.84 | 15.88 | 117 |
| 2.7 | 6.0 | 0.800 | 0.052 | 0.15 | 1.26 | 15.76 | 98 |
| 2.4 | 4.7 | 0.836 | 0.029 | 0.36 | 1.85 | 15.28 | 71 |
| 2.1 | 3.3 | 0.908 | 0.020 | 0.75 | 2.53 | 14.15 | |
| 1.8 | 5.2 | 1.021 | 0.025 | 1.09 | 4.74 | 12.37 | 45 |

- **For silicon's d there is a size that is better than the
  shipped one at nearly everything.** At a mean radius of 3.0 to
  3.3 the energy error is halved, the occupied bands are two to
  three times closer, the gap and the empty levels of the first
  5 eV are closer than with the shipped function, and the
  dielectric constant is within 1% where the shipped one is 4%
  low. The price is in the levels from 5 to 10 eV (0.5 to 0.8 eV
  against 0.33). The shipped size is not the best even for the
  spectrum.
- **The energy and the spectrum do part company below about 2.7**:
  the energy keeps improving to 2.1 while the gap and the levels
  worsen steadily.
- **Quartz wants the d more compact than the crystal does.** At
  3.0 it recovers a little over half of what the most compact d
  recovers. One size cannot be best for silicon in both; an
  intermediate one is much better than the shipped in both.

Oxygen's s and p in magnesium oxide, magnesium as shipped, full
basis:

| Oxygen's s and p | Energy | Gap | Valence | Levels 5-10 | 10-20 | Diel. |
| --- | --- | --- | --- | --- | --- | --- |
| reference | 0 | 4.614 | | | | 3.11 |
| shipped | 4.62 | 4.712 | 0.052 | 0.29 | 2.82 | 2.83 |
| split 1 | 4.43 | 4.673 | 0.024 | 0.19 | 3.04 | 2.81 |
| split 2 | 4.35 | 4.593 | 0.019 | 0.18 | 2.44 | 2.84 |
| split 3 | 4.95 | 4.567 | 0.038 | 0.35 | 2.38 | 2.79 |
| wall at 6 | 4.81 | 4.562 | 0.138 | 0.21 | 2.06 | 2.80 |
| wall at 4 | 5.00 | 4.795 | 0.025 | 0.57 | 3.03 | 2.79 |
| wall at 3 | 4.48 | 4.707 | 0.017 | 0.26 | 2.88 | 2.80 |
| wall at 2.5 | 4.55 | 4.650 | 0.018 | 0.36 | 2.55 | 2.78 |

- **For oxygen there is no conflict.** The split that served the
  energy in water and quartz is at least as good as the shipped
  functions on every measure here, the gap included (an error of
  -0.02 eV against +0.10). The effect on the energy of magnesium
  oxide is small either way.
- **So the harm to the levels of magnesium oxide reported above
  (3.80 eV between 5 and 10 eV) came from magnesium's compact d,
  not from oxygen's split.** With silicon's d, that is two cases
  in which the function that is sensitive for the empty states is
  the one of a new angular momentum. The walled functions for
  oxygen's s and p do not vary smoothly with the wall and are no
  better than the split.

Taken together: the split of an occupied orbital may simply
replace the shipped function of the same angular momentum, and a
function of a new angular momentum should be moderately more
compact than the shipped one, not as compact as the energy alone
would make it. On these two solids that is a full basis of
today's size that is better than today's for the energy and for
the spectrum. It has not been tried on hydrogen's p, on a near-
edge spectrum, or on a metal.

**The near-edge spectrum is on hold** (the programmer, 2027-01-01).
The first run, the silicon K edge in the eight-atom cubic cell
with the current basis, stopped at once: "ERROR in buildAtomPerm:
No matching atom for site 5 under operation 2". The input set that
`makeinput.py -xanes -atom 1` writes gives the target and its
neighbours types of their own, which lowers the symmetry, while
its k-point files still list the 48 point operations of the
crystal. Seen on this one case and not traced further; the run is
`jobs/claude/basis_reach/trial/xanes/x_si8_current/si1_1`. Another
session is to bring near-edge calculations back into working
order. Until then the basis work goes on with the optical spectrum
and the other scores, and a near-edge comparison remains owed
before any change to the basis is settled.

**On cost.** A larger basis adds no primitive integrals, and that
is the only step it spares. The size of the matrices enters the
orthogonalization against the core, the assembly of every matrix,
the diagonalization at every k-point of every iteration, the
charge, and every sum over states afterwards. The runs above are
on cells of two atoms, where fixed costs hide this (silicon's full
and extended bases both take 15 s). A change of basis is to be
reported with its matrix dimension before and after and a time
measured on a cell large enough to show it; a larger basis may be
worth its cost in one kind of calculation and not in another.

Not done: quartz; a near-edge spectrum, which needs the core kept
and the reference script extended; a denser k-point mesh; the
partial density of states.

## 12. A Scheme for Choosing and Naming Basis Functions

Opened 2027-01-01. Under discussion; nothing here is decided, and
the programmer's sense is that a redesign would reach far and is
to be approached with caution.

### 12.1 What the programmer asks of a scheme

- **A. Standard sets.** A basic set of bases, each aligned to
  kinds of calculation: efficient, of "reasonable but forgivable
  accuracy", and general purpose for every kind of material.
- **B. Names that say what a function is.** A student should not
  meet "4p" for what is one Gaussian stretching the 3p. Occupied
  orbitals keep their names from chemistry; other functions get
  different, systematic, descriptive names that tools such as
  `makePDOS` can use.
- **C. Switches.** A user who knows what a series of calculations
  needs (polarization functions, say) can turn that on or off.
- **The names of the levels are themselves in question.**
  "Minimal" says something: the least that holds every real
  electron. "Full" and "extended" say nothing by themselves, as
  "super" would not; they mean only "more than the one before".
  Names that state a purpose (split, diffuse, polarization) are
  preferred. "High", for a higher angular momentum, is not liked.
- **The reach above 10 eV matters.** A method of local orbitals
  can describe empty states further up than most plane-wave
  methods, and non-linear optical properties are hoped for; both
  need functions that serve those states.

### 12.2 One design that would answer A, B and C (an idea)

A basis is described as named groups of functions for each
element, and a level is a stated selection of groups.

| Group | What it holds | For silicon |
| --- | --- | --- |
| atomic | the atom's own orbitals | 1s to 3p |
| split | the outer part of a valence orbital | of 3s, of 3p |
| polarization | a compact function of the next l | a compact d |
| diffuse | the wide functions shipped today | "4s", "4p", "3d" |
| (unnamed) | a still higher angular momentum | an f |

Standard sets (A) are fixed, documented selections; a name (B)
comes from the group; a switch (C) turns a group on or off. The
question of three levels or four becomes a question of which
selections are offered.

Names: an occupied orbital keeps its chemistry name (3p). So does
an empty orbital of the valence shell that is a bound state of the
atom (magnesium's 3p), to be confirmed element by element. Every
other function is named by its angular momentum and its group,
with no principal quantum number ("p split", "d polarization", "p
diffuse"), because that number is what claims an atomic state
where there is none.

### 12.3 What the code does today (a first survey, not complete)

- **The names in a partial density of states are not stored; they
  are counted.** `dos.F90` writes the column labels of each atom
  type as (number of core functions of that l) + (position among
  the valence functions) + l, then the letter. Silicon's second
  added p is "5p" because it is the third p after one in the core,
  not because anything says so. The principal quantum numbers in
  the engine's input are read and carried but do not make these
  labels. So the misleading names have one source in the engine,
  and `makePDOS.py` filters on the strings that source writes.
- **The three levels are an integer from 1 to 3** on the engine's
  command line (`basisCode_SCF`, `basisCode_PSCF` in
  `commandLine.f90`), a level number on each function and three
  cumulative counts in the input (`NUM_CORE_RADIAL_FNS`,
  `NUM_VALE_RADIAL_FNS`, `NUM_STATES_TO_USE`), read in `input.f90`
  and `atomicTypes.f90`; and a tag in the names of the HDF5 files
  and of every output file (`gs_scf-fb.hdf5`, `gs_optc-eb...`).
- **The level names run through the scripts**: 59 source files
  use them, `imago.py` most (its options `-scf`, `-pscf` and the
  default level of each kind of job), then `structure_control.py`,
  `makeinput.py`, `makeBDB.py`, `element_data.py`, the guidance
  and curation tools (which record the level of a stored result),
  and about fifteen test files.
- **The definition of each level is data**: the tables
  `MB_BEYOND_CORE`, `FB_BEYOND_MB` and `EB_BEYOND_FB` of
  `elements.dat`, one row for each element, and the three
  `NUM_VALE_ORBITALS_` lines of each element's `contract` input.
- **The core-hole selection** (`populate.F90`) finds the excited
  orbital by a fixed table of (n, l); it concerns core orbitals
  and would not be touched by new names for added functions.
- **The counted names are written in two engine files, at five
  places**: `dos.F90` (the partial density of states by type, by
  atom, and by atom with the magnetic quantum number) and
  `optcSpectra.F90` (the two ends of each pair in the decomposed
  optical spectrum, as "Si_4p"). Both use the same expression.
- **The bond-order and charge output does not use them.**
  `bond.F90` writes the charge of an atom by angular momentum
  alone (s, p, d, f), summed over every function of that l. That
  is already the honest form, and it is the form a name without a
  principal quantum number would extend.
- **Script tools that handle orbital strings**: `makePDOS.py`
  (filters on the column labels the engine wrote; it has no table
  of names of its own), `makeBOND.py` and `bond_analysis.py` (the
  letters), `basisQuality.py` and `org_radwavefn.py` (the atomic
  programs' orbitals). `processPOPTC.py` passes the engine's names
  through.
- **Each kind of job has a default level in `imago.py`** (a table
  of job, default level for the cycle, default level afterwards):
  the density of states, the band structure and most others use
  the full basis; the dipole the minimal; the optical, near-edge
  and non-linear optical jobs the full basis for the cycle and the
  extended afterwards. A set "aligned to a kind of calculation"
  (12.1 A) exists already in this table, under the three names.
- **Stored results are keyed by the level name.** The guidance
  database and the manifest tools accept exactly "mb", "fb", "eb"
  (`VALID_BASES` in `guidance_db.py` and `expand_manifest.py`),
  and every stored entry records one. A renamed or redefined level
  makes stored entries refer to something that no longer exists,
  or silently to something different.
- **Documentation**: the level names appear in 21 files of the
  user documentation (`docs/`), five of them in the theory part of
  the reference manual, and in about twenty files of `dev/`.
- **The tables that define the levels** are read in one place,
  `element_data.py` (and its test).

### 12.4 What a redesign would entail, by part

1. **Names of added functions in output.** Reaches two engine
   files, one tool and the documentation. Stored results are not
   affected.
2. **What the functions of a level are.** Reaches the element
   data, the `contract` inputs and the basis database. Stored
   results are affected: the same name, a different basis.
3. **Groups and switches.** Reaches the input format,
   `makeinput.py`, `imago.py` and the element data. Stored results
   are affected.
4. **New names for the levels.** Reaches all of the above, the 59
   source files, the databases and about 40 documents. Stored
   results are affected.

The first part can be done alone and commits to nothing else. The
second is what sections 7 to 11 have been testing, and it is the
one that changes results without changing any name: a calculation
labelled "fb" before and after would not be the same calculation.
Whatever is decided there needs a way to say which definition a
stored result was made with.

### 12.5 What the databases hold today

Looked at 2027-01-01, in the installed `share/`.

- **The guidance database** (`historicalGuidanceDB`, schema 1):
  24 staged entries, all of crystals, all made with "fb". An entry
  records the level name, the functional, the k-point integration
  and the threshold, and what was measured (gap, k-point density
  needed). It records neither the commit nor anything that
  identifies the basis beyond the two letters.
- **The initial potentials** (`atomicPDB/<element>/
  s_gaussian_pot.toml`, schema 2): 112 stored potentials over the
  103 elements, 8 of them for silicon. Each records its own list
  of potential functions (number, smallest and largest exponent,
  and the exponents) and, where it came from a calculation, the
  commit, the structure, the site and the threshold. It does not
  record the orbital basis it was converged with.
- **The curation records** (`curation/`): the run log carries the
  commit of the engine; the list of reference systems of basis
  development (ARCHITECTURE 16.7) names 26 systems for H, C, N,
  O, Si and Fe. The magnesium oxide, potassium, potassium
  chloride, caesium chloride and lithium hydride cells used in
  this note are not in it and were written by hand.

So little is stored, and it is all replaceable by running again.
A stored potential is tied to its potential list and says so; it
would be unusable, and visibly so, after a change of that list.
A guidance entry made with one definition of "fb" would be used
silently with another. A field that names the definition of the
basis, in both, is what would make a change safe to make.

### 12.6 A clean break is allowed

The programmer, 2027-01-01: this work is part of the transition
from OLCAO to Imago, which is still at an early stage. Much of
OLCAO is still present and is being re-evaluated, and a clean
break may be made where one is needed. A new name has to be
explained; it does not have to agree with how the old one was
read. Students read the new definitions and adapt, and old
calculations are run again before they are analysed.

This is VISION Principle 19. For this section it removes one
constraint: agreement with the old names and with stored results
is not required of a new scheme. Every calculation made before
the change can be run again, and the three databases of 12.5 (the
guidance database, the initial potentials and the curation
records) are to be wiped and rebuilt under the new scheme. They
are not wiped yet: that is to be done later, and in a way that
helps guide the rebuilding. A field in a stored result that names
the definition of the basis is still worth having, so that what
is rebuilt can tell itself from what came before.

## 13. The Potential List: Where Its Terms Sit

Runs of 2027-01-01, in `trial/free/` with the prefix `l_`; the
figures are in `trial/free/potlist.txt`. "Current" means the
database as installed today. All runs keep every core orbital in
the valence, use the current full basis, and differ only in the
list of potential functions.

**What the engine accepts.** A list is read as three numbers: the
smallest exponent, the largest, and the number of terms
(`potTypes.f90`, `makePotAlphas`), and is always an evenly spaced
series in the logarithm. A single term at a chosen exponent
cannot be given without a change to the source, so the scan
varied the three numbers. The work script is `pot_set.py`.

**Silicon, two atoms.** The energy is mHa per cell above the
free-function reference; 12.8 of it is the error of the orbital
basis, found with a list that has settled (18 terms, and the same
to 0.4 mHa with a list twice as dense).

| Smallest | Largest | Terms | Missed | Energy | Gap | Diel. |
| --- | --- | --- | --- | --- | --- | --- |
| reference | | | | 0 | 0.773 | 15.80 |
| 0.15 (current) | 1e6 | 16 | 4.6e-2 | 44.5 | 0.965 | 13.75 |
| 0.0526 | 1e6 | 17 | 4.5e-5 | 12.5 | 0.830 | 14.79 |
| 0.0526 | 3.5e5 | 16 | 4.5e-5 | 12.5 | 0.830 | 14.79 |
| 0.0184 | 1e6 | 18 | 7e-8 | 12.8 | 0.789 | 15.13 |
| 0.0684 | 1.3e6 | 17 | 5.7e-4 | 28.0 | 1.028 | 13.36 |
| 0.0888 | 1.7e6 | 17 | 3.3e-3 | 34.5 | 1.059 | 13.23 |
| 0.1154 | 2.2e6 | 17 | 6.8e-3 | 17.0 | 0.822 | 14.91 |
| 0.05 | 1e6 | 16 | 2.2e-5 | 69.8 | 0.841 | 14.68 |
| 0.05 | 1e6 | 14 | 1.1e-3 | 9.2 | 1.408 | 11.16 |
| 0.05 | 1e6 | 12 | 1.9e-3 | 499.7 | 1.417 | 11.08 |
| 0.05 | 1e5 | 10 | 3.2e-3 | 45.8 | 0.861 | 14.54 |

- **The largest term of silicon's list does nothing.** Rows two
  and three are the same list with and without the term at 1e6,
  and agree to 0.01 mHa. So the list can be moved one step toward
  the wide end at no cost in terms: it loses the term at 1e6 and
  gains one at 0.0526. That removes 32 of the 44.5 mHa and brings
  the gap from 0.965 to 0.830 eV.
- **At the current spacing the result depends on where the terms
  fall.** Rows five to seven are the 17-term list moved as a
  whole by a quarter, a half and three quarters of one step, with
  the spacing unchanged (a ratio of 2.85 between neighbours). The
  energy moves by up to 22 mHa per cell, the gap by 0.23 eV and
  the dielectric constant by 10%. The current placement is near
  the best of these.
- **The charge missed does not show it.** The row with 2.2e-5 of
  an electron missed has the worst energy but one, and the list
  of 14 terms has the best energy and the worst gap. The total
  charge is the only thing that figure measures (section 1), and
  the energy is not a bound when the charge is fitted, so neither
  of them scores a list. The gap and the dielectric constant
  against the reference do.
- **Fewer terms at this reach fail**, and not in order: 14 and 12
  terms put the gap at 1.41 eV, while 10 terms happen to do
  better.

The one list with half the spacing that was run agrees with the
settled one to 0.2 mHa, which points at the spacing; a list of
half the spacing has not been moved about in the same way. Which
part of the list is responsible has not been found, and the
engine cannot space one part of a list more closely than another.

**Quartz, nine atoms.** Each element's list keeps 16 terms and is
moved toward the wide end by whole steps. The energy is mHa per
cell from the list of 18 terms per element.

| Lists | Terms | Missed | Energy | Iterations | Time (s) |
| --- | --- | --- | --- | --- | --- |
| current | 16, 16 | 0.109 | -77.0 | 11 | 16 |
| silicon one step | 16, 16 | -0.016 | +12.5 | 17 | 22 |
| both one step | 16, 16 | -0.017 | +13.6 | 18 | 24 |
| both two steps | 16, 16 | 4.6e-6 | -0.1 | 25 | 43 |
| both two steps wider | 18, 18 | 4.6e-6 | 0 | 26 | 48 |

- **Quartz needs two steps, and gets them without more terms.**
  With both lists moved two steps the result agrees with the list
  of 18 terms to 0.1 mHa. The two largest terms of each list were
  carrying nothing.
- **The time rises all the same**, from 16 to 43 seconds, because
  the calculation takes 25 iterations where it took 11. That is
  the slow convergence with wide terms seen in the earlier runs;
  the number of three-centre integrals is unchanged.
- One step is not a half measure for quartz: the charge missed
  changes sign and the energy is 13 mHa off the other way.

**Eight solids, every list moved by a common factor** (prefix
`m_`; figures in `trial/free/moved.txt`; work scripts
`m_series.sh` and `pot_set.py`). Both ends of every element's
list are divided by 2, 4, 8 or 16 and the number of terms is
kept. The current lists:

| Element | Terms | Smallest | Largest | Ratio of neighbours |
| --- | --- | --- | --- | --- |
| H | 6 | 0.20 | 1e3 | 5.49 |
| Li | 16 | 0.10 | 1e6 | 2.93 |
| C | 16 | 0.20 | 1e6 | 2.80 |
| O | 16 | 0.30 | 1e6 | 2.72 |
| Mg, Si | 16 | 0.15 | 1e6 | 2.85 |
| Cl | 20 | 0.25 | 1e6 | 2.23 |
| K | 20 | 0.08 | 1e6 | 2.36 |

Gap in eV and dielectric constant, full basis, cores in the
valence; "fails" and "no" are the engine's stop "Fitting dposvx
failed".

| Solid | Current | ÷2 | ÷4 | ÷8 | ÷16 |
| --- | --- | --- | --- | --- | --- |
| silicon | 0.965, 13.75 | 1.068, 13.12 | 0.807, 15.02 | 0.789, 15.14 | no |
| diamond | 4.787, 3.932 | 4.779, 3.934 | 4.737, 3.958 | fails | fails |
| quartz | 5.811, 2.187 | 5.858, 2.184 | 5.809, 2.191 | 5.866, 2.181 | no |
| magnesium oxide | 4.711, 2.833 | 4.718, 2.829 | fails | fails | fails |
| lithium hydride | 2.566, 4.847 | 2.568, 4.842 | fails | fails | fails |
| potassium chloride | 4.708, 2.698 | 4.721, 2.696 | 4.721, 2.695 | no | no |
| water molecule | 7.609 | 7.115 | 7.088 | 7.097 | 7.039 |

The total energy, in mHa per cell from the current list (for
potassium the metal, which has no gap):

| Solid | ÷2 | ÷4 | ÷8 | ÷16 |
| --- | --- | --- | --- | --- |
| silicon | -11.0 | -14.8 | -31.0 | |
| diamond | +1.5 | +3.4 | | |
| quartz | +127.2 | +107.3 | +78.0 | |
| magnesium oxide | +4.4 | | | |
| lithium hydride | -0.06 | | | |
| potassium chloride | +1.2 | -0.3 | | |
| potassium | +1.3 | +0.5 | | |
| water molecule | +3.5 | +1.6 | -4.8 | -10.1 |

- **The solids fall into two kinds.** In magnesium oxide, lithium
  hydride, potassium chloride and potassium the current lists are
  already adequate: the gap moves by 0.01 eV and the dielectric
  constant by 0.2%. In silicon and quartz they are not, and
  silicon settles only at a factor of 8 (gap 0.789 eV and 15.14,
  the values of the 18-term list). Diamond lies between. The
  first kind are close-packed or ionic; the second are open
  networks of covalent bonds, with charge far from every nucleus.
- **There is a hard floor, and it depends on the solid.** Every
  solid fails beyond some factor, in the solution of the fit's
  linear equations. The widest functions on neighbouring atoms
  become too nearly the same function for the solver. The floor
  is met where the smallest exponent times the square of the
  distance between nearest atoms falls below roughly 0.2 to 1:
  silicon runs at 0.37 and fails at 0.19, diamond runs at 0.43
  and fails at 0.21, while magnesium oxide already fails at 0.59
  and potassium at 0.73. So the list that silicon needs in its
  own crystal (smallest exponent 0.019) is one that would fail
  for an element whose neighbours are half as far away. This is
  the obstacle to one list per element for every solid.
- **The energy wanders by 1 to 5 mHa where the gap does not
  move** (magnesium oxide, potassium, potassium chloride,
  diamond). That is the dependence on the placement of the terms
  again, and dividing by 2 loses nothing but the tightest term's
  reach, so it is not that.
- **Water does not settle at all**, and hydrogen's list of six
  terms with a ratio of 5.5 is the likely cause, as found before.
- **Quartz is not settled at a factor of 8 in the gap** (5.81,
  5.86, 5.81, 5.87), though its energy is within 1 mHa of the
  18-term result there.

**The same with the core kept apart**, the ordinary way of
running (gap, dielectric constant):

| Solid | Current | ÷2 | ÷4 | ÷8 |
| --- | --- | --- | --- | --- |
| silicon | 0.984, 13.66 | 1.092, 12.95 | 0.855, 14.64 | 0.849, 14.49 |
| diamond | 4.786, 3.934 | 4.780, 3.935 | 4.737, 3.959 | fails |
| magnesium oxide | 4.732, 2.819 | 4.716, 2.827 | fails | |
| lithium hydride | 2.569, 4.843 | 2.571, 4.838 | fails | |
| potassium chloride | 4.719, 2.693 | 4.747, 2.685 | 4.724, 2.694 | |

The pattern and the floors are the same. Silicon improves by the
same step between ÷2 and ÷4 but ends at 0.85 eV and 14.5, not at
0.79 and 15.1: a further 0.06 eV and 4% belong to the separate
treatment of the core and not to the reach of the list. That
remainder is not explained.

**The cost of a wider list: a correction.** The statements above
that moving a list costs nothing "in terms", and that the time
rises only through the number of iterations, are wrong as
statements of cost. The number of terms is unchanged, but a wide
term reaches more neighbours and so enters far more three-centre
integrals than a tight one. The engine's own timing of that stage
("Electronic Potential Integrals"), in seconds:

| Solid | Current | ÷2 | ÷4 | ÷8 |
| --- | --- | --- | --- | --- |
| silicon | 0.7 | 1.1 | 2.1 | 4.7 |
| diamond | 2.6 | 4.2 | 8.5 | |
| quartz | 5.6 | 6.9 | 10.4 | 20.1 |
| magnesium oxide | 1.9 | 2.8 | | |
| potassium chloride | 0.8 | 1.1 | 1.8 | |
| potassium | 0.2 | 0.3 | 0.4 | |

The stage takes three to seven times as long at the widest list
that runs, and it is the stage that dominates a large
calculation. Removing tight terms gives almost nothing back:
silicon's stage takes 0.7 s with 16 terms and 0.6 s with the four
tightest removed. So the cost of a list is carried by its few
widest terms, and the accuracy found above for silicon and quartz
is bought at that price. These are cells of two to nine atoms on
one processor; how the ratio carries to a large cell has not been
measured.

**How many tight terms are needed** (runs `m_*_drop*`, figures in
`trial/free/terms.txt`). The tightest terms are removed one at a
time and the others are not moved; cores in the valence, so the
core's charge is part of what is fitted. Change of the total
energy in mHa per cell from the current list; the gap and the
dielectric constant do not change in the third decimal until the
last column.

| Solid | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | --- | --- | --- | --- | --- | --- |
| silicon | 0.00 | 0.00 | 0.02 | -0.09 | 0.71 | -5.23 |
| diamond | 0.00 | 0.00 | 0.00 | 0.01 | 0.01 | 0.10 |
| quartz | 0.00 | 0.01 | 0.10 | -0.17 | 2.26 | -12.7 |
| magnesium oxide | 0.00 | 0.00 | 0.00 | 0.03 | -0.05 | 0.41 |
| potassium chloride | 0.00 | 0.00 | 0.00 | 0.04 | -0.15 | 0.57 |
| potassium | 0.00 | 0.00 | 0.00 | 0.03 | -0.14 | 0.44 |

- Four terms can go from every list of 16 or 20 terms for at
  most 0.2 mHa per cell. The largest exponent is then 1.5e4 to
  4e4 where it is 1e6 today.
- Read against the nuclear charge Z, every list is unharmed (to
  0.2 mHa) with its largest exponent at 80 times Z squared or
  more, and the loss reaches about half a mHa somewhere between
  15 and 40 times Z squared (silicon at 27, chlorine at 28 with
  potassium at 16, magnesium at 13 with oxygen at 39; carbon is
  still unharmed at 56). A largest exponent set as a multiple of
  Z squared is therefore a candidate criterion for the tight end;
  the multiple between 30 and 80 has not been resolved. It rests
  on six elements, none heavier than potassium.
- Hydrogen is different: its list has six terms, and removing
  one costs 0.2 mHa in lithium hydride and 0.6 in water.
- Nothing is gained in time (see the correction above).

**How close the terms must be** (runs `m_*_dense*`). Both ends of
every list are kept and the number of steps between them is
multiplied, so a list of 16 terms becomes one of 19, 22, 25 or
31. Total energy in mHa per cell from the current list, then the
gap in eV:

| Solid | ×1.2 | ×1.4 | ×1.6 | ×2.0 |
| --- | --- | --- | --- | --- |
| magnesium oxide | -1.51, 4.716 | -1.52, 4.715 | -1.50, 4.715 | -1.49, 4.72 |
| lithium hydride | -0.07, 2.567 | -0.07, 2.569 | -0.07, 2.569 | -0.07, 2.569 |
| potassium chloride | -0.50, 4.712 | -0.50, 4.712 | -0.51, 4.71 | -0.66, 4.71 |
| potassium | +0.25 | -0.58 | -0.70 | -0.78 |
| diamond | +1.24, 4.789 | +2.58, 4.757 | +3.02, 4.743 | +2.71, 4.758 |
| silicon | -18.6, 0.855 | -34.8, 0.852 | -38.7, 0.945 | -34.1, 0.838 |
| quartz | +76.4, 5.892 | +114.3, 5.929 | +131.5, 5.904 | +100.2, 5.840 |

- **Where the reach is sufficient, a fifth more terms is
  enough.** Magnesium oxide, lithium hydride and potassium
  chloride stop changing at the first step, to 0.02 mHa. That is
  a ratio between neighbouring exponents of about 2.3 to 2.4
  where it is 2.7 to 2.9 today (potassium chloride, at 2.2 to 2.4
  today, stops at about 2.0). The current lists of these three
  are 0.1 to 1.5 mHa from the settled value.
- **Diamond and potassium need more**, a ratio near 2.0, and then
  hold to about 0.3 mHa and 0.015 eV. Diamond's settled gap, 4.74
  to 4.76 eV, is the one found by moving its list by 4: diamond
  lacked closeness of terms more than reach.
- **Silicon and quartz do not settle however close the terms**,
  with the smallest exponent where it is today. Theirs is a
  matter of reach, as found above. Water does not settle either.
- With fewer terms than today (×0.8, ×0.6) every solid fails
  badly.
- The time of the three-centre stage rises in proportion to the
  number of terms: magnesium oxide 1.9, 2.3, 2.6, 2.9 and 3.5
  seconds.

**The fitting step, as read** (`scfChargeFit.F90`, and the solver
in `interfaces.F90`, module `O_LAPACKDPOSVX`; read, not changed).
The fit solves one set of linear equations whose matrix is the
overlap of the potential functions, each summed over the lattice
and over the atoms of its type. Its dimension is the number of
potential types times the terms of each, so it is small and the
solution takes no appreciable time. The solver is the LAPACK
routine for a symmetric positive-definite matrix (a Cholesky
factorization, with scaling of rows and columns). It stops when
the factorization meets a pivot that is not positive, and the
position it reports in the failures above is low (2, 3, 6), that
is, among the widest terms. A wide Gaussian summed over a lattice
tends to a constant, so two wide terms become the same function
and the matrix loses rank in double precision. The integrals
themselves are summed to a cutoff of 1e-16, so the fault is the
conditioning and not a truncated sum. The same matrix is solved
in the same way for the electrostatic potential
(`scfElecStatPot.F90`), for the exchange and correlation
potential (`scfExchCorrPot.F90`, `exchCorr.f90`) and for the core
charge (`coreCharge.f90`). A fit that tolerates the loss of rank
(for instance by diagonalizing the matrix and leaving out the
combinations whose eigenvalue is below a threshold) would
therefore be a change at five places of one kind, on a small
matrix, and would add no cost to an iteration. It would not
remove the cost of the wide terms in the three-centre integrals.
Whether the energy and the forces remain well defined when
combinations are left out has not been examined.

**Lists built from the two criteria** (runs `m_*_rule*`, figures
in `trial/free/rule.txt`). The smallest exponent is the current
one; the largest is the first term of the series at or above 80
times Z squared; the ratio between neighbours is 2.3. Energy in
mHa per cell from the current list, with the settled value from
the table of spacings beside it.

| Solid | Terms now | Terms | Energy | Settled | Gap | Stage (s) |
| --- | --- | --- | --- | --- | --- | --- |
| magnesium oxide | 16, 16 | 15, 13 | -1.53 | -1.51 | 4.716 | 1.8 |
| potassium chloride | 20, 20 | 17, 15 | -0.50 | -0.50 | 4.706 | 0.7 |
| lithium hydride | 16, 6 | 12, 9 | +0.11 | -0.07 | 2.570 | 1.4 |
| potassium | 20 | 17 | -0.14 | -0.7 | | 0.2 |
| diamond | 16 | 13 | +1.46 | +2.7 | 4.786 | 2.3 |
| silicon | 16 | 15 | -25.9 | | 0.848 | 0.7 |
| quartz | 16, 16 | 15, 13 | +91.9 | | 5.899 | 5.0 |

For the three ionic solids the list from the criteria reaches
the settled value with fewer terms than today and no more time.
With 40 times Z squared the results are the same to 0.1 mHa
except lithium hydride (0.3). With a ratio of 2.0 diamond
reaches its settled gap (4.748) with 15 terms.

**The smallest exponent mapped in fine steps** (runs
`m_*_scale*_r`, figures in `trial/free/map.txt`): the lists from
the criteria, with the smallest exponent divided by the factor
shown. Gap in eV, dielectric constant, iterations, and the time
of the three-centre stage in seconds.

| Factor | Silicon | Quartz | Diamond |
| --- | --- | --- | --- |
| 1 | 0.848, 14.70, 8, 0.7 | 5.899, 2.184, 12, 5.0 | 4.786, 3.933, 8, 2.3 |
| 1.4 | 1.038, 13.29, 12, 0.9 | 5.863, 2.185, 17, 5.8 | 4.752, 3.950, 8, 3.0 |
| 2 | 0.996, 13.64, 10, 1.1 | 5.810, 2.187, 16, 6.8 | 4.738, 3.958, 8, 4.2 |
| 2.8 | 0.821, 14.87, 10, 1.5 | 5.808, 2.191, 16, 8.2 | 4.752, 3.948, 9, 5.9 |
| 4 | 0.856, 14.54, 15, 2.2 | 5.817, 2.188, 17, 10.8 | 4.758, 3.945, 29, 9.2 |
| 5.6 | 1.002, 13.41, 35, 3.3 | 5.809, 2.191, 22, 14.5 | fails |
| 8 | fails | 5.827, 2.190, 32, 20.9 | |

- **There is no smooth curve of accuracy against cost.**
  Silicon's gap does not approach its settled value (0.789 eV)
  in order: it is 0.82 to 0.86 at factors of 2.8 and 4, and then
  1.00 at 5.6, where the calculation takes 35 iterations.
- **The result degrades before the fit fails.** At the last
  factor that runs, silicon and diamond take three times the
  iterations and give a worse answer (diamond's energy is off by
  57 mHa at a factor of 4). A fit that is nearly singular gives
  a poor solution before it gives none.
- **Closer terms bring the floor nearer.** With a ratio of 2.85
  silicon ran at a factor of 8 and gave the settled values; with
  2.3 it fails there. Closeness of the terms and reach toward
  wide functions both make the fit's matrix worse conditioned,
  and an evenly spaced list cannot have one without the other.
- **Quartz settles in the gap by a factor of 2** (5.81 eV, at
  1.4 times the stage time), and magnesium oxide is unchanged to
  a factor of 2.8 (energy within 0.1 mHa up to 2, gap 4.715).
- Water remains erratic (gap 7.1 to 7.9 eV over the same steps).

So the conditioning of the fit, and not the reach or the number
of terms as such, is what limits the list in silicon, diamond
and quartz. Two of the three numbers have a criterion that holds
across the solids tried. The third cannot be given one of the
same kind while the fit stops, or degrades, on a matrix that is
nearly singular.

**The condition number of the fit's matrix, computed** (work
script `cond.py`, from the matrix each run stores as
`elecStatGroup/potAlphaOverlap`, scaled to a unit diagonal as
the solver scales it). This was a test of the conclusion just
above, and it confirms only part of it.

| Run | Condition number | Outcome |
| --- | --- | --- |
| silicon, current list | 7e2 | gap 0.965 |
| silicon, ratio 2.3, factor 1.4 | 6e3 | gap 1.038 |
| silicon, ratio 2.3, factor 2.8 | 3e4 | gap 0.821 |
| silicon, ratio 2.3, factor 4 | 1e6 | gap 0.856 |
| silicon, ratio 2.85, factor 8 | 1.4e8 | gap 0.789, the best |
| silicon, ratio 2.3, factor 5.6 | 2.3e8 | gap 1.002, 35 iterations |
| quartz, ratio 2.3, factor 8 | 2.7e9 | runs, 32 iterations |
| magnesium oxide, ratio 2.3, factor 2.8 | 1.2e10 | energy off 0.8 mHa |
| diamond, ratio 2.3, factor 4 | 2.5e10 | energy off 57 mHa |
| every run that fails | negative eigenvalue | stops |

- **The failures are explained.** In every failed run the
  smallest eigenvalue of the matrix is negative, by 1e-9 to
  1e-13. A true overlap matrix cannot have one, so the computed
  matrix is wrong at about that level, and the practical limit
  is a condition number near 1e10, not the 1e16 of double
  precision. Gross degradation (diamond) appears only at that
  edge.
- **The scatter in silicon's gap is not explained.** The best
  silicon run has a condition number of 1.4e8 and a poor one has
  6e3. The statement above, that conditioning is what limits the
  list in silicon, is withdrawn for everything but the outright
  failures.
- **What the scatter does follow is the smallest exponent
  itself.** Over the silicon runs of this section that have 15
  or more terms, whatever the ratio (from 2.0 to 3.2):
  with the smallest exponent from 0.115 to 0.15 the gap is 0.81
  to 0.97 eV; from 0.06 to 0.107 it is 1.00 to 1.16 eV in all
  seven runs; at 0.054 and below it is 0.75 to 0.86 eV in nine
  runs of ten (the tenth is the run at the edge of failure).
  So there is a range of the smallest exponent that is worse
  than either side of it. The reason is not known. It means a
  smallest exponent cannot be chosen by moving it a little and
  watching for improvement.
- Water's matrix is well conditioned throughout (4e3 at most),
  so its erratic results have another cause.

**Heavier elements** (runs `m_copper_*`, `m_silver_*`,
`m_gold_*`, `m_ironfcc_*`, `m_srtio3_*`; figures in
`trial/free/heavy.txt`). Copper, silver and gold in the
face-centred cubic cell of one atom, iron in the same cell
without magnetism (the cell `fe_fm-3m_225_1963` of the reference
list), and strontium titanate (five atoms). The lattice
constants other than iron's are from memory. Gold is run without
relativity: this tests the fit and is not a calculation of gold.
Four of the five are metals, so the score is the total energy
with the cores in the valence, in mHa per cell from the current
list; "converged" means unchanged, to the figure shown, when the
number of terms is raised by 20%, 40% and 100% between the same
ends.

The current lists: smallest exponent 0.15 (strontium 0.10), and

| Element | Z | Terms | Largest | Ratio | Largest over Z squared |
| --- | --- | --- | --- | --- | --- |
| Ti | 22 | 22 | 1e7 | 2.36 | 20661 |
| Fe | 26 | 23 | 1e7 | 2.27 | 14793 |
| Cu | 29 | 27 | 1e7 | 2.00 | 11891 |
| Sr | 38 | 24 | 1e7 | 2.23 | 6925 |
| Ag | 47 | 26 | 1e7 | 2.06 | 4527 |
| Au | 79 | 40 | 1e8 | 1.68 | 16023 |

*The tight end.* With the tightest terms removed:

| Solid | Largest over Z squared | Change |
| --- | --- | --- |
| copper | 186, then 47 | 0.00, 0.04 |
| silver | 60, then 14 | -0.02, -0.33 |
| gold | 248 | 0.00 |
| iron | 109, then 21 | -0.03, -0.54 |
| strontium titanate | 281 to 668, then 38 to 120 | 0.10, 0.97 |

The criterion found for the light elements holds: at 80 times Z
squared nothing is lost (the one case near it that shows a loss,
strontium titanate at 38 to 120, has oxygen at 38), and the loss
sets in between about 15 and 50. Gold's list loses eight terms,
copper's eight, silver's and iron's six, for nothing.

*The spacing.* The converged value and what each ratio gives,
with the largest exponent at 80 times Z squared:

| Solid | Converged | 2.3 | 2.0 | 1.9 | 1.8 | 1.7 | 1.6 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| iron | +2.7 | +0.4 | +2.7 | | | | |
| copper | +0.15 | -2.0 | 0.0 | | +0.2 | | |
| strontium titanate | +2.2 | +26.5 | +2.4 | | +2.3 | | |
| silver | -1.1 | -15.5 | +1.3 | -1.2 | -1.1 | -1.1 | -1.1 |
| gold | +0.15 | +132 | +39.7 | | -0.25 | -0.02 | +0.17 |

- **One ratio does not serve every element.** The ratio of 2.3
  that is enough for magnesium oxide is wrong by 15 mHa for
  silver, 26 for strontium titanate and 132 for gold. The ratio
  that is needed falls as the nuclear charge rises: about 2.3 up
  to potassium (2.0 for carbon and potassium), 2.0 for titanium
  to strontium, 1.9 for silver, 1.7 to 1.6 for gold. An atom
  with more shells has more structure in its charge for the list
  to follow.
- **The fall-off beyond the needed ratio is steep**, so this
  number has to be set with a margin.
- **The current database already follows this trend**, from 2.85
  for silicon to 1.68 for gold, but not evenly: iron (2.27),
  strontium and titanium (2.23, 2.36) and silver (2.06) are
  each 1 to 3 mHa per cell from their converged values, and
  copper and gold are converged.

*Lists from the two criteria*, with the ratio each element
needs, against the current lists:

| Solid | Terms now | Terms | Stage now (s) | Stage (s) | From converged |
| --- | --- | --- | --- | --- | --- |
| iron, 2.0 | 23 | 20 | 2.2 | 1.9 | 0.0 (now 2.7) |
| copper, 2.0 | 27 | 20 | 2.5 | 1.9 | 0.15 (now 0.15) |
| SrTiO3, 2.0 | 24, 22, 16 | 22, 19, 16 | 4.5 | 4.2 | 0.2 (now 2.2) |
| silver, 1.9 | 26 | 23 | 2.1 | 1.9 | 0.1 (now 1.1) |
| gold, 1.6 | 40 | 33 | 6.8 | 5.8 | 0.0 (now 0.15) |

In every case the list from the criteria is shorter than the
current one, takes 7% to 24% less time in the three-centre
stage, and is as close or closer to the converged value. The
gap and the dielectric constant of strontium titanate are the
same to 0.01 eV and 0.1% in all the lists that are converged.

Not covered by this: the smallest exponent, which is left as it
is; any element between potassium and titanium other than by
interpolation, or beyond gold; a lanthanide; and the relation of
the needed ratio to Z, which rests on eleven elements and is a
trend, not yet a formula.

**A test of the spacing on the free atom** (work scripts
`atom_fit.py` and `atom_scan.py`; the table for all 103 elements
is `trial/free/atom_scan.txt`). The atom's charge density, as
stored in the basis database (`numericalRho.dat`), is fitted
with a list of potential functions as the engine fits a charge:
least squares in the overlap of the Gaussians, then held to the
right total. The score is the electrostatic self-energy of what
the fit leaves out. The smallest exponent is put at 0.02, wide
enough for every atom's tail, so that only the spacing is
tested; the largest is 80 times Z squared.

The widest ratio at which the atom's leftover is under 0.05 mHa
(and stays under it for every closer spacing), against what the
solids showed:

| Element | Atom test | Solid |
| --- | --- | --- |
| O, Mg | 2.8, 2.65 | 2.85 not enough, 2.3 enough |
| Cl, K | 2.35, 2.2 | converged near 2.0 |
| Fe | 2.15 | 2.27 off by 2.7 mHa, 2.0 converged |
| Cu | 2.05 | 2.0 converged, 2.3 off by 2 |
| Sr | 2.05 | 2.0 converged, 2.3 off by 26 |
| Ag | 1.9 | 1.9 converged, 2.0 off by 2.4 |
| Au | about 1.75 | 1.7 to 1.6 converged, 2.0 off by 40 |
| C | 2.9 | diamond needs about 2.0 |

The atom test reproduces the solids, down to the size of the
errors (gold at 2.0 leaves 19 mHa in the atom), with the
covalent solids as the exception: the free atom holds no charge
in bonds. Over the periodic table the allowed ratio falls
smoothly, from 3.0 for the lightest elements through 2.5 to 2.65
(Na to Si), 2.1 to 2.2 (K to Fe), 1.9 to 2.0 (Y to Cd) and 1.75
to 1.8 (Cs to Pt) to 1.7 for the actinides. The form
coefficient times Z to the power -0.2, with a coefficient of
4.3 and a cap at 3, follows it. A stricter limit of 0.01 mHa
cannot be applied to the heavy elements, whose leftover does not
fall below 0.01 to 0.03 mHa at any spacing with the largest
exponent at 80 times Z squared.

**Twenty solids with lists made by formula** (runs
`m_*_zrule*`; figures in `trial/free/formula.txt`). Eight solids
were added: sodium chloride, calcium oxide, barium oxide,
aluminium, germanium, molybdenum, tungsten and lead (lattice
constants from memory). Each element has the current smallest
exponent, a largest exponent of 80 times Z squared, and its own
ratio: list A has 4.3 times Z to the power -0.2, list B has 4.0
times the same. The comparison is with list B made closer (its
number of steps multiplied by 1.4). Energy in mHa per cell from
that closer list; time of the three-centre stage in seconds.

| Solid | Current | A | B | Stage now | Stage B | Terms now | Terms B |
| --- | --- | --- | --- | --- | --- | --- | --- |
| magnesium oxide | +1.44 | -0.80 | -0.25 | 1.9 | 1.7 | 16, 16 | 14, 12 |
| lithium hydride | -0.23 | -0.23 | -0.23 | 1.4 | 1.2 | 16, 6 | 10, 7 |
| sodium chloride | -2.07 | +2.28 | 0.00 | 1.0 | 0.8 | 16, 20 | 14, 15 |
| potassium chloride | +0.50 | +1.96 | +0.12 | 0.8 | 0.7 | 20, 20 | 18, 15 |
| calcium oxide | +0.01 | -2.43 | +0.40 | 1.8 | 1.5 | 22, 16 | 18, 12 |
| barium oxide | -2.03 | -3.53 | +0.02 | 2.1 | 1.7 | 31, 16 | 27, 12 |
| SrTiO3 | -2.26 | -0.03 | -1.23 | 4.5 | 3.9 | 24, 22, 16 | 23, 18, 12 |
| potassium | +0.67 | +1.06 | +1.27 | 0.2 | 0.2 | 20 | 18 |
| aluminium | +1.23 | +2.68 | +1.58 | 0.7 | 0.7 | 16 | 15 |
| iron | -2.70 | -2.60 | +0.30 | 2.2 | 1.9 | 23 | 19 |
| copper | -0.18 | -0.89 | -0.11 | 2.5 | 1.9 | 27 | 20 |
| molybdenum | +2.12 | +2.34 | +1.04 | 2.0 | 1.8 | 26 | 23 |
| silver | +1.06 | +1.93 | +0.08 | 2.1 | 1.9 | 26 | 24 |
| tungsten | +0.30 | +1.94 | +0.43 | 6.7 | 5.1 | 42 | 30 |
| gold | -0.13 | -0.27 | -0.08 | 6.8 | 5.3 | 40 | 31 |
| lead | +1.11 | +3.21 | +1.05 | 3.4 | 2.6 | 42 | 31 |
| germanium | -1.41 | -8.77 | -0.96 | 1.4 | 1.3 | 24 | 21 |
| diamond | -2.61 | -3.82 | -2.59 | 2.6 | 2.0 | 16 | 11 |

- **List B is the candidate.** It is within 0.5 mHa of its closer
  form in eleven of the eighteen solids and within 1.6 in all but
  diamond. It is as close as the current list or closer in
  fourteen of the eighteen; in the four where it is not
  (potassium, aluminium, calcium oxide, tungsten) the difference
  is 0.1 to 0.6 mHa. List A is too coarse (2 to 9 mHa in several).
- **It costs less.** Every list B is shorter than the current
  one, and the three-centre stage takes 0 to 25% less time
  (tungsten 6.7 to 5.1 s, copper 2.5 to 1.9 s).
- **Whether the closer list is itself converged has not been
  checked** for these solids. The solids where B is 1 mHa or
  more from it are mostly metals (potassium, aluminium,
  molybdenum, lead), whose energies on this rough mesh of k
  points are uncertain at about that level.
- **The covalent solids need closer terms than the atom test
  allows.** Germanium's gap is 0.747 eV with the current list
  (ratio 2.23), 0.676 with A (2.15), 0.489 with B (2.0) and
  0.470 with the closer list (1.64): a change of 0.28 eV from
  the spacing alone. Diamond is 2.6 mHa from the closer list
  with B as with the current one. Silicon and quartz were run
  too and are as unsettled as before (section above); they are
  left out of the table.
- The gaps of the six ionic solids agree between B and the
  closer list to 0.005 eV.

**Three checks of list B** (figures in `trial/free/checks.txt`).

*The metals on a denser mesh of k points* (runs `*_k3000`: 12
points along each axis where the runs above have 5). Energy in
mHa per atom from list B with twice the number of steps; the
third column is list B with 1.4 times the steps, the reference
of the table above.

| Metal | Current | B | B, 1.4 times |
| --- | --- | --- | --- |
| potassium | +0.77 | +1.37 | +0.10 |
| aluminium | +1.38 | +1.89 | +0.45 |
| lead | +1.13 | +1.08 | +0.01 |
| molybdenum | +1.50 | +0.46 | -0.54 |
| copper | -0.14 | -0.07 | +0.06 |
| tungsten (from the 1.4 list) | +0.29 | +0.41 | 0 |

The difference of 1 to 2 mHa found for potassium, aluminium and
lead is the list and not the mesh: it is the same on the denser
mesh. The reference with 1.4 times the steps is itself converged
to 0.5 mHa or better. So the metals whose electrons are nearly
free are not converged by list B, nor by the current list, while
copper and the transition metals are. (Tungsten with twice the
steps did not converge in 50 iterations, and molybdenum took 24:
the closest lists meet the conditioning limit.)

*Closer terms for the covalent solids*: the coefficient of the
ratio lowered from 4.0.

| Coefficient | Diamond | Germanium | Silicon |
| --- | --- | --- | --- |
| 4.0 (list B) | 4.787, -2.8 | 0.489, 40.8 | 0.852 |
| 3.7 | 4.786, -1.7 | 0.463, 43.4 | 0.846 |
| 3.4 | 4.789, -1.6 | 0.463, 43.0 | 0.888 |
| 3.0 | 4.759, -0.3 | 0.517, 38.0 | 0.889 |
| closer lists | 4.755 to 4.758 | 0.470 to 0.538, 36.7 to 42.1 | 0.84 to 0.87 |

(Diamond: gap in eV, energy in mHa per cell from the closer
reference. Germanium: gap, dielectric constant. Silicon: gap.)
Diamond converges at a coefficient of 3.0, a ratio of 2.1, to
0.3 mHa and 0.004 eV. Germanium and silicon do not converge at
any spacing: germanium's gap stays between 0.46 and 0.54 eV and
silicon's between 0.84 and 0.89 (its value with a list that
reaches wide enough is 0.789). Theirs is the matter of reach
that this section began with. All the same, every one of these
lists puts germanium's gap within 0.08 eV of the others, where
the current list gives 0.747.

*List B with the core kept apart*, the ordinary way of running.
Gap, dielectric constant, and the largest deviation of the
levels up to 10 eV from the list with 1.4 times the steps:

| Solid | Current | B | B, 1.4 times |
| --- | --- | --- | --- |
| magnesium oxide | 4.732, 2.819, 0.02 | 4.729, 2.821, 0.01 | 4.726, 2.821 |
| sodium chloride | 4.617, 2.818 | 4.615, 2.822 | 4.609, 2.825 |
| potassium chloride | 4.719, 2.693 | 4.718, 2.695 | 4.713, 2.697 |
| strontium titanate | 1.652, 5.494, 0.02 | 1.675, 5.467, 0.02 | 1.674, 5.471 |
| germanium | 0.696, 27.1, 0.46 | 0.511, 36.6, 0.09 | 0.485, 38.1 |
| copper | levels 0.01 | levels 0.01 | |
| silver | levels 0.09 | levels 0.02 | |
| iron | levels 0.01 | levels 0.01 | |

List B behaves the same with the core kept apart. The current
list's germanium is far from the others here too: a dielectric
constant of 27 against 37 to 38, and levels off by up to 0.46 eV.

**Where the three numbers of a list stand.**

- *Largest exponent*: 80 times Z squared. Holds for every element
  tried, hydrogen to gold.
- *Ratio*: 4.0 times Z to the power -0.2 (at most 3) is enough
  where the charge stays near the nuclei: the ionic solids and
  the transition and noble metals. Where much of the charge lies
  between the atoms (diamond, and the metals with nearly free
  electrons) a closer spacing is needed, about 3.0 times Z to
  the power -0.2 for diamond. A list cannot know which kind of
  solid it will meet, so a single rule for all has to take the
  closer value, and its cost has not yet been measured.
- *Smallest exponent*: no criterion. Silicon, germanium, quartz
  and water depend on it.

**Three rules for the ratio side by side** (figures in
`trial/free/rule30.txt`; the work script `tab.sh` makes the
table). The coefficient of Z to the power -0.2 is 4.0 (list B),
3.4 or 3.0. Energy in mHa per cell from list B with twice the
number of steps, then the time of the three-centre stage in
seconds. Cores in the valence, the rough mesh of k points.

| Solid | Current | 4.0 | 3.4 | 3.0 |
| --- | --- | --- | --- | --- |
| magnesium oxide | +1.49, 1.9 | -0.20, 1.7 | 0.00, 2.0 | +0.06, 2.3 |
| lithium hydride | -0.90, 1.4 | -0.90, 1.2 | -0.86, 1.2 | -0.80, 1.4 |
| sodium chloride | -2.04, 1.0 | +0.02, 0.8 | +0.01, 1.1 | +0.03, 1.3 |
| potassium chloride | +0.76, 0.8 | +0.38, 0.7 | +0.24, 0.9 | +0.23, 1.1 |
| calcium oxide | -0.05, 1.8 | +0.33, 1.5 | +0.02, 1.8 | -0.29, 2.1 |
| barium oxide | -1.23, 2.1 | +0.82, 1.7 | +0.81, 2.2 | +0.26, 3.0 |
| strontium titanate | -1.64, 4.5 | -0.61, 3.9 | +0.46, 4.9 | +0.73, 5.9 |
| potassium | +0.78, 0.2 | +1.37, 0.2 | +0.32, 0.2 | +0.04, 0.3 |
| aluminium | +1.73, 0.7 | +2.08, 0.7 | +0.83, 0.8 | +0.35, 0.9 |
| iron | -2.63, 2.2 | +0.37, 1.9 | +0.10, 2.3 | +0.06, 2.8 |
| copper | -0.12, 2.5 | -0.05, 1.9 | +0.07, 2.3 | +0.06, 2.9 |
| molybdenum | +1.54, 2.0 | +0.47, 1.8 | -0.56, 2.3 | -0.64, 3.2 |
| silver | +1.14, 2.1 | +0.16, 1.9 | +0.07, 2.6 | 0.00, 3.5 |
| gold | -0.22, 6.8 | -0.17, 5.3 | -0.10, 7.6 | fails |
| lead | +1.11, 3.4 | +1.06, 2.6 | -0.05, 3.8 | fails |
| tungsten (see below) | +0.30, 6.7 | +0.43, 5.1 | +0.01, 7.2 | fails |
| germanium | -1.62, 1.4 | -1.17, 1.3 | -0.02, 1.7 | 0.00, 2.1 |
| diamond | -2.83, 2.6 | -2.81, 2.0 | -1.62, 2.3 | -0.26, 2.5 |

(Tungsten's reference did not converge in 50 iterations, so its
row is measured from list B with 1.4 times the steps.)

| | Current | 4.0 | 3.4 | 3.0 |
| --- | --- | --- | --- | --- |
| largest error, mHa per cell | 2.8 | 2.8 | 1.6 | fails in three |
| solids beyond 1 mHa | 11 | 5 | 1 | |
| solids beyond 0.5 mHa | 14 | 8 | 5 | |
| stage time, mean against current | 1 | 0.85 | 1.07 | 1.3 |

- **The coefficient 3.0 is not usable as a general rule.** It
  makes the lists of the heavy elements so close (a ratio of
  1.25 for gold) that the fit fails for gold, lead and tungsten,
  and it costs about 30% more than the current lists.
- **The coefficient 3.4 is within 1 mHa per cell in every solid
  but diamond (1.6), at about the cost of the current lists**
  (7% more on average; less for copper and diamond, up to 24%
  more for silver and germanium). The current lists are beyond
  1 mHa in eleven of the eighteen.
- **The coefficient 4.0 (list B) costs 15% less than the current
  lists** and is beyond 1 mHa in five: potassium, aluminium,
  lead, germanium and diamond.
- **The reference is not beyond doubt for the heavier solids.**
  With twice the steps, strontium titanate takes 38 iterations
  and gold 27, and the gaps of calcium oxide and barium oxide
  differ from those of every other list by 0.02 eV. Differences
  under about 0.5 mHa in those rows should not be read closely.
- Lithium hydride's 0.9 mHa is the same for every list but the
  reference, whose hydrogen has a ratio of 1.7 where the rules
  cap it at 3. Hydrogen's list is still a separate question.
- Silicon and quartz were run and are not converged by any of
  these (silicon 5 to 30 mHa, quartz 4 to 90), as before.
- The gap of germanium is 0.747 eV with the current list and
  0.46 to 0.52 with every other.

**What follows.** Two separate things are wrong with the current
lists for these two solids. They do not reach wide enough, which
moving the list cures with no more terms but at several times
the cost in three-centre integrals. And the spacing is
coarse enough that the placement of the terms matters, which is
presumably part of what the long series of lattice fits behind
the current lists was settling. Not yet known: whether moving
the list holds in the dense solids where enlarging it failed
(magnesium oxide, lithium hydride), what it does with the core
kept apart, whether the slower convergence can be cured, and how
much of the force error that the paused force work is waiting on
either change removes.
