### 28.1 Problem

The basis route of ARCHITECTURE 17 has three steps: solve the atom
on a grid, fit its potential with Gaussians, solve the atom again in
a list of Gaussians. `basisContract` (DESIGN 25) is the third step
and can solve the Schroedinger, the scalar-relativistic and the Dirac
equation. The first step is still `atomSCF`, which can solve only
the Schroedinger equation. A relativistic basis is therefore made
today in a non-relativistic potential, which is adequate for light
elements and wrong for heavy ones (ARCHITECTURE 17.4).

`atomRSCF` is the first step for all three equations. Four things
are asked of it:

1. **The potential,** in the file `gaussFit` reads. This is what the
   program is for.
2. **One statement of the physics** (equation, functional, nucleus,
   occupations and the rest), written once, here, in a form the
   later steps can read, so that the atom, the basis and the engine
   can be held to the same physics.
3. **Measures of how far each orbital and the density reach,** for
   the step that chooses an element's Gaussian list.
4. **The orbitals themselves on the grid,** as the check on what
   `basisContract` finds in Gaussians.

`atomSCF` is the guide. 28.15 goes through everything it does and
says what is kept, what is changed and what is dropped, with the
reason for each.

