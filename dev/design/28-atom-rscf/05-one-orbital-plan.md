### 28.5 Solving for One Orbital: the Plan

For a given potential, an orbital (n, l) or (n, l, j) is found by
choosing a trial energy, integrating the pair of equations of 28.2
outward from the nucleus and inward from large r, and adjusting the
energy until the two pieces join. This is what the second solver of
`atomSCF` does. What is changed is how the first trial energy is
found.

**`atomSCF` uses two solvers.** While the potential is far from
converged it writes the Schroedinger equation as a matrix over the
grid points and takes its lowest solutions, which needs no trial
energy. Once the potential is nearly converged it changes over to
integration, starting from the energies of the iteration before.

**`atomRSCF` uses integration only, and finds the first trial
energy by counting nodes.** An orbital (n, l) has n - l - 1 nodes
(radii other than zero at which P changes sign); this holds for the
large component in the relativistic equations as well. Integrating
outward at a trial energy and counting the nodes says at once
whether the energy is too high (too many nodes) or too low (too
few or just enough). Halving the interval between an energy known
to be too low and one known to be too high closes in on the orbital
from any start. No matrix is needed.

The reason for the change is the Dirac equation. A matrix over the
grid points made from its two first-order equations has solutions
that belong to no electron state, and separating them from the true
ones is a known difficulty. Node counting has no such difficulty and
is the same for all three equations. It is the method of the atomic
program of Certik, Pask and Vackar (2013), among many others.

*What is given up:* the matrix solver returns an energy for every
orbital, bound or not. Node counting finds bound orbitals only. An
orbital that is not bound is reported as not bound (28.6) and no
energy is given for it. *Considered and not adopted:* keeping the
matrix solver for `schroedinger` and `scalar` alone, which would
give the program two ways of starting that could disagree.

