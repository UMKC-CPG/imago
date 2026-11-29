## Purpose

Imago is an all-electron electronic structure code that
implements the OLCAO (Orthogonalized Linear Combination of
Atomic Orbitals) method.  It uses periodic boundary conditions
and an LCAO basis to compute electronic properties of a broad
range of material systems: crystals, amorphous solids,
nanoparticles, molecules, interfaces, and grain boundaries.
It is an academic code used for research and student training.

The current development focus comprises five concurrent prongs.
Two of them address Brillouin-zone integration: implementing the
Linear Analytic Tetrahedral (LAT) method, and correcting the
treatment of eigenvector-dependent quantities under IBZ symmetry
reduction. The third addresses SCF startup: augmenting today's
isolated-atom initial potential database with potentials drawn
from converged solid-state calculations, opening a path toward
future environment-aware prediction of the starting potential.
The fourth is infrastructural: a shared system for submitting,
tracking, and harvesting batches of Imago calculations on an
HPC cluster, supporting both near-term needs (the database
build, convergence sweeps, validation harnesses) and longer-term
goals (ab-initio molecular dynamics, high-throughput screening).
The fifth is an accumulation prong that knits the previous two
together: a curated historical-guidance database that records
which convergence settings worked on which families of systems,
so that future calculations can predict a converged operating
point from past experience and verify it with a small targeted
flight instead of an exhaustive grid search.

Three further goals have joined those prongs since. A second
dataspace records what each run cost on the hardware it ran on,
so that resource requests are predicted instead of guessed. The
engine is being parallelized, within one large calculation and
across many small ones. And the electric polarization of
insulating crystals, computed by the Berry-phase method of the
modern theory of polarization, is being brought under this
document chain: an implementation exists that predates the
chain and does not give correct results, and it is being
re-specified from the theory rather than patched.

