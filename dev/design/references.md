## References

H. J. Monkhorst, J. D. Pack, "Special points for
Brillouin-zone integrations," Phys. Rev. B 13, 5188
(1976). DOI: 10.1103/PhysRevB.13.5188
- The uniform reciprocal-space mesh, its offset (shift),
  and symmetry folding to the irreducible zone that
  section 3.7-3.10 specifies. The mesh `imago` builds is
  a Monkhorst-Pack mesh: a regular grid with equal base
  weights, Gamma-centered or half-shifted, reduced by the
  point group.

P. E. Bloechl, O. Jepsen, O. K. Andersen, "Improved
tetrahedron method for Brillouin-zone integrations,"
Phys. Rev. B 49, 16223 (1994). Key equations:
- Eqs. 14-16: analytic DOS formulas (total per
  tetrahedron)
- Eqs. 18-21: corner weights. Cumulative form
  `cornerIntgWt_LAT` from `bloechlCornerWeights` for
  integrated properties; energy derivatives
  `cornerDOSWt_LAT` from `bloechlCornerDOSWt` for
  energy-resolved DOS/PDOS
- Eq. 22: the curvature correction to the corner
  integration weights, `bloechlCornerCorrection` (1.3.1)
- Eqs. 23-24: a comparison between the true Fermi
  surface and the interpolated polyhedral one. Nothing
  in Imago computes them; they are listed so a reader
  meeting the range "22-24" elsewhere knows the
  correction is eq. 22 alone

A. K. Rappe, C. J. Casewit, K. S. Colwell, W. A.
Goddard III, W. M. Skiff, "UFF, a Full Periodic Table
Force Field for Molecular Mechanics and Molecular
Dynamics Simulations," J. Am. Chem. Soc. 1992, 114,
10024-10035.  DOI: 10.1021/ja00051a040
- Table 1: per-element parameters (r_i, Zstar_i,
  chi_i) used for bond stretching (section 4) and
  as inputs to the angle K heuristic (section 4.8.4)
- Eq. 2: natural bond length with electronegativity
  correction
- Eq. 3: bond stretching force constant formula
- Eq. 8: angle bending potential (cosine Fourier
  expansion -- not used directly; section 4.8.2
  explains why the harmonic approximation is preferred)
- Eq. 13: full UFF angle bending force constant K_IJK
  (not adopted; the geometric-mean heuristic in
  section 4.8.4 is used instead)

W. D. Cornell, P. Cieplak, C. I. Bayly, I. R. Gould,
K. M. Merz Jr., D. M. Ferguson, D. C. Spellmeyer,
T. Fox, J. W. Caldwell, P. A. Kollman, "A Second
Generation Force Field for the Simulation of Proteins,
Nucleic Acids, and Organic Molecules," J. Am. Chem.
Soc. 1995, 117, 5179-5197.  DOI: 10.1021/ja00124a002
- Referenced in section 4.8.4 for calibration context:
  typical harmonic angle force constants for organic
  molecules (C-C-C ~ 40, H-C-H ~ 35 kcal/mol/rad^2)

W. L. Jorgensen, D. S. Maxwell, J. Tirado-Rives,
"Development and Testing of the OPLS All-Atom Force
Field on Conformational Energetics and Properties of
Organic Liquids," J. Am. Chem. Soc. 1996, 118,
11225-11236.  DOI: 10.1021/ja9621760
- Referenced in section 4.8.4 for calibration context:
  independent confirmation that organic angle force
  constants fall in the 30-100 kcal/mol/rad^2 range

A. P. Thompson, H. M. Aktulga, R. Berger, et al.,
"LAMMPS - a flexible simulation tool for particle-based
materials modeling at the atomic, meso, and continuum
scales," Comp. Phys. Comm. 2022, 271, 108171.
DOI: 10.1016/j.cpc.2021.108171
- `angle_style harmonic`: E = K (theta - theta_0)^2
  convention used throughout section 4.8


X.-F. Zhong, Y.-N. Xu, W. Y. Ching, "Orthogonalized linear
combinations of atomic orbitals. IV. Inclusion of
relativistic corrections," Phys. Rev. B 41, 10545 (1990).
DOI: 10.1103/PhysRevB.41.10545
- Eq. 3: the Pauli Hamiltonian that section 16.1 restates
  in atomic units and in terms of the potential energy
- Eqs. 13-15: the separation of the Darwin term into
  nuclear, Coulomb and exchange parts (section 16.4)
- Errors as printed, none to be followed literally:
  Eq. 8 lacks the square on AB_x in the exponential;
  Eq. 15 is false as an identity (its left side equals
  -4 pi Z delta(r)), because Eq. 3 is written for the
  scalar potential and Eqs. 12-15 for the potential
  energy; "second derivative" throughout means the
  Laplacian. Eqs. 2, 5 and 7 carry typographical slips

M. Alsharef, "Advancing the Treatment of Relativistic
Theory Within the OLCAO Package and With Application to
Solar Photovoltaic Technologies," Ph.D. dissertation,
University of Missouri-Kansas City (2024).
- Section 2.2 and Appendices A-B: the implementation in
  OLCAO from which Imago's was carried. Section 16.12
  records what is kept, repaired and replaced
- Eq. 2.43 has the sign and the radial-derivative form
  that section 16.4 corrects; Eq. 2.40 (mass velocity as
  a sum of overlap integrals) is not what Imago runs


The eight entries that follow are the sources of section 25. Their
authors, titles, journals, volumes, pages and years were checked
against bibliographic records on 2026-12-20. The equations of
section 25 were NOT compared with the text of any of them: they
were worked from the Dirac equation and agree with the forms these
sources are known for. Comparing them with the papers in hand is
part of the programmer's reading of the section (TODO R18).

R. E. Stanton, S. Havriliak, "Kinetic balance: A partial solution
to the problem of variational safety in Dirac calculations,"
J. Chem. Phys. 81, 1910 (1984).
- The rule that derives each small-component function from a
  large-component function (section 25.3), and the reason a set
  that breaks it gives energies far too low

K. G. Dyall, K. Faegri Jr., "Kinetic balance and variational
bounds failure in the solution of the Dirac equation in a finite
Gaussian basis set," Chem. Phys. Lett. 174, 25 (1990).
- The rule of section 25.3 applied to Gaussians, one small
  function made from each large one; this is the form the
  literature calls restricted kinetic balance
- Shows that the energies of such a solve are not strict upper
  bounds, which is why check E of section 25.9 asks only that
  the exact energies be approached

K. G. Dyall, "An exact separation of the spin-free and
spin-dependent terms of the Dirac-Coulomb-Breit Hamiltonian,"
J. Chem. Phys. 100, 2118 (1994). DOI: 10.1063/1.466508
- The Dirac equation rewritten so that the potential between
  small-component functions separates into a part that does not
  depend on the spin and a part that does. Section 25.4's
  matrices V, T and W are that form for one atom, and its
  `scalar` equation keeps the first part only (the literature's
  name is the spin-free Dirac equation)

L. Visscher, K. G. Dyall, "Dirac-Fock atomic electronic structure
calculations using different nuclear charge distributions,"
At. Data Nucl. Data Tables 67, 207 (1997).
DOI: 10.1006/adnd.1997.0751
- The nucleus as a Gaussian distribution of charge, with a width
  for each element (section 25.5; not used in the first version)
- Reference energies of atoms for the first 109 elements with a
  nucleus of finite size. They are Dirac-Fock energies, so they
  test a program that treats exchange as Grasp2K does and not
  one with a local-density potential

A. K. Rajagopal, J. Callaway, "Inhomogeneous electron gas,"
Phys. Rev. B 7, 1912 (1973). DOI: 10.1103/PhysRevB.7.1912

A. H. MacDonald, S. H. Vosko, "A relativistic density functional
formalism," J. Phys. C: Solid State Phys. 12, 2977 (1979).
DOI: 10.1088/0022-3719/12/15/007
- These two give the Dirac equation with a potential that is a
  function of the electron density, which is the equation
  `basisContract` solves in a fixed potential and `atomRSCF` will
  solve self-consistently (ARCHITECTURE 17.4, 17.6)
- MacDonald and Vosko give the relativistic correction to the
  exchange energy, which `atomRSCF` offers as an input choice
  (section 28.8)

D. D. Koelling, B. N. Harmon, "A technique for relativistic
spin-polarised calculations," J. Phys. C: Solid State Phys. 10,
3107 (1977). DOI: 10.1088/0022-3719/10/16/019
- The scalar-relativistic radial equation, which is the `scalar`
  equation of `atomRSCF` on the grid (section 28.2)

O. Certik, J. E. Pask, J. Vackar, "dftatom: A robust and general
Schroedinger and Dirac solver for atomic structure calculations,"
Comput. Phys. Commun. 184, 1777 (2013).
DOI: 10.1016/j.cpc.2013.02.014
- A published account of node counting, integration from both
  ends and the correction of the energy for the Schroedinger and
  Dirac radial equations (sections 28.5, 28.6). Cited for the
  method; its source code was not consulted

S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D. Stiles,
C. W. Clark, "Local-density-functional calculations of the energy
of atoms," Phys. Rev. A 55, 191 (1997); erratum Phys. Rev. A 56,
5191 (1997). Tables: NIST Standard Reference Database 141.
- Total and orbital energies of every atom from H to U in the
  non-relativistic, scalar-relativistic and Dirac local-density
  approximations, with the functional of Vosko, Wilk and Nusair
  and the exchange correction of MacDonald and Vosko (check 5 of
  section 28.14)

J. P. Perdew, A. Zunger, "Self-interaction correction to
density-functional approximations for many-electron systems,"
Phys. Rev. B 23, 5048 (1981).
- The fit to the correlation energy of Ceperley and Alder that
  the `ceperley-alder` functional uses (sections 28.8 and 29). A
  comment in `atomSCF` gives the page as 5075

Not checked against a bibliographic record (2026-12-23); given as
remembered, to be checked before they are relied on:
E. Wigner, Phys. Rev. 46, 1002 (1934);
D. M. Ceperley, B. J. Alder, Phys. Rev. Lett. 45, 566 (1980);
L. Hedin, B. I. Lundqvist, J. Phys. C 4, 2064 (1971);
M. Gell-Mann, K. A. Brueckner, Phys. Rev. 106, 364 (1957), for the
exact high-density coefficient of the correlation energy that
section 29.2 uses;
S. H. Vosko, L. Wilk, M. Nusair, Can. J. Phys. 58, 1200 (1980),
for the reference functional of section 28.8;
E. Hairer, S. P. Norsett, G. Wanner, "Solving Ordinary Differential
Equations I: Nonstiff Problems," 2nd ed., Springer (1993), for the
Adams and Runge-Kutta formulas of PSEUDOCODE 54.

K. G. Dyall, K. Faegri Jr., "Introduction to Relativistic Quantum
Chemistry," Oxford University Press (2007).

I. P. Grant, "Relativistic Quantum Theory of Atoms and Molecules,"
Springer (2007).
- The two general texts. The quantum number kappa, the radial
  Dirac equations, the exact energies of one electron at a point
  nucleus (check E of section 25.9), and the solution of the
  Dirac equation in a finite set of functions
