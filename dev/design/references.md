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
