### 28.19 Sources, and What Here Is Not New

**The method is published and standard.** Solving an atom
self-consistently on a radial grid in a local-density potential,
for the Schroedinger, the scalar-relativistic and the Dirac
equation, is done by many programs. A publication that uses
`atomRSCF` cites the method; it does not claim it. Full entries are
in `references.md`.

- **The Dirac equation with a potential that depends on the
  density, and the correction to exchange** (28.2, 28.8):
  Rajagopal and Callaway 1973; MacDonald and Vosko 1979.
- **The scalar-relativistic radial equation** (28.2): Koelling and
  Harmon 1977. That it is the grid form of the `scalar` equation of
  DESIGN 25.4 (Dyall 1994) was worked out for this section.
- **Node counting, integration from both ends and the correction
  of the energy** (28.5, 28.6): textbook methods, going back to
  Hartree; described for all three equations by Certik, Pask and
  Vackar 2013.
- **The functionals** (28.8): Wigner 1934; Ceperley and Alder 1980
  with Perdew and Zunger 1981; Hedin and Lundqvist 1971; Vosko,
  Wilk and Nusair 1980.
- **The numerical rules** (28.4, 28.6): Simpson's rule, the Adams
  formulas and the Runge-Kutta method used to reach the first grid
  points are in every text on numerical analysis; Hairer, Norsett
  and Wanner 1993 is the one named in `references.md`.
- **The two regions next to the nucleus** (28.6, as amended): the
  radius Z / (2 c^2) follows from the equations of 28.2 and was
  worked out for this section; no source was used for it.
- **The reference energies of check 5:** Kotochigova, Levine,
  Shirley, Stiles and Clark 1997.
- **The grid, the mixing rule and the form of the potential file**
  come from `atomSCF`, which descends from the atomic program of
  the OLCAO package.

**How this section was written.** The equations of 28.2 and 28.6
were worked through by Claude on 2026-12-23 from the Dirac equation
and from DESIGN 25, not copied from a source. The entries for
Koelling and Harmon, for Certik and others, for Perdew and Zunger
and for Kotochigova and others were checked against bibliographic
records the same day; those for Wigner, for Ceperley and Alder and
for Hedin and Lundqvist were not, and the formulas of 28.8 were not
compared with the text of any paper. They are the forms in
`atomSCF` and in the engine, corrected where the two disagree by
reasoning that 28.8 sets out, and they are to be compared with the
papers before a basis is released. No source code of any other
program was consulted. As DESIGN 25.13 says of itself, none of this
guarantees that a routine, once written, resembles no routine
elsewhere; the safeguard for the code is that it is written from
this project's own pseudocode.

