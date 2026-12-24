### 28.15 What `atomSCF` Does, and What Becomes of Each Part

Each line names a part of `atomSCF`, then what becomes of it and
where the reason is.

*Input and the atom*

- Labelled input read with the shared reader. KEPT: one style of
  input along the chain.
- Core orbitals taken from a list in the source, all full. CHANGED:
  every orbital is input (28.3).
- Valence orbitals with spin-down and spin-up electrons. CHANGED:
  one number for each orbital (the ruling on spin).
- Fractional and zero occupations; ions. KEPT (28.3).
- The grid and its three numbers. KEPT, renamed and documented
  (28.4).
- Rydberg units, and potentials stored multiplied by r. CHANGED:
  Hartree and plain potentials (ruled 2026-12-23).

*Solving the orbitals*

- The matrix solver used in the first iterations. DROPPED in favour
  of node counting (28.5).
- Integration outward and inward, joined at the turning point.
  KEPT (28.6).
- The energy set to -0.0001 when it is not negative. CHANGED: the
  orbital is reported as not bound, or the program stops (28.6).
- The relativistic flag, with j held in the spin labels and no
  integration routine. DROPPED (ARCHITECTURE 17.6); the three
  equations of 28.2 take its place.

*Density, potential and self-consistency*

- Starting density of exponential form. KEPT; its decay constant
  becomes input (28.9).
- A spline fitted to the density for the running integrals.
  CHANGED: a direct integration rule (28.4).
- The density rescaled to the number of electrons at each
  iteration. CHANGED: reported and not corrected (ruled
  2026-12-23).
- Linear mixing of the potential, the factor cut by 0.8 with a
  floor of 0.25. KEPT; the three numbers become input (28.9).
- A measure of convergence whose divisor can vanish. CHANGED: the
  plain difference (28.9).
- The charged shell. KEPT (ruled 2026-12-23).

*Exchange and correlation*

- Functionals numbered 0 to 6. CHANGED: the engine's three, by
  name (28.8; R36).
- Exchange alone (code 0) with its strength a parameter. DROPPED:
  the engine has no such functional.
- Spin-polarized functionals and the mixing by spin difference.
  DROPPED for now (the ruling on spin).
- The relativistic correction to exchange. KEPT, as a stated input
  (ruled 2026-12-23).

*Output*

- The short-range nuclear term taken out before the fit. KEPT
  (28.13).
- A share of the shell's potential taken out with it. CHANGED: the
  shell stays whole (28.13).
- Fit settings written in the source. CHANGED: input (28.12).
- The potential and density files. KEPT in the same layout, since
  `gaussFit` is unchanged.
- Orbital nodes, extrema and the 90% and 99% radii, in the log.
  KEPT, extended and moved to the record (28.11).
- Orbital kinetic and potential energies. KEPT for `schroedinger`
  only (28.10).
- The virial test. DROPPED: the functionals no longer return
  correlation separately (28.10).
- The total energy and its terms. KEPT (28.10).
- Progress marks on the terminal. KEPT: harmless, and `makeBDB.py`
  captures them.

Three things in `atomSCF` whose purpose its comments could not
state, now explained: the grid parameters (28.4); the second grid
array, which is dr/di (28.4); the factors 2 and 4 and the division
by 3, which are Simpson's rule (28.4).

