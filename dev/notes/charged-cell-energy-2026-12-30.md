# The Energy of a Cell with Net Charge

Date: 2026-12-30. A working note: nothing here is binding. It
records what the engine computes when the number of electrons in
the cell does not match the nuclear charge, compared term by term
with the electrostatic energy such a cell should have. It is the
first step toward energies of charged defects (the comparison with
deep level transient spectroscopy that is under discussion at the
VISION level). Proposals are marked as such; nothing is decided.

Energies are in Hartree and lengths in Bohr. The runs, the script
`offset_terms.py` that computes every number quoted below, and the
skeletons are under `jobs/claude/charged_cell/`. All runs use the
Wigner functional (`-xccode 100`) without spin polarization.

**Sign convention.** Charge counts electrons, as in the engine: an
electronic charge is positive and a nucleus is negative. A
"potential" is therefore the potential energy of an electron.

## 1. The Questions

A cell was given one electron too many or too few by changing
`NUM_ELECTRONS` in the input by hand. The engine converges, but
three things did not add up:

1. The energy to add or remove an electron disagreed with the
   level the electron enters or leaves by about 0.2, with opposite
   signs for adding and removing, and by the same amount in cells
   of 8 and of 64 silicon atoms.
2. Adding and removing disagreed by different amounts (0.19 and
   0.24).
3. For a water molecule in a box of side L, the energy to remove
   an electron followed a 1/L law whose slope was 23% steeper than
   the value for a point charge in a uniform background.

All three are explained below, by two separate causes. Neither is
an error of the long-range sums themselves.

## 2. What the Engine Does with Such a Cell

- `NUM_ELECTRONS` is the only tie between the electrons and the
  nuclei. `populate` fills that many states and `fitValenceCharge`
  makes the fitted valence charge hold that many electrons. Nothing
  tests that the cell is neutral.
- `divideCharge` splits the fitted electrons of each site into a
  **neutral part**, which balances the nucleus of that site, and a
  **residual**, carried by the broadest Gaussian of the site. In a
  neutral cell the residuals add up to zero. In a charged cell they
  add up to the net charge.
- The neutral parts are summed in real space
  (`neutralAndNuclearQPot`). The residuals are summed by the Ewald
  method (`residualQ`), which leaves out the term of zero wave
  vector. Leaving it out is the same as adding a uniform background
  of opposite charge, which is the standard treatment of a charged
  cell.

## 3. Notation

    nu_i   neutral object of site i: its neutral electrons plus its
           nucleus as a point charge (no net charge)
    r_i    residual of site i: one Gaussian of exponent b_i holding
           Q_i electrons
    dN     net electrons of the cell = sum of Q_i
           (+1: one electron added)
    V      volume of the cell
    Phi0   the potential of all the neutral objects, averaged over
           the cell

A Gaussian `exp(-a r^2)` that holds n electrons, paired with a point
charge of -n at its centre, has a potential whose integral over all
space is `-(pi/a) n`. Hence

    Phi0 = -(pi/V) * sum over sites and Gaussians m of
                     (neutral electrons in m) / a_m

`Phi0` is negative. It is the average inner potential of the
material as built from neutral sites: it does not shrink as the cell
grows, and for a molecule in a box it falls as 1/V.

## 4. First Cause: An Interaction Counted by Halves That Do Not Match

`sumElecStatEnergy` counts each interaction between two charges as
one half from each side. For the interaction between the residuals
and the neutral objects the two halves are

    half 1:  the residuals in the potential of the neutral objects,
             summed in real space;
    half 2:  the neutral objects in the potential of the residuals,
             from the Ewald sum.

In a neutral cell the two are equal. In a charged cell they are not.
The Ewald potential is that of the residuals together with the
uniform background, so half 2 is really (neutral objects) with
(residuals plus background), and

    half 2 = half 1 - dN * Phi0

because the background, which holds -dN electrons spread evenly,
meets the average potential of the neutral objects. Call

    E_B  the electrostatic energy of electrons, nuclei AND
         background, every interaction counted once;
    E_A  the same without the interaction between the background
         and the neutral objects:  E_A = E_B + dN * Phi0.

The engine reports the value half way between:

    E_code = E_B + (1/2) dN Phi0 = E_A - (1/2) dN Phi0

The Hamiltonian contains the real-space potential of the neutral
objects in full, average included. Differentiating the reported
energy with respect to the occupation n of a state of level e gives

    dE_code/dn = e - (1/2) Phi0 + (1/2) dN dPhi0/dn

The last term falls as 1/V. The middle term is the constant offset
of question 1: in silicon `Phi0 = -0.44545`, so the offset is
+0.2227.

The note `forces-energy-hamiltonian-pair-2026-12-27.md` met the
same number from the other side: the derivative of the energy and
the fitted potential differed by "a constant shift of the potential
(0.22 in silicon and KNbO3, 0.007 in water)". For a rearrangement
that keeps the number of electrons it has no effect, which is why
it was set aside there. When the number of electrons changes it is
the whole of the offset.

**The constant of the Ewald sum.** A second, smaller constant comes
from `residualQ`. The potential of the residuals plus background
has zero average if the constant subtracted for each source
Gaussian is `pi/V * (1/mu - 1/b)`, with mu the reference exponent
of the sum. The code subtracts `pi/(V mu)`. The reported energy
therefore also holds

    (1/2) dN * shift,     shift = -(pi/V) * sum over sites Q_i / b_i

This one is in the Hamiltonian as well, so energy and levels stay
consistent; it only moves the energy of a charged cell by a term
that falls as 1/V (-0.0097 for either ion of the 8-atom cell).

## 5. Second Cause: The Correction of the Electron Count

The fitted charge is a least-squares fit followed by a correction
that makes it hold exactly the right number of electrons: a multiple
of w, the least-squares fit of the constant 1. The earlier note
(its section 3) found that this step puts a term into the derivative
of the energy that the Hamiltonian does not have. For one state,
with `miss` the fraction of its electron that the uncorrected fit
fails to hold,

    dE_code/dn = e - (1/2) Phi0 + vbar * miss

where `vbar` is the fitted potential averaged with the weight w
(-0.79 in silicon, -0.33 in neutral water). `miss` differs from
state to state. In silicon the uncorrected fit holds 1.025 electrons
of one taken from the top of the valence band and 0.966 to 0.969 of
one put into the conduction band. That is the asymmetry of
question 2.

The same term means the density at which the cycle stops is not the
density that minimizes the reported energy. A change that moves
`miss` therefore changes the energy at first order:

    dE = vbar * d(total electrons missed)

This is question 3. In the charged water cell the potential of the
periodic images shifts the potential near the molecule by an amount
proportional to 1/L. The fit can represent that shift only where its
Gaussians reach, so the electrons see a well of depth proportional
to 1/L instead of a constant, and the electrons missed by the fit
change in proportion to 1/L (0.156 at 8 Angstrom to 0.135 at 16).

## 6. The Numbers

**Silicon.** E(N+1) - E(N) less the mean of the level in the two
charge states, against `-(1/2) Phi0 + vbar * (change of electrons
missed)`, with `vbar` the mean of the two states:

| Cell | Change | Measured | Predicted |
| --- | --- | --- | --- |
| 8 atoms | electron removed | 0.24215 | 0.24219 |
| 64 atoms | electron removed | 0.24212 | 0.24217 |
| 8 atoms | electron added | 0.19408 | 0.19765 |
| 64 atoms | electron added | 0.19588 | 0.19606 |

The one poorer line is the small cell with an electron added. There
the electron fills a band over a range of 0.015, and the mean of two
levels is a rough stand-in for the level it entered at.

**Helium, a control.** The fit misses only 0.001 of an electron in
He+, and that hardly changes with L. The second cause should then be
absent. Boxes of 8, 10, 12 and 16 Angstrom:

- Slope of the ionization energy against 1/L between neighbouring
  boxes: -1.4318, -1.4281, -1.4254. The value for a point charge is
  -1.4186.
- What is left after the 1/L term falls as 1/V with coefficient
  -1.06 to -1.14. Section 4 predicts -1.10: half of `shift * V`
  (+5.24) and half of `Phi0 * V` (-6.33).

**Water.** The slopes are -1.724, -1.738, -1.751. From 8 to 16
Angstrom the ionization energy rises by 0.01053 more than the
point-charge law allows. `vbar * d(electrons missed)` accounts for
0.00925 of that (0.00334, 0.00251 and 0.00341 over the three
intervals, against 0.00404, 0.00282 and 0.00367). The remainder
falls roughly as 1/V. Its size cannot be separated from the error of
the estimate itself, which uses the mean of `vbar` over each
interval.

## 7. Answers

1. **The offset** is `-(1/2) Phi0` for each electron: the reported
   energy counts the interaction between the background and the
   neutral objects by half. It belongs to the material, not to the
   size of the cell, which is why 8 and 64 atoms agree.
2. **The asymmetry** is the correction of the electron count acting
   on states that the fit represents with different accuracy.
3. **The steep slope in water** is the same correction: the density
   of the converged cycle does not minimize the reported energy, and
   the fit of a constant potential is not constant. The sums over
   the lattice are right, as helium shows.

## 8. What This Means for Charged Defects

- **The offset is a bookkeeping matter and easy to remove.** `Phi0`
  costs one sum over the fitted coefficients. Proposal: report one
  of the two consistent energies of section 4 and say which.
  - `E_A = E_code + (1/2) dN Phi0` pairs with the levels as printed
    today, apart from a term that falls as 1/V. The zero of the
    potential stays where it is: the one set by neutral sites, which
    is the same in a defect cell and in the perfect crystal.
  - `E_B = E_code - (1/2) dN Phi0` is the energy of the electrons,
    nuclei and background. It pairs exactly with levels measured
    from the average potential, as in a plane-wave code, which
    would move every printed level by `-Phi0` (+12 eV in silicon).
  Neither changes the energy of a neutral cell.
- **The correction of the electron count is the serious one.** It
  puts an error into every difference of energy between charge
  states that depends on how well the fit holds the state involved:
  0.02 to 0.03 (0.5 to 0.8 eV) in silicon with the present fitting
  functions. A defect level is wanted to a few hundredths of an eV.
  Way 1 of the earlier note (put the matching term into the
  potential) would make the energy and the levels agree, and the
  1/L law of water come out right, but the agreed value would still
  carry the error of the fit. The size of `miss` for each state is
  the quantity to drive down, and it is printed already for the
  whole cell ("Unconstrained Vale Electron Fit Error").
- **The finite-size terms are then the standard ones.** With both
  causes removed the energy of a charged cell is that of the charge
  in its background: the 1/L term, screened by the material, and a
  1/V term. The usual corrections for charged defects apply
  unchanged.
- **Adding a fraction of nuclear charge to every atom**, the older
  practice, is not needed: the electron count with the implied
  background does the same job, and the engine truncates a nuclear
  charge that is not a whole number in several places.

## 9. Not Known

- The size of `miss` for a localized defect state, and how far a
  better set of fitting Gaussians reduces it. Silicon's whole
  valence charge is over-counted by 1.25% before correction.
- Whether Way 1 lowers or only relocates the error in a difference
  between charge states. A water run with the matching term in the
  potential would show whether the slope returns to -1.4186.
- The behaviour with spin polarization, which a cell with an odd
  number of electrons needs. Every run here is unpolarized.
- The 216-atom silicon runs were not made. With the offset
  explained they would add the screened 1/L term of a delocalized
  charge, which the 8- and 64-atom cells already bracket; they are
  worth their cost only once the two causes are dealt with.
