### 28.3 The Orbitals and Their Electrons

**Every orbital is listed in the input,** with n, l, the number of
electrons it holds, and whether it is core or valence (28.12).
`atomSCF` instead builds the core from a list of fifteen orbitals
written into its source, each taken as full, and reads only the
valence orbitals. A program that is told every orbital has no such
list to outgrow, and an ion with a hole in an inner orbital can be
stated. The driver (ARCHITECTURE 17.7) will write the list from the
element data, as `makeBDB.py` writes the valence part today.

**The number of electrons may be a fraction, and may be zero.** A
fraction is how a partly filled orbital of a spherical atom is
stated. An orbital with no electrons adds nothing to the density and
is solved once, after convergence, so that its energy and reach are
in the record; `atomSCF` treats such an orbital the same way.

**The sum of the electrons need not equal the nuclear charge.** An
ion is stated by its occupations.

**Equal numbers of spin-up and spin-down electrons** (ARCHITECTURE
17.6, ruled 2026-12-23). An orbital's electrons are not divided by
spin. So that two spin directions can be added later for
`schroedinger` and `scalar`, the density and the electrons'
potential are held as arrays with an index for the spin direction
whose only value is 1 in this version.

**For `dirac`, each listed orbital becomes two,** one for each j
(one only, for l = 0). The electrons are divided in proportion to
the number of states each holds:

    j = l - 1/2 :  electrons * l / (2l + 1)
    j = l + 1/2 :  electrons * (l + 1) / (2l + 1)

A full p orbital of 6 electrons becomes 2 and 4. A d orbital holding
6 of its 10 becomes 2.4 and 3.6. This is the spherical average with
every state of the orbital equally filled, and it is the same
division `atomSCF` writes for its unfinished relativistic option.

