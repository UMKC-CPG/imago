### 28.12 Input

One file, `atomRSCF.dat`, in the directory the program is started
in, in the labelled form of `atomSCF.dat` and read with the shared
reader (`O_ReadDataSubs`). First a title line, then:

| Label | Holds |
| --- | --- |
| `ELEMENT_NAME` | the element's symbol |
| `ATOMIC_NUMBER` | Z |
| `EQUATION` | `schroedinger`, `scalar` or `dirac` |
| `NUCLEUS_MODEL` | `point` |
| `NUCLEAR_ALPHA` | the cut-off of 28.13, as in DESIGN 25.5 |
| `LIGHT_SPEED_FACTOR` | a multiplier on c; 1.0 in every real use |
| `BARE_NUCLEUS_TEST` | 1 leaves out the electrons' potential; else 0 |
| `FUNCTIONAL` | a name of 28.8 |
| `EXCHANGE_RELATIVISTIC` | 1 for the correction of 28.8, else 0 |
| `SHELL_CHARGE` | Q_s of 28.7; 0 for no shell |
| `SHELL_RADIUS` | R_s of 28.7 |
| `RADIAL_GRID` | R_max, A and B of 28.4 |
| `MAX_ITERATION` | the iteration limit |
| `CONVG_TOLERANCE` | the tolerance of 28.9 step 5, in Hartree |
| `MIXING` | starting factor, reduction and floor of 28.9 |
| `INITIAL_DENSITY_DECAY` | d of 28.9 step 1 |
| `FIT_SETTINGS` | number of terms, smallest and largest exponent |
| `NUM_ORBITALS` | a count, then one line for each orbital |

An orbital's line holds n, l, its number of electrons, and the word
`core` or `valence`.

**No value has a default inside the program.** Every label must be
present. The values used for a released basis are the driver's to
write, in one place, from the element data.

**`EQUATION`, `NUCLEUS_MODEL` and `LIGHT_SPEED_FACTOR`** have the
names, the values and the meaning they have in `basisContract.dat`
(DESIGN 25.7). The names and the speed of light come from one
module that both programs compile (28.16). With a
`LIGHT_SPEED_FACTOR` other than 1.0 the program writes its log, its
record and its orbitals and no potential file, for the reason 25.7
gives.

**`BARE_NUCLEUS_TEST`** exists for check 2 of 28.14 and for nothing
else. With the value 1 the potential of the electrons (V_H and
v_xc) is left out, the orbitals are solved once in the potential of
the nucleus and the shell, and no potential file is written, as
with a changed speed of light.

**`FIT_SETTINGS`** are copied into the head of the potential file
for `gaussFit`. `atomSCF` has 30 terms and the exponents 0.12 and
10,000,000 in its source. In the mode that file selects, `gaussFit`
uses the two exponents only to lay out its starting list and then
moves every exponent freely; the number of terms is the one setting
that is held (28.16).

**Refused at input,** each with a message that names the label:
an `EQUATION`, `NUCLEUS_MODEL` or `FUNCTIONAL` that is not in the
list; `EXCHANGE_RELATIVISTIC 1` with `schroedinger`; an orbital with
l not below n, with a negative number of electrons or with more than
2 (2l + 1); the same (n, l) twice; a shell charge with a radius that
is not positive. *Amended 2026-12-23,* three more:

- **`EQUATION dirac_high_j`.** That is a choice of what
  `basisContract` writes; the potential for such a basis is that of
  a `dirac` atom.
- **A nuclear charge of c or more** with a relativistic equation,
  where the power g of 28.6 is not a real number. No element is
  near it (Z / c is 0.67 for uranium); it can be reached only by
  lowering `LIGHT_SPEED_FACTOR`.
- **An orbital with l above 3.** Nothing later in the chain holds a
  g orbital (ARCHITECTURE 17.3), and no element through Z = 120
  has an electron in one. The solver itself has no such limit, and
  the number is one named parameter. This is a limit on the l of
  the large component, by which an orbital is labelled. In the
  Dirac equation the small component of an orbital has an angular
  part one unit of l away from that of the large component, so an
  f orbital with j = 7/2 has a small component with the angular
  form of a g function. That needs nothing here: on the grid the
  small component is only the radial function Q, and its angular
  part is never formed. It will matter in the engine, for a basis
  file that carries both components (TODO R28).

**Not carried over from `atomSCF.dat`:** `SPIN_POLARIZATION_FLAG`
and `RELATIVISTIC_FLAG`, replaced by `EQUATION` and the ruling on
spin; `EXCHANGE_CORRELATION_CODE`, replaced by `FUNCTIONAL`;
`MAX_ORB_ANGMOM_QN`, `NUM_CORE_ORBITALS` and `NUM_VALE_ORBITALS`,
replaced by the list of orbitals.

