## 48. The Cut of Small Elements in the Stored Matrices

**Status: written 2026-12-31 (task F32), from a measurement of
the code as it stood. The value it sets, 1e-16, was chosen by
the programmer's ruling of the same day on the measurement of
48.3. PSEUDOCODE 78 implements it; coded and checked the same
day, not installed.**

### 48.1 What the Cut Is, and Why It Exists

The setup computes each matrix of the problem between the basis
functions (the overlap, the kinetic energy, the attraction to
the nuclei, the mass-velocity term, one matrix for each Gaussian
of the fitted potential, and the three-component matrices of
the momentum and the dipole). It then removes the core functions
from each (the orthogonalization) and writes the result to the
HDF5 file of the run, as the upper triangle of the matrix packed
into one long list, compressed by HDF5.

In the routine that makes the packed list, every element whose
magnitude is below a fixed value is replaced by exactly zero.
For a complex matrix the real part and the imaginary part are
tested separately.

**The purpose is compression, and nothing else.** Many elements
of these matrices are zero by the symmetry of the structure, or
are between functions too far apart to overlap. The computation
leaves rounding noise in their place, of the order of 1e-17: a
different meaningless number in every element. Noise does not
compress; a run of exact zeros compresses to almost nothing. In
the reference systems between 44 and 63 percent of the stored
elements are of this kind.

The cut is not an approximation that the method needs, and
nothing downstream relies on an element being exactly zero.

### 48.2 The Value: 1e-16

```
storedElementCut = 1.0e-16
an element (or a real or imaginary part) with magnitude below
   storedElementCut is stored as exactly zero
```

It is the value the input already uses, by default, to decide
that a product of Gaussians is negligible
(`BASISFUNCTION_AND_ELECTROSTATIC_CUTOFFS`), so the program
holds one notion of "negligible" for its integrals and not two.
It is fixed in the code and is not an input: it should never
need to be chosen for a calculation.

**The rule the value must satisfy.** A stored matrix is used
multiplied by a coefficient. The matrix of one potential
Gaussian is multiplied by that Gaussian's coefficient in the
potential, and the error an element can carry into the
Hamiltonian is the cut times the sum of the magnitudes of the
coefficients of the matrices that were cut there. So the cut
must be small against the accuracy wanted DIVIDED BY the
largest coefficients in use, not against the accuracy wanted.
The coefficients of the fitted potential reach about 100. Those
of the Darwin correction of a scalar relativistic run are far
larger, because that correction acts at the nucleus and is
carried by the sharpest Gaussians.

### 48.3 Why Not 1e-10 (the Value until 2026-12-31)

The cut was 1e-10 from the time it was introduced. Its effect on
file size was looked at then and its effect on the results was
not. Measured on 2026-12-31 on the 21 serial reference runs
(task F32; `jobs/claude/force_basis_functions/`, runs
`cutrun_1em10`, `cutrun_1em16`, `cutrun_none`):

**The sharpest potential Gaussians lose most of their matrix.**
A narrow Gaussian fills almost no volume, so its integrals are
small, many of them below 1e-10 though far above the noise. In
water the matrix of the sharpest oxygen Gaussian keeps 96 of its
324 elements.

**Ordinary runs survive it.** With coefficients up to 100 the
Hamiltonian is off by 2e-9 (water) to 1.6e-8 (KNbO3) in an
element, the occupied eigenvalues by about 1e-9, the highest
unoccupied ones by up to 1e-5, and the total energy by nothing
in its eight printed decimals.

**Scalar relativistic runs do not.** Total energy with the cut
at 1e-10, less the total energy with no cut, in hartree:

```
quartz, two runs        -6e-5, -7e-5
KNbO3, two runs         -8.6e-3
gold                    -48.5     (-84.149 against -35.685)
```

The kinetic and mass-velocity energies are nearly the same in
both; the Darwin energy is not (gold: -52.7 hartree with the cut
at 1e-10, +0.13 without). Gold also takes 17 iterations with
the cut at 1e-10 and 8 without.

**With the cut at 1e-16 every run agrees with the run that has
no cut** (gold to 3e-8 hartree in the total energy).

**Size of the stored file,** megabytes:

```
               cut 1e-10   cut 1e-16   no cut
silicon            3.1         3.2       3.7
KNbO3             13.4        14.5      22.0
gold               7.6         7.8       9.4
quartz            16.8        17.2      17.2
water              1.2         1.2       1.2
```

Nearly every element below 1e-10 is also below 1e-16, so the
smaller value keeps most of the saving: it costs 3 to 9 percent
of file size against 1e-10, where no cut at all costs up to 65
percent.

**Not shown.** That the path from the cut to the Darwin energy
is the one described in 48.2 has been inferred from the two
facts (which matrices are emptied; which energy term moves) and
not traced through the code. The three spin-polarized iron runs
of the reference set do not converge in 50 iterations and were
not used as evidence.

### 48.4 What Was Rejected

- **No cut.** Correct, and simplest. Rejected for the file size:
  the noise in the elements that are zero by symmetry would be
  stored at full length for no gain.
- **A cut relative to the largest element of each matrix.** It
  would follow the scale of the matrix, but the matrices of the
  sharp potential Gaussians are small as a whole and are used
  with the largest coefficients, so a relative cut protects
  exactly the wrong way round unless the coefficients are known,
  and they are not known when the matrix is stored.
- **A value set in the input.** It would let a user repeat the
  mistake of 48.3 without a reason to want to.

### 48.5 Consequences

- **Results made before the change.** A scalar relativistic
  result made with the cut at 1e-10 is not to be trusted until
  it has been repeated. Results that are not relativistic are
  unchanged at the precision the program prints.
- **The reference set** needs new baselines for its scalar
  relativistic runs. The stored files of all runs with core
  functions change; their printed results do not.
- **The force** (DESIGN 42) is made of integrals that are never
  cut. With the cut at 1e-16 the Hamiltonian of the cycle and
  the one the force is the derivative of agree to rounding.
- **A system with no core function** is stored with no cut at
  all, because its matrices do not pass through the routine that
  makes the cut. Its results are right and its file is larger
  than it need be. This is left as it is (task F33).
