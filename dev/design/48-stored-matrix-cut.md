## 48. The Cut of Small Elements in the Stored Matrices

**Status: written 2026-12-31 (task F32), from measurements of
the code as it stood. The rule it sets, rounding every stored
element to a multiple of 2^-53, is the programmer's ruling of
the same day on the measurements of 48.3. PSEUDOCODE 78
implements it; coded and checked that day, not installed.**

### 48.1 What the Rounding Is, and Why It Exists

The setup computes each matrix of the problem between the basis
functions (the overlap, the kinetic energy, the attraction to
the nuclei, the mass-velocity term, one matrix for each Gaussian
of the fitted potential, and the three-component matrices of
the momentum and the dipole). It then removes the core functions
from each (the orthogonalization) and writes the result to the
HDF5 file of the run, as the upper triangle of the matrix packed
into one long list, compressed by HDF5.

When the packed list has been made, every element of it is
rounded to the nearest multiple of one fixed step, about
1.1e-16. An element smaller than half the step becomes exactly
zero. For a complex matrix the real part and the imaginary part
are rounded separately.

**The purpose is compression, and nothing else.** It works in
two ways.

- Many elements of these matrices are zero by the symmetry of
  the structure, or are between functions too far apart to
  overlap. The computation leaves rounding noise in their place,
  of the order of 1e-17: a different meaningless number in every
  element. Noise does not compress; a run of exact zeros
  compresses to almost nothing. In the reference systems between
  44 and 63 percent of the stored elements are of this kind.
- Most of the other elements are small (55 to 76 percent of
  them are below 1e-4 in the reference systems). A number in the
  computer keeps about sixteen significant digits whatever its
  size, so an element of 1e-6 is stored with digits down to
  1e-22. After the core functions have been removed an element
  is a difference of numbers of ordinary size and is uncertain
  at about 1e-16 already, and it is used only by being added
  into matrices whose elements are of ordinary size. The digits
  below the step are stored at full cost and carry nothing.
  Rounded away, they become zeros that compress.

The rounding is not an approximation that the method needs, and
nothing downstream relies on an element being exactly zero or
on its being a multiple of the step.

### 48.2 The Step: 2^-53

```
storedElementStep = 2^-53        (about 1.11e-16)
stored element = storedElementStep
                 * nearest whole number to
                   (element / storedElementStep)
```

**Why a power of two.** A real number is held in binary. A
multiple of 2^-53 has zeros in all of its binary digits below
that place, and those zeros are what the compression removes. A
multiple of the decimal number 1e-16 has no such zeros and would
compress no better than the element it replaced.

**Why this power.** 2^-53 is half the spacing of the numbers the
computer can hold just above 1. An element of magnitude 1 or
more is therefore not changed at all, and no element is changed
by more than half a step, 5.6e-17. The step is also close to the
value the input uses, by default, to decide that a product of
Gaussians is negligible (`BASISFUNCTION_AND_ELECTROSTATIC_CUTOFFS`,
1e-16), so the program holds one notion of "negligible" for its
integrals. It is fixed in the code and is not an input: it
should never need to be chosen for a calculation.

**One statement for the whole matrix.** The rule is the same for
every element, so it is applied to the packed list as a whole,
with no test of any element.

**The rule the step must satisfy.** A stored matrix is used
multiplied by a coefficient. The matrix of one potential
Gaussian is multiplied by that Gaussian's coefficient in the
potential, and the error an element can carry into the
Hamiltonian is half the step times the sum of the magnitudes of
the coefficients of the matrices added there. So the step
must be small against the accuracy wanted DIVIDED BY the
largest coefficients in use, not against the accuracy wanted.
The coefficients of the fitted potential reach about 100. Those
of the Darwin correction of a scalar relativistic run are far
larger, because that correction acts at the nucleus and is
carried by the sharpest Gaussians.

### 48.3 The Measurements, and Why Nothing Coarser

The first form of this step was a plain cut: an element below
1e-10 was stored as zero and every other element was left as it
was. Its effect on file size was looked at when it was
introduced and its effect on the results was not. Three forms
were measured on 2026-12-31: the cut at 1e-10, a cut at 1e-16,
and the rounding of 48.2. Measured on the 21 serial reference runs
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

**The rounding of 48.2 against the cut at 1e-16** (runs
`cutrun_round` against `cutrun_coded`). The total energy is the
same in its eight printed decimals in every converged run but
gold, where it differs by 5e-8 hartree; gold with the cut at
1e-16 differs from gold with no cut by 3e-8, so that is the
sensitivity of that run and not a cost of the rounding. Every
run takes the same number of iterations. The stored matrices
are smaller by 19 to 28 percent, and the whole file by:

```
KNbO3 (three runs)      10 percent
quartz                  12 and 4 percent
silicon                 2 to 4 percent
gold                    1 percent
water, helium           nothing
```

The whole file gains less than the matrices because it holds
other data too. The HDF5 byte-shuffle filter was tried with and
without the rounding and made the matrices larger in four
systems of five; it is not used.

**Not shown.** That the path from the cut to the Darwin energy
is the one described in 48.2 has been inferred from the two
facts (which matrices are emptied; which energy term moves) and
not traced through the code. The three spin-polarized iron runs
of the reference set do not converge in 50 iterations and were
not used as evidence.

### 48.4 What Was Rejected

- **Storing the elements as computed.** Correct, and simplest.
  Rejected for the file size: the noise in the elements that are
  zero by symmetry would be stored at full length for no gain.
- **A cut alone at 1e-16** (zero below it, every other element
  untouched). Correct. Rejected because the rounding gives the
  same results, a smaller file, and a rule with no test in it.
- **A coarser step.** The cut at 1e-10 is the warning (48.3):
  the damage was invisible in every run but the relativistic
  ones. A coarser step would have to be measured the same way,
  on the same runs, before it is trusted.
- **A step relative to the largest element of each matrix.** It
  would follow the scale of the matrix, but the matrices of the
  sharp potential Gaussians are small as a whole and are used
  with the largest coefficients, so a relative step protects
  exactly the wrong way round unless the coefficients are known,
  and they are not known when the matrix is stored.
- **A value set in the input.** It would let a user repeat the
  mistake of 48.3 without a reason to want to.

### 48.5 Consequences

- **Results made with the cut at 1e-10** (every result before
  2026-12-31). A scalar relativistic one is not to be trusted
  until it has been repeated. Results that are not relativistic
  are unchanged at the precision the program prints.
- **The reference set** needs new baselines for its scalar
  relativistic runs. The stored files of all runs with core
  functions change; their printed results do not.
- **The force** (DESIGN 42) is made of integrals that are never
  rounded. The Hamiltonian of the cycle and the one the force is
  the derivative of then differ by at most half a step in each
  stored element, times the coefficients.
- **A system with no core function** is stored as computed,
  with no rounding, because its matrices do not pass through
  the routine that rounds. Its results are right and its file is
  larger than it need be (task F33).
