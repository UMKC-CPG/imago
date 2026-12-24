### 28.9 Reaching Self-Consistency

The loop is that of `atomSCF`, restated in Hartree:

1. **Start** from a density of simple form holding the right number
   of electrons, n(r) = N (d^3 / 2) r^2 exp(-d r), with the decay
   constant d an input (`atomSCF` has 0.5 written in its source).
   Compute the electrons' potential V_H + v_xc from it.
2. **Solve every orbital that holds electrons** in the present
   input potential (28.5, 28.6).
3. **Form the density** and write the integrated charge (28.7).
4. **Compute the output potential** V_H + v_xc from that density.
5. **Measure the change:** the largest difference, over the grid,
   between the output and the input potential of the electrons, in
   Hartree. If it is below the tolerance the atom is converged.
6. **Mix:** the next input potential is the input potential plus
   the mixing factor times (output minus input). If the change of
   step 5 is larger than in the iteration before, the mixing factor
   is multiplied by 0.8, but never taken below a floor. The starting
   factor, the reduction and the floor are input; `atomSCF` reads
   the first and has 0.8 and 0.25 in its source.
7. Repeat from 2 until converged or until the iteration limit. On
   reaching the limit without convergence the program writes its
   log and its record, says so in both, and writes no potential
   file: a potential that is not converged must not reach the fit.

After convergence every orbital, including those with no electrons,
is solved once more in the final potential, the measures of 28.11
are taken, and the output is written.

*Changed from `atomSCF`:* its measure of the change divides the
difference by 1 plus the sum of two potentials. The potential of the
electrons can be negative, so that divisor can pass through zero.
The plain difference in Hartree has no such defect.

