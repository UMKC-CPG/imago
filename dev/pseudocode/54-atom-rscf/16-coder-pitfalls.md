### 54.16 Things a coder could get wrong

1. **Point 1 is r = 0.** Every division by r starts at point 2. The
   arrays hold a defined number at point 1 so that nothing
   uninitialized is ever printed, but no equation reads it.
2. **`radialPoints2` is dr/di, not r^2** and not the distance to the
   next point.
3. **The second function is G for `schroedinger` and Q for the
   other two,** and they differ by a factor near 2c. Nothing outside
   `atomRadialEq.f90` may assume which it holds.
4. **The probability of `scalar` has a third term** and depends on
   the energy through M. For l = 0 the term is zero, so test 7
   cannot catch its omission. Test 11 is therefore extended: in a
   silicon `scalar` run the small weight of 2p lies between the
   small weights of the two 2p partners of the `dirac` run.
5. **Hartree, not Rydberg,** in `numericalPot.dat` (DESIGN 28.16
   point 2). Test 9 catches a factor of two.
6. **The division of electrons for `dirac` is by l and l + 1,** not
   by j and j + 1.
7. **`energyCeiling` is negative.** A bracket whose upper end is
   zero gives a decay rate of zero and a practical infinity at the
   edge of the grid.
8. **The inward formula is not the outward one read backwards.**
   Stepping from k to k-1 changes the sign of the step, which
   changes the sign of every f term and of w in the two equations.
9. **`elecPotIn` and `elecPotOut` must not be the same array** at
   any moment between the solve and the mixing.
10. **The names of the grid variables in the shared module are
    `aaWhatever` and `bbWhatever`** and stay so; only the comments
    change.

