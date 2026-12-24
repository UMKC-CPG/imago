### 28.6 Solving for One Orbital: the Steps

1. **Bracket.** The upper end of the energy interval is just below
   zero. The lower end starts at the energy the orbital would have
   with no other electrons, -Z^2 / (2 n^2), and is lowered by
   doubling until the trial there is certainly too low. The first
   trial energy is the middle of the interval, or, from the second
   self-consistency iteration on, the orbital's energy in the
   iteration before.
2. **Halve by node count** while the outward solution at the trial
   energy has more nodes than n - l - 1 (too high) or fewer (too
   low). With exactly that many nodes the trial is close enough for
   steps 3 and 4.
3. **Integrate from both ends.** Outward from the nucleus to the
   *turning point*, the outermost radius at which
   V + l(l+1) / (2 r^2) is below E (the outermost place an electron
   of that energy and angular momentum could be found if it obeyed
   classical mechanics; amended 2026-12-23 to include the second
   term), and
   inward from *practical infinity*, a radius beyond which the
   orbital is negligible, to the same point. The inward piece is
   scaled so that P is continuous there. The second function (Q or
   G) then has a jump at the turning point unless E is an orbital
   energy.
4. **Correct the energy from the jump.** For a function that
   satisfies the equation everywhere except for a jump at r_t, the
   energy that makes the whole function stationary differs from the
   trial energy by an amount proportional to the jump:

       schroedinger:
         dE = (1/2) P(r_t) [ G_out - G_in ] / (integral of P^2)
       dirac and scalar:
         dE = c P(r_t) [ Q_out - Q_in ] / (norm)

   where "out" and "in" are the values just inside and just outside
   r_t and the norm is the integral of the probability of 28.2.
   Steps 3 and 4 repeat until dE is below the tolerance. If a
   corrected energy leaves the interval of step 2, the interval is
   halved instead.

   *The signs above were derived by Claude for this section and are
   to be confirmed when the pseudocode is written; a wrong sign
   cannot pass check 2 of 28.14, since the iteration then moves away
   from the exact energy.*
5. **Normalize** so that the integral of the probability is 1, with
   P positive next to the nucleus, the sign rule of DESIGN 25.8.

**The step-by-step integration** is by an Adams formula in the
point number i. `atomSCF` uses a pair of them: one that predicts
the next point from earlier ones, and one that corrects the
prediction using the equation at the new point. *Amended
2026-12-23:* `atomRSCF` uses the correcting formula alone. Because
each of the three equations is linear in P and its second function,
that formula can be solved exactly for the new point, as two
equations in two unknowns, and no prediction is needed. PSEUDOCODE
54.8 gives the order and the formulas.

**The first points next to the nucleus** cannot come from the
integration formula, which needs several earlier points, and are
set from the known behaviour of the solution there. With a point
nucleus V approaches -Z / r, and P varies as a power of r:

    schroedinger:   P ~ r^(l+1)
    dirac:          P ~ r^g,   g = sqrt( kappa^2 - (Z/c)^2 )
    scalar:         P ~ r^g,   g = sqrt( l(l+1) + 1 - (Z/c)^2 )

with the second function in a fixed ratio to P:

    dirac, kappa < 0:   Q / P = Z / ( c (kappa - g) )
    dirac, kappa > 0:   Q / P = (kappa + g) c / Z
    scalar:             Q / P = (g - 1) c / Z      (l > 0)
                        Q / P = -Z / ( c (1 + g) ) (l = 0)

(Each pair of forms is the same number; the one shown is the one
that does not subtract two nearly equal quantities.) The power g is
less than l + 1: this is the behaviour DESIGN 25.5 describes, which
Gaussians cannot follow and a grid can.

*Amended 2026-12-23 while the pseudocode was written.* **These
forms hold only very close to the nucleus, and for a light atom the
first grid points are not that close.** In the relativistic
equations the power g and the fixed ratio describe the solution
where r is much less than Z / (2 c^2), which is 2.7e-5 Bohr times Z.
Farther out the solution goes over to the non-relativistic shape,
r^(l+1). The second grid point of silicon is at 1e-5 Bohr, inside
that region; that of hydrogen is at 1.4e-4 Bohr, five times outside
it, and with `LIGHT_SPEED_FACTOR` at 16 it is a thousand times
outside. A power series in r about the nucleus does not bridge the
two regions: for `scalar` it converges only inside Z / (2 c^2).

So the first grid points are reached by a short integration of
their own. It begins at a radius far inside both the second grid
point and Z / (2 c^2), where the forms above are exact to one part
in a million, and it steps outward evenly in the logarithm of r, by
a method that needs no earlier points, to grid points 2 to 5. The
same procedure serves all three equations (for `schroedinger` it
begins from r^(l+1)) and every element, and it does not constrain
the grid numbers of 28.4. Inside the fifth grid point the potential
of the electrons, which is nearly constant there and thousands of
times smaller than that of the nucleus, is taken by straight-line
interpolation between grid points. `atomSCF` sets its first points
from three terms of the Schroedinger series, which has no second
region to cross.

**The first points at practical infinity** are set from the decay
of a bound orbital, P ~ exp(-q r) with q = sqrt(-2E) for
`schroedinger` and q = sqrt(-2E - E^2 / c^2) for the other two, and
the second function in the ratio the equations give for that decay.

**An orbital that is not bound.** If the outward solution at an
energy just below zero still has too few nodes, the potential holds
no such orbital. `atomSCF` meets this case by setting the energy to
-0.0001 and carrying on, which lets a search begin but hides the
fact. `atomRSCF` does this instead:

- an orbital that holds electrons and is not bound stops the program
  with a message that names the orbital and says that the atom as
  stated does not hold that electron, and that a charged shell
  (28.7) is the means provided for binding it;
- an orbital with no electrons that is not bound is written in the
  record as not bound, with no energy and no measures.

