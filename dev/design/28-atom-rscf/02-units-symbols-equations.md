### 28.2 Units, Symbols and the Three Equations

**Hartree atomic units throughout.** Lengths in Bohr, energies in
Hartree. `atomSCF` works in Rydberg and stores most potentials
multiplied by r; neither is carried over. The speed of light is
c = 1 / alpha = 137.035999..., from `fineStructure` in
`constants.f90`, as in DESIGN 25.2. An orbital energy E is measured
from the rest energy of the electron in all three equations, so a
bound orbital has a negative E in each and the three can be
compared.

**Symbols.** For an orbital, P(r) = r R(r) is the radial function
of DESIGN 25.3: P(r)^2 dr is the probability of finding the electron
between r and r + dr (for the Schroedinger equation; the other two
add a small second part, below). V(r) is the whole potential the
electron moves in (28.7). l is the orbital angular momentum, and for
the Dirac equation kappa carries l and j together as in 25.3:

    j = l + 1/2 :  kappa = -(l + 1)
    j = l - 1/2 :  kappa = +l

**`schroedinger`:**

    -(1/2) P''  +  [ l(l+1) / (2 r^2)  +  V ] P  =  E P

**`dirac`:** each orbital has a large component P and a small
component Q, and

    P' = -(kappa / r) P  +  2 c M Q
    Q' = +(kappa / r) Q  -  [ (E - V) / c ] P

    M(r) = 1 + (E - V(r)) / (2 c^2)

The probability between r and r + dr is (P^2 + Q^2) dr. The first
line, solved for Q, is Q = (P' + kappa P / r) / (2 c M); for a slow
electron M is 1 and this is the rule by which DESIGN 25.3 builds its
small-component functions, so the two programs mean the same thing
by "small component".

**`scalar`:** the Dirac equation with its dependence on the
direction of the spin averaged out. It must be the equation
`basisContract` solves under the same name (DESIGN 25.4), because
the fourth check of ARCHITECTURE 17.8 compares the two programs
orbital by orbital. 25.4 defines it for Gaussians by averaging the
matrix W over the two j values of an l with weights l and l + 1.
Carried out on the Dirac equations above, the same average gives

    P' = +(1 / r) P  +  2 c M Q
    Q' = -(1 / r) Q  +  [ l(l+1) / (2 M c r^2)  -  (E - V) / c ] P

with the same M. (The average of kappa over the two j values is -1,
and the average of kappa^2 is l(l+1) + 1; the first gives the 1 / r
terms and the second the l(l+1) term.) Eliminating Q gives one
second-order equation,

    -(1/(2M)) [ P'' - l(l+1) P / r^2 ]
        -  (V' / (4 M^2 c^2)) (P' - P / r)  +  V P  =  E P

which is the scalar-relativistic equation of Koelling and Harmon
(1977). For l = 0 it is identical to the Dirac equation with
kappa = -1, as 25.4 says it must be. The probability between r and
r + dr is

    [ P^2  +  Q^2  +  l(l+1) P^2 / (2 M c r)^2 ] dr

which is the average over the two j values of the Dirac P^2 + Q^2
and agrees with the normalization of 25.4.

*Found 2026-12-24 (28.14, results of checks 4 and 5) and ruled on
the same day.* Two statements of this subsection do not hold as the
chain needs them. The equation above is the `scalar` of 25.4 only
for l = 0; for l > 0 the two differ in the fourth order of Z/c, and
`basisContract` solves the other one (TODO R49). And the
probability above is not the one of the NIST scalar tables, which
is P^2 alone (TODO R50). **For `scalar`, 28.20 now governs:** the
equation is that of 25.4 and the probability is P^2. What is said
of `scalar` here and in 28.5 and 28.6 describes the program as it
is coded today, until the pseudocode and code follow 28.20.

**One form for all three.** Write the Schroedinger equation with
the second function G = P' - P / r:

    P' = +(1 / r) P  +  G
    G' = -(1 / r) G  +  [ l(l+1) / r^2  +  2 (V - E) ] P

Each of the three is then a pair of first-order equations

    P' = a(r) P + b(r) Q
    Q' = c(r) P + d(r) Q

with its own four coefficient functions, and one integration routine
serves all three (28.6). `schroedinger` remains a branch in its own
right, as ARCHITECTURE 17.3 requires: its coefficients do not
contain the speed of light, so nothing is lost to cancellation.

Neither relativistic form contains the derivative of the potential
when written as a pair. That matters at a point nucleus, where V'
grows as 1 / r^2.

