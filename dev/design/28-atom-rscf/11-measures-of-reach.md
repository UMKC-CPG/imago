### 28.11 Measures of Reach

**For every orbital,** from its probability p(r) of 28.2 on the
grid:

- its energy, and whether it is bound;
- the number of nodes of P and their radii. (Amended 2026-12-25, by
  ruling.) A node is counted only in the stretch of the orbital in
  which |P| exceeds 2e-10 of its largest value. A change of sign
  outside that stretch is recorded separately, as a crossing of the
  tail, with its radius: a `scalar` orbital with l > 0 has one, far
  out, which belongs to the equation and not to the shape of the
  orbital (PSEUDOCODE 54.20.12 item 7). Where it has been seen, in
  the uranium atom, P beyond it never exceeds 5e-12 of its largest
  value, a factor of 40 below the limit;
- the peak radius: where p is largest;
- the mean radius: the integral of r p;
- r50, r90 and r99: the radii inside which 50%, 90% and 99% of the
  electron is found;
- the root-mean-square radius;
- for `dirac` and `scalar`, the share of the probability that is
  not P^2 (the weight of the small component of DESIGN 25.4).

The definitions are those of DESIGN 26.4, so that a number here and
the number `basisQuality.py` gives for the same orbital in Gaussians
can be set side by side. One difference is stated in the record:
26.4 works with P^2 of the function in the basis file, scaled to
hold one electron, while the probability here includes the small
part. For a valence orbital the two differ by far less than the
digits reported.

`atomSCF` computes the nodes, the extrema and the 90% and 99% radii
and prints them in its log. They are kept and moved to the record.

**For the density,** taken three ways (all electrons, core only,
valence only): the radii inside which 50%, 90%, 99% and 99.9% of
that charge is found, and its mean radius. The valence radii are
the element-specific lengths that the rule for an element's smallest
exponent (TODO R35) can draw on, beside the tabulated covalent and
ionic radii.

