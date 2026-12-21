## 52. The Basis-Quality Report (`basisQuality.py`)
## (DESIGN 26)

Written 2026-12-21, after the programmer read DESIGN 26 and gave its
five rulings (26.12). No code exists yet. Symbols are those of DESIGN
26: a radial function of angular momentum l is

    P(r) = r^m * G(r),   m = l + 1,   G(r) = sum_k c_k exp(-a_k r^2)

with the integral of P^2 over r equal to 1. P^2 is the radial
probability density. All radii are in Bohr, energies in Hartree.

### 52.1 Files

    src/scripts/basisQuality.py     the program (also importable, as
                                    interFit.py is, so that the tests
                                    and other tools can call it)
    src/scripts/basisQualityrc.py   its defaults (52.2)
    src/scripts/CMakeLists.txt      both names added to the lists
                                    that install interFit.py and
                                    interFitrc.py
    src/tests/test_basis_quality.py the tests (52.14)

The program imports `interFit` (for the functions named in 52.13) and
through it `org_radwavefn`. It starts no process. It reads files as
numbers and labels only, and TOML with `tomllib`.

### 52.2 Defaults (`basisQualityrc.py`)

One function, `parameters_and_defaults()`, returning a dictionary,
found as every resource file is: in the current directory if a copy
is there, else in `$IMAGO_RC`.

    lobe_weight      1.0e-6   a node counts as significant only if the
                              lobe on each side holds more than this
    reach_limit      0.9      a reach fraction above this is a finding
    bend_threshold   1.0e-3   an inflection counts only where |P| is
                              above this fraction of its largest value
    points           4000     points of the search grid (52.6)
    root_tolerance   1.0e-12  relative width at which bisection stops
    norm_tolerance   1.0e-6   a norm further than this from 1 is a
                              finding
    cancellation_limit 1.0e8  a cancellation factor above this is a
                              finding

The first three are the limits ruled "for now" (DESIGN 26.12 item 2)
and each is marked provisional in the file. The last two are added
here; they concern the health of the file and not the judgment of a
basis, and are provisional likewise.

### 52.3 Reading a Basis File (`read_basis_file`)

The one reader of this format in Python. It follows the engine's
reader (`readRadialFns`, `src/imago/atomicTypes.f90`), which defines
the format.

    function read_basis_file (path)
       split the file into words, keeping the line number of each
       cursor = 0

       expect the word NUM_ALPHA_S_P_D_F
       counts(0..3) = next 4 whole numbers        # N_s, N_p, N_d, N_f
       stop unless counts(0) >= counts(1) >= counts(2) >= counts(3)
          and counts(0) >= 1                      # the engine's rule

       expect the word ALPHAS
       alphas = every real number up to the next label
       stop unless len(alphas) == counts(0)
       stop unless every alpha > 0 and they strictly ascend

       expect NUM_CORE_RADIAL_FNS
       core_counts(1..3) = next 3 whole numbers
       functions = []
       if core_counts(3) > 0:
          expect NL_RADIAL_FUNCTIONS
          repeat core_counts(3) times:
             functions.append(read_function("core"))

       expect NUM_VALE_RADIAL_FNS
       vale_counts(1..3) = next 3 whole numbers
       if vale_counts(3) > 0:
          expect NL_RADIAL_FUNCTIONS
          repeat vale_counts(3) times:
             functions.append(read_function("valence"))

       stop if any word is left
       stop if two functions have the same (n, l)
       return {path, alphas, counts, functions}

    function read_function (role)
       (components, basis) = next 2 whole numbers
       stop unless components == 1 and basis in {1, 2, 3}
       (n, l, two_j_field, states, component) = next 5 whole numbers
       stop unless 0 <= l <= 3 and n > l and counts(l) > 0
       coefficients = next counts(l) real numbers
       # The next word must NOT be a real number: it is a whole
       #   number (the next function), a label, or the end. A real
       #   number here means the file holds more coefficients than
       #   the header gives this l (DESIGN 26.10).
       stop if the next word is a real number
       return {n, l, two_j: 0, role, basis,
               exponents: alphas(0 .. counts(l)-1), coefficients}

A *whole number* is a word of digits with an optional sign. A *real
number* is a word that is not a whole number and that `float`
accepts; a label is anything else. Every number kept is the result of
`int` or `float`, never the word. Every stop names the file, the line
and what was expected. `two_j` is set to 0, "no j": the third whole
number of the file is 2l for every function written so far and is not
used (the engine does not use it either).

The number of coefficients of a function falling short shows itself
as a whole number or a label met where a real number was expected.

### 52.4 Reading a Record (`read_record`, `functions_of_dirac_record`)

    function read_record (path)
       data = tomllib.load(path)
       stop unless data.program == "basisContract"
       stop unless data.light_speed_factor == 1      # a test result
       return data

    function attach_energies (basis, record)
       stop if record.equation == "dirac"     # no basis file exists
                                              #   for that equation
       for each function f of basis:
          s = the one solution of record with (n, l) == (f.n, f.l)
          stop if there is none
          f.energy = s.energy;  f.small_weight = s.small_weight
       stop if a solution of the record matches no function
       basis.equation = record.equation

    function functions_of_dirac_record (record)
       stop unless record.equation == "dirac"
       functions = []
       for each solution s of record, in the record's order:
          used = number of entries of s.large_coeffs up to and
                 including the last that is not zero
          stop if used == 0
          exponents = record.alphas(0 .. used-1)
          c = s.large_coeffs(0 .. used-1)
          # The large component alone holds less than one electron.
          #   Scale it to unit norm for the analysis.
          c = c / sqrt(interFit.exact_norm(exponents, s.l + 1, c))
          role  = "core" if s.role == "core" else "valence"
          basis = {"core": 1, "minimal": 1, "full": 2,
                   "extended": 3}[s.role]
          functions.append({n: s.n, l: s.l, two_j: s.two_j, role,
                            basis, exponents, coefficients: c,
                            energy: s.energy,
                            small_weight: s.small_weight})
       return {path, alphas: record.alphas, functions,
               equation: "dirac"}

A function with no record has `energy` and `small_weight` absent
(None), and every measure that needs the energy is then absent too.

### 52.5 Closed Forms

For exponent sums s = a_j + a_k and a whole power q >= 0:

    moment(q, s) = integral_0^inf r^q exp(-s r^2) dr
                 = Gamma((q+1)/2) / (2 s^((q+1)/2))

    function pair_integral (f, g, extra_power)
       # integral of P_f * P_g * r^extra_power; f and g of the same l
       q = 2 * (f.l + 1) + extra_power
       return sum over j, k of f.c_j * g.c_k
                               * moment(q, f.a_j + g.a_k)

    norm        = interFit.exact_norm(f.exponents, f.l+1, f.c)
    mean_radius = pair_integral(f, f, 1)
    rms_radius  = sqrt(pair_integral(f, f, 2))
    overlap(f, g) = pair_integral(f, g, 0)

`pair_integral(f, f, 0)` must equal `interFit.exact_norm`; a test
holds it to that (52.14).

The function and its derivatives at one radius r > 0, with
e_k = exp(-a_k r^2):

    G   = sum_k c_k e_k
    G1  = sum_k c_k (-2 a_k r) e_k                    # dG/dr
    G2  = sum_k c_k (4 a_k^2 r^2 - 2 a_k) e_k         # d2G/dr2

    P   = r^m G
    P1  = r^(m-1) * B1,   B1 = m G + r G1             # dP/dr
    P2  = r^(m-2) * B2,   B2 = m (m-1) G + 2 m r G1 + r^2 G2

For r > 0 the sign of P is that of G, the sign of dP/dr that of B1
and the sign of the curvature that of B2, so the searches below look
for sign changes of G, B1 and B2 and never divide by a power of r.
One routine, `evaluate(f, r)`, returns G, B1, B2, P, P1 for an array
of radii.

### 52.6 The Grid and the Enclosed Probability

    function make_grid (f, points)
       a_min = f.exponents[0];  a_max = f.exponents[-1]
       r_first = 1.0e-3 / sqrt(a_max)
       r_last  = sqrt(40 / a_min)
       return `points` radii evenly spaced in ln r from r_first to
              r_last, both ends included

The enclosed probability E(r), the integral of P^2 from 0 to r, is
found on the grid and not in closed form (DESIGN 26.6 allows either
and asks that the accuracy be stated). In the variable t = ln r the
integrand is g = P^2 r, and its derivative with respect to t is known
exactly:

    g  = P^2 * r
    g1 = r * (2 P P1 r + P^2)                         # dg/dt

    function enclosed_probability (f, radii)
       h = ln(radii[1] / radii[0])
       # Inside the first point P is its leading term c r^m, whose
       #   square integrates to P^2 r / (2m + 1).
       E[0] = P(radii[0])^2 * radii[0] / (2 m + 1)
       for i = 1 .. points-1:
          # The trapezoid rule with its first correction, which uses
          #   the slope at the two ends; the error is of order h^4.
          E[i] = E[i-1] + h/2 * (g[i-1] + g[i])
                        + h^2/12 * (g1[i-1] - g1[i])
       return E

`grid_norm_error = | E[last] - norm |` is reported for every function
(52.11): it is the stated accuracy of every quantity taken from E.
With 4000 points it is expected near 1e-10; the first run sets the
number that the tests require (52.14).

    function radius_enclosing (share, E, radii, norm)
       target = share * norm
       i = first index with E[i] >= target
       # E is smooth; refine inside the interval by the secant of
       #   E between its two ends, in ln r.
       return radii[i-1] * (radii[i]/radii[i-1])
                           ^ ((target - E[i-1]) / (E[i] - E[i-1]))

    function probability_between (r_low, r_high, E, radii)
       # E interpolated at each end as above; r_low = 0 gives 0 and
       #   r_high = infinity gives the norm.
       return E_at(r_high) - E_at(r_low)

### 52.7 The Measures of One Function (`analyse_function`)

    function find_roots (values, radii, f, which)
       # values: G, B1 or B2 on the grid; which names it.
       roots = []
       for i = 1 .. points-1:
          if values[i-1] == 0:  roots.append(radii[i-1]);  continue
          if values[i-1] * values[i] < 0:
             (low, high) = (radii[i-1], radii[i])
             repeat until (high - low) <= root_tolerance * high:
                mid = sqrt(low * high)
                if sign(which at mid) == sign(which at low):
                   low = mid
                else:
                   high = mid
             roots.append(sqrt(low * high))
       return roots                               # ascending

    function analyse_function (f, limits)
       radii = make_grid(f, limits.points)
       (G, B1, B2, P, P1) = evaluate(f, radii)
       norm = exact norm (52.5)
       E = enclosed_probability(f, radii)
       largest = max |P| on the grid

       # --- nodes and lobes ---
       nodes = find_roots(G, ...)
       edges = [0] + nodes + [infinity]
       lobe_weights = [probability_between(edges[i], edges[i+1])
                       / norm  for each consecutive pair]
       # A node is significant if the lobes on both sides of it hold
       #   more than the limit. Lobes below the limit are merged into
       #   their neighbour before the next node is judged, so that a
       #   run of ripples in the far tail counts as nothing.
       significant_nodes = []
       weight_inside = lobe_weights[0]
       for i, node in enumerate(nodes):
          weight_outside = sum of lobe_weights[i+1 ..]
          if weight_inside > limits.lobe_weight
                and weight_outside > limits.lobe_weight
                and lobe_weights[i+1] > limits.lobe_weight:
             significant_nodes.append(node)
             weight_inside = lobe_weights[i+1]
          else:
             weight_inside += lobe_weights[i+1]
       expected_nodes = f.n - f.l - 1

       # --- peaks: the maxima of P^2 are the zeros of dP/dr ---
       extrema = find_roots(B1, ...)
       peaks = [(r, P(r)^2) for r in extrema]
       peak_radius = r of the largest P(r)^2
       each peak also carries its height / the largest height

       # --- position and extent ---
       mean_radius, rms_radius            (52.5)
       r50, r90, r99 = radius_enclosing(0.50, 0.90, 0.99)

       # --- reach against the limit of the list (DESIGN 26.4) ---
       widest = the single function with exponents [f.exponents[0]],
                coefficient 1 scaled to unit norm, same l
       widest_mean = mean radius of widest       (closed form)
       widest_r99  = r99 of widest               (its own grid, as above)
       reach_mean = mean_radius / widest_mean
       reach_r99  = r99 / widest_r99

       # --- tail ---
       fall_at_r90 = -P1(r90) / P(r90)
       fall_at_r99 = -P1(r99) / P(r99)
       orbital_fall = sqrt(-2 * f.energy) if f.energy is known
                      and negative, else absent
       bound = (f.energy < 0) if f.energy is known, else absent

       # --- bends ---
       step = radii[1] / radii[0]          # ratio of neighbours
       inflections = []
       for r in find_roots(B2, ...):
          at_node = any significant node s with s/step <= r <= s*step
          if at_node or |P(r)| > limits.bend_threshold * largest:
             inflections.append(r)
       expected_inflections = (f.n - f.l - 1) + (1 if f.l == 0 else 2)

       # --- numerical health ---
       largest_coefficient = max |c_k|
       cancellation = interFit.cancellation_factor(
                         f.exponents, f.l + 1, f.coefficients)

       return a record of every name above, with
          grid_norm_error = | E[last] - norm |

For an orbital, each node is also a point where the curvature changes
sign, which is why `expected_inflections` counts the nodes. A sum of
Gaussians is not an exact orbital, so its curvature changes sign
close to each node and not exactly on it; and |P| is near zero there,
below any threshold. The inflection that belongs to a significant
node is therefore kept whatever the threshold says, and it is
recognized by lying within one grid step of the node. Without this
every function with nodes would show fewer inflections than expected.

Measured 2026-12-21: this paragraph describes a function that is
nearly an orbital, such as the solutions `basisContract` writes, whose
inflections do lie on their nodes. For an arbitrary sum of Gaussians
the inflection that goes with a node can lie well away from it (0.673
against a node at 0.730 Bohr for the two-Gaussian function of 52.14),
where the function is large; it is then counted by the threshold and
the rule above plays no part. Both cases give the expected count.

### 52.8 The Measures of a Basis (`analyse_basis`)

    function analyse_basis (basis, limits)
       records = [analyse_function(f, limits) for f in basis.functions]

       # --- order, within one (l, two_j) ---
       order = []
       for each (l, two_j) present, functions sorted by n:
          for each neighbouring pair (lower, upper):
             order.append({l, two_j, n_lower, n_upper,
                 mean_falls: upper.mean_radius <= lower.mean_radius,
                 peak_falls: upper.peak_radius <= lower.peak_radius})

       # --- overlaps, within one (l, two_j) ---
       overlaps = for each such group, the square table of
                  pair_integral(f, g, 0) / sqrt(norm_f * norm_g)

       # --- the list ---
       for each l with a function:
          count, smallest, largest exponent, and the smallest and
          largest ratio between neighbouring exponents

       return {records, order, overlaps, list}

### 52.9 Comparison With a Reference

**With Grasp2K orbitals, through a definition.**

    function load_grasp_reference (definition_path, kind)
       defaults = interFit.load_defaults()
       definition = interFit.load_definition(definition_path, defaults)
       definition["kind"] = kind      # "one_component" for a basis
                                      #   file, "two_component" for a
                                      #   dirac record; the kind in
                                      #   the file is not used
       (runs, items, valence_radius) = interFit.load_functions(
                                          definition)
       any_run = runs[first name in sorted order]
       return {radii: any_run["r"], weights: any_run["weights"],
               sign_threshold: definition["sign_threshold"],
               items: {item["label"]: item for item in items}}

    function reference_label (f)
       base = org_radwavefn.format_label(f.n, f.l)       # "3p"
       # In the two-component kind the reader names j = l - 1/2 with
       #   a trailing "-" and j = l + 1/2 with nothing.
       if f.two_j != 0 and f.two_j == 2 * f.l - 1:
          return base + "-"
       return base

    function compare_with_grasp (f, record_of_f, reference)
       item = reference.items.get(reference_label(f))
       if item is None:  return {"reference": "none"}
       r = reference.radii;  w = reference.weights
       basis_P = interFit.evaluate_fit(r, f.exponents, f.l + 1,
                                       f.coefficients)
       result = {run: item["run"], class: item["class"],
                 compressed: item["compressed"]}
       result.update(compare_on_grid(basis_P, item["original"], r, w,
                                     record_of_f, reference))
       if item["compressed"]:
          against_target = compare_on_grid(basis_P, item["target"], ...)
          result.overlap_target  = against_target.overlap
          result.distance_target = against_target.distance
       return result

    function compare_on_grid (basis_P, ref_P, r, w, record_of_f,
                              reference)
       overlap = sum(w * basis_P * ref_P)
       if overlap < 0:  ref_P = -ref_P;  overlap = -overlap
       difference = basis_P - ref_P
       distance = sqrt(sum(w * difference^2))

       # where the difference lies
       running = running_total(w, difference^2)      # see below
       (d10, d50, d90) = the radii at which running first reaches
          0.1, 0.5, 0.9 of its last value, interpolated linearly in r
          between grid points; absent if the last value is 0

       # the reference's own measures, on its grid
       ref_norm   = sum(w * ref_P^2)
       ref_mean   = sum(w * ref_P^2 * r) / ref_norm
       ref_nodes_count = interFit.sign_changes(ref_P,
                                               reference.sign_threshold)
       ref_nodes  = positions of those sign changes: for each pair of
          consecutive points ABOVE the threshold whose signs differ,
          the zero of the straight line through the two
       i_max      = index of the largest ref_P^2
       ref_peak   = the top of the parabola through the three points
          (r, ref_P^2) at i_max-1, i_max, i_max+1; r[i_max] itself if
          i_max is at either end
       enclosed   = running_total(w, ref_P^2)
       ref_r99    = radius at which enclosed first reaches
          0.99 * ref_norm, interpolated linearly in r

       # how much of the reference lies beyond the basis function
       outside_share = 1 - (enclosed interpolated linearly at
                            record_of_f.r99) / ref_norm

       return {overlap, distance, d10, d50, d90, ref_mean, ref_peak,
               ref_r99, ref_nodes_count, ref_nodes, outside_share,
               mean_difference: record_of_f.mean_radius - ref_mean,
               peak_difference: record_of_f.peak_radius - ref_peak,
               r99_difference:  record_of_f.r99 - ref_r99,
               nodes_difference: len(record_of_f.significant_nodes)
                                 - ref_nodes_count}

    function running_total (w, values)
       # The integral from the first grid point to each point.  The
       #   weights w are those of the trapezoid rule with the two end
       #   points already halved (org_radwavefn.grid_weights), so the
       #   whole contribution of point k is c[k] = w[k] * values[k]
       #   with c[first] and c[last] doubled.
       total[0] = 0
       total[i] = total[i-1] + (c[i-1] + c[i]) / 2
       return total            # total[last] equals sum(w * values)

A plain cumulative sum of `w * values` is NOT this: it credits the
whole of a point's weight at the point, where half of it belongs to
the interval beyond, and so reaches any given share half a grid step
too soon. On a Grasp2K grid, whose neighbouring radii differ by 5%,
that placed the 99% radius of a function compared with itself 2.4% too
far in (found by the first run of the tests, 2026-12-21, and corrected
here before the code). With the running total above, what remains is
the straight line drawn across one grid interval: the same radius is
0.5% too far out, about 0.01 Bohr. That is the accuracy of `ref_r99`,
`r99_difference`, `d10`, `d50` and `d90` on a Grasp2K grid, and it is
small beside the differences those entries exist to show.

**With another basis file.** Both functions are sums of Gaussians, so
nothing is put on a grid that a closed form can give.

    function compare_with_basis (f, record_of_f, other, other_records)
       g = the function of `other` with the same (n, l, two_j)
       if there is none:  return {"reference": "none"}
       stop if g.l != f.l
       overlap = pair_integral(f, g, 0) / sqrt(norm_f * norm_g)
       sign = -1 if overlap < 0 else 1;  overlap = |overlap|
       distance = sqrt(max(0, 2 - 2 * overlap))
       # where the difference lies: on the wider of the two grids of
       #   52.6 (the smaller r_first, the larger r_last), the running
       #   integral of (P_f - sign * P_g)^2 by the rule of 52.6, whose
       #   slope term is again exact
       (d10, d50, d90) as above
       outside_share = 1 - E_g(record_of_f.r99) / norm_g
       the remaining entries are the differences between record_of_f
       and the record of g from analyse_function
       return them under the same names as compare_on_grid

### 52.10 Findings

One list, each entry a kind, the function or pair it concerns, the
value and the limit. In this order:

    for each function:
       norm:        |norm - 1| > norm_tolerance
       nodes:       len(significant_nodes) != expected_nodes
       unbound:     role is valence, energy known, energy >= 0
       reach:       reach_mean > reach_limit or reach_r99 > reach_limit
       bends:       len(inflections) > expected_inflections
       cancellation: cancellation > cancellation_limit
    for each entry of order:
       order:       mean_falls or peak_falls

Fewer inflections than expected is not a finding: the expected number
assumes a bound orbital with an outer turning point inside the grid,
and a function with none is already reported as unbound or as
pressed against its list. The comparison of 52.9 yields no findings
(DESIGN 26.7).

Each finding has one sentence, built from a fixed pattern for its
kind, for example:

    "5s lies inside 4s: mean radius 2.511 against 3.460 Bohr."
    "4s has positive energy (+0.1958 Hartree): not an orbital of the
     neutral atom."
    "3d reaches 0.93 of the widest Gaussian its list allows (limit
     0.90)."
    "4p has 6 inflections where 5 are expected; the extra ones are
     among r = 0.412, 0.981, ... Bohr."

### 52.11 What Is Written

All three files are opened so that an existing file is never
replaced (exclusive creation); the program stops, naming the file,
if one exists. `NAME` is `basisQuality` unless `--name` gives
another (checked with the fitter's `checked_name`).

**`NAME.toml`**, written with `interFit.toml_value` and `toml_pairs`
so that numbers and text are formed one way in both programs:

    program = "basisQuality"
    basis = <path as given>          record = <path, or absent>
    equation = <from the record, or absent>
    reference_kind = "none" | "definition" | "basis"
    reference = <path, or absent>
    [limits]            every entry of 52.2 as used
    [list.s] ...        count, smallest, largest, ratio_min, ratio_max
    [[function]]        one for each function, in the order read:
       n, l, two_j, role, basis, energy, small_weight, bound,
       norm, grid_norm_error,
       nodes, lobe_weights, significant_nodes, expected_nodes,
       peak_radius, peaks (radius and relative height as two lists),
       mean_radius, rms_radius, r50, r90, r99,
       widest_mean, widest_r99, reach_mean, reach_r99,
       fall_at_r90, fall_at_r99, orbital_fall,
       inflections, expected_inflections,
       largest_coefficient, cancellation
       [function.reference]     every entry of 52.9, if compared
    [[order]]           one for each neighbouring pair
    [[overlaps]]        l, two_j, labels, and the table as a list of
                        rows
    [[finding]]         kind, function (or pair), value, limit, text

An absent value is left out, as `toml_pairs` does.

**`NAME.txt`**, also printed to the screen. Fixed columns:

    fn   basis  energy    nodes  peak    mean    r99    reach  bends
                          f/e                                  f/e
    1s   core   -65.1498  0/0    0.070   0.112   0.33   0.03   1/1
    ...

("f/e" is found over expected; reach is `reach_mean`; a `dirac`
record adds "-" to the label of j = l - 1/2.) Then the order table,
one line a pair with the two mean radii and the two peak radii; then,
if compared, one line a function with run, overlap, distance, d50,
the differences in peak, mean and r99, and the outside share; then
the findings, one sentence each, or the line "No findings." The first
lines of the file name every file that was read and state the limits.

**`NAME.plot`**, with `--plot`: a header line of column names, then
one row for each point of a single grid (the widest of the functions'
grids of 52.6): r, then P of every function, each with the sign that
makes its first peak positive. With a Grasp2K reference a second
file, `NAME.reference.plot`, holds the reference's grid and, for each
compared function, the basis function and the reference on that
grid. Two files because the two grids differ, and interpolating a
Grasp2K orbital onto another grid to save a file would put this
program's interpolation into a picture meant to show the orbital.

### 52.12 The Program

    function main (argv)
       args = parse the command line (below)
       defaults = load_defaults()      # basisQualityrc, as 52.2
       limits = defaults overridden by the options given

       if the first word of args.BASIS's file is NUM_ALPHA_S_P_D_F:
          basis = read_basis_file(args.BASIS)
          record_path = args.record, or "basisContract.toml" in the
                        directory of BASIS if that file exists
          if record_path:  attach_energies(basis, read_record(...))
          kind = "one_component"
       else:
          stop if args.record was given
          basis = functions_of_dirac_record(read_record(args.BASIS))
          kind = "two_component"

       analysis = analyse_basis(basis, limits)

       if args.definition:
          reference = load_grasp_reference(args.definition, kind)
          comparisons = compare_with_grasp for each function
          also list the labels of the definition that no function
          of the basis matched ("absent from the basis")
       elif args.other_basis:
          stop if kind == "two_component"     # no such file exists
          other = read_basis_file(args.other_basis)
          other_records = analyse_basis(other, limits).records
          comparisons = compare_with_basis for each function

       findings = 52.10
       write the files of 52.11 and print the table
       return 0

    command line:
       BASIS                     a basis file, or a basisContract.toml
                                 of a dirac run
       --record FILE             the basisContract.toml of a basis file
       --definition FILE         fitter definition naming the Grasp2K
                                 runs to compare with
       --other-basis FILE        a second basis file to compare with
          (--definition and --other-basis exclude each other)
       --name NAME               stem of the output files
       --plot                    also write the plot file(s)
       --points N                points of the search grid
       --lobe-weight X  --reach-limit X  --bend-threshold X

Every help text states its default, taken from the resource file,
and names no section of these documents. The return code is 0 when
the report was made, whatever it found, and not 0 when it could not
be made. `record_command()` is called from the `__main__` block, not
from `main`.

Every refusal raises `ValueError` with a message naming the file and
what was wrong, as the fitter's do; the `__main__` block turns one
into a message on standard error and a return code of 1.

### 52.13 Seam Inventory

DESIGN 26.10 is the inventory. What the pseudocode adds to it is the
exact form of each call, each checked against the source on
2026-12-21:

    call                                   in             returns
    load_defaults()                        interFit.py    dict; exits
                                           if $IMAGO_RC is not set
    load_definition(path, defaults)        interFit.py    definition,
                                           every value rebuilt
    load_functions(definition)             interFit.py    (runs,
                                           items, valence_radius)
    exact_norm(exponents, power, coeffs)   interFit.py    float
    evaluate_fit(radii, exponents, power,
                 coeffs)                   interFit.py    array
    sign_changes(function, threshold)      interFit.py    int
    cancellation_factor(exponents, power,
                        coeffs)            interFit.py    float
    toml_value, toml_pairs, checked_name   interFit.py
    format_label(n, l)                     org_radwavefn  "3p"

- `power` is l + 1 in every call: the fitter's functions are P, as
  this report's are.
- `load_functions` reads the key `kind` of the definition at one
  place (the call of `org_radwavefn.entries`) and tests it against
  "four_component" at another; setting it after `load_definition`
  has validated the rest is therefore safe, and the two values the
  report sets are members of `org_radwavefn.KINDS`.
- An item's `label` is "3p" in the one-component kind and "3p-" or
  "3p" in the two-component kind (`org_radwavefn.entries`).
- An item's `original` is of unit norm on the grid in both kinds; the
  report still divides by the grid norm (52.9) so that it does not
  depend on that.
- After `load_functions` every run has been extended to one grid, so
  `r` and `weights` of any run serve.
- The basis file's coefficients give R = r^l G with the integral of
  R^2 r^2 equal to 1 (`write_wf`, `printWaveFns`, `writeWaveFnFile`),
  so P = r^(l+1) G has unit norm with the coefficients as read.

`src/tests/test_basis_contract.py` has a private reader of the basis
file, written before this one. When this program exists that test is
changed to call `read_basis_file`, in the same edit.

### 52.14 Tests (`src/tests/test_basis_quality.py`)

Unit tests; no compiled program is needed. They build their own
functions and files in `tmp_path`.

- **A single Gaussian**, each l in 0..3 and two exponents: no node;
  peak radius sqrt((l+1)/(2a)); mean radius
  Gamma(l+2) / (Gamma(l+3/2) sqrt(2a)); one inflection for l = 0 and
  two otherwise, at the roots of P'' written out in the test; reach
  fractions exactly 1; r50, r90, r99 against the same quantity
  integrated in the test by an independent rule (a plain fine sum in
  r); `grid_norm_error` below a limit set from the first run.
  SET 2026-12-21: `grid_norm_error` below 1e-11 (the first run gave
  2e-13 for every function of silicon, far better than the 1e-10
  expected in 52.6). The enclosing radii agree with the plain sum to
  2e-5 of their value (largest departure seen 6e-6): that is the
  accuracy of the straight line 52.6 draws, in ln r, across one
  interval of the search grid. Radii found by a search (nodes, peaks,
  inflections) agree with their formulas to 1e-9.
- **`pair_integral(f, f, 0)` equals `interFit.exact_norm`** to 1e-14.
- **A difference of two Gaussians of l = 0**,
  r (exp(-a r^2) - b exp(-c r^2)): one node at
  sqrt(ln(b) / (c - a)) for b > 1 and c > a; lobe weights sum to 1.
- **A node in the far tail**: a function with a second node placed
  where the outer lobe holds 1e-9 is reported with two nodes, one
  significant.
- **A planted bend**: a smooth function plus a small narrow bump
  away from its nodes has exactly two more inflections than without
  it, both within the width of the bump, and the finding appears.
- **Order**: two functions made so that the higher n lies inside give
  the finding; exchanged, none.
- **The reader**: a file written by `interFit.write_wf` and a file
  written in `contract`'s layout (the test writes both) read back to
  the numbers they were written from; each refusal of 52.3 (a count
  that does not descend, exponents not ascending, a function with one
  coefficient too many, one too few, two components, words left
  over, a repeated (n, l)) raises with a message naming the line.
- **A record**: energies attach by (n, l); a record with a factor on
  the speed of light, and a `dirac` record given for a basis file,
  are refused; a `dirac` record alone gives two functions for each
  l > 0, of unit norm.
- **Comparison with itself**: a function placed on a Grasp2K-like
  grid as its own reference (the test builds the `reference`
  dictionary of 52.9 directly, with the grid law of a real run) gives
  overlap 1, distance 0 and an outside share of 0.01, each within the
  accuracy of that grid; a shifted copy gives the expected signs of
  the differences. `compare_with_basis` of a basis with itself gives
  overlap 1, distance 0 and outside share 0.01.
- **The output**: `NAME.toml` reads back with `tomllib` and holds
  every key of 52.11; a second run with the same name is refused;
  `main` returns 0 with findings present.

Made by hand, as the first use and not as a test: the report of
`jobs/claude/basis_contract/r2_si_schroedinger/waveFn.dat` must show
the mean radii of DESIGN 26.1 to the digits given there and the three
order findings (5s, 5p, 4d).

### 52.15 Pitfalls

- The peaks of P^2 are the zeros of dP/dr; the zeros of P are its
  minima. Search B1, not the derivative of P^2, or every node is
  returned as an extremum.
- A node is an inflection. Count it as one (52.7), or every function
  with nodes shows a deficit.
- `exponents` of a function are the FIRST N_l of the file, not all of
  them; `a_min` and `a_max` of its grid are its own.
- The grid weights of a Grasp2K run are for integrals over r of
  functions on that grid. Do not use them with the report's own
  logarithmic grid, which integrates in ln r (52.6).
- Normalize overlaps by the two norms. A file's coefficients are
  rounded to eight digits, so a norm is 1 only to about 1e-8.
- The sign of a Grasp2K orbital and of a basis function are fixed by
  different rules. Align by the sign of the overlap, never by the
  sign at a chosen point.
- Do not call `interFit.main` or `run_fit`; importing the module is
  all that is needed.
