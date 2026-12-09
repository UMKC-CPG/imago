## 45. From Grasp2K Orbitals to a Gaussian Basis
## (DESIGN 19; ARCHITECTURE 16, 13; VISION Principle 17)

### 45.1 What this codes

The parser and the fitter of DESIGN 19: the library
`src/scripts/org_radwavefn.py`, the program
`src/scripts/interFit.py`, the resource file
`src/scripts/interFitrc.py`, and their tests. Both scripts are
rewritten; 45.13 says what is carried over from the present
ones. The seam inventory is DESIGN 19.13 and is not repeated.
Nothing here was modelled on another PSEUDOCODE section.

Two facts of the seam were confirmed on finished runs before
this was written (Si `q1_4s`, Fe `q0_ground`, Cs `q0_ground`):
the radii in `rwfn.out` follow the grid law of the record to
3e-14, and the trapezoid weights of 45.4 give the integral of
P^2 + Q^2 as 1 to 3e-13 for every orbital.

Names below are the ones the code uses. An *orbital label* is
non-relativistic text (`3p`). A *kappa* is Grasp2K's signed
quantum number: -1 for s, and for l > 0 the value l for
j = l - 1/2 and -(l + 1) for j = l + 1/2.

### 45.2 Constants and the resource file

In the library:

```
ORBITAL_LETTERS = "spdf"             # l = position in the text
BASIS_NAMES = [MB, FB, EB]           # basis numbers 1, 2, 3
KINDS = { one_component, two_component, four_component }
GRID_LAW_LIMIT = 1.0e-8              # 45.4; a guard on reading,
                                     #   not a choice of physics
NAME_PATTERN = letters, digits, "_", "-", "."   one or more
```

In the fitter:

```
COMPRESSION_METHODS = { "none":   compress_none,
                        "cutoff": compress_cutoff }     # 45.6
REFERENCES = { valence_radius, bohr }
APPLIES_TO = { valence, added, none }
SERIES = { geometric, widening, explicit }
CLASSES = [ core, valence, added ]
VALUES_PER_LINE = 4                  # fixed by makeinput.py
```

`interFitrc.parameters_and_defaults()` returns one dictionary
with the provisional values of DESIGN 19.15 item 4, each marked
provisional in a comment:

```
kind, runs ("."), reference_run ("q0_ground"),
compression = {method, reference, multiple, power, applies_to},
exponents = {series, smallest, largest [low, high],
             terms [low, high], largest_trials,
             growth [low, high], growth_trials},
tolerance = {core: {fit_error, energy_error},
             valence: {...}, added: {...}},
rcond (none = numpy's default), norm_limit, sign_threshold
```

### 45.3 Reading the files of a run (library)

```
read_rwfn(path) -> dict keyed by (n, kappa) of
                   {energy, p, q, r}:
  lines = the lines of the file
  the first line must be "G92RWF" after stripping; else stop
  position = 1
  while position < number of lines:
    fields = lines[position].split()
    if no fields: position += 1; continue
    exactly four fields are required; else stop naming the line
    n = to_int(fields[0]); kappa = to_int(fields[1])
    energy = to_real(fields[2]); points = to_int(fields[3])
    points must be > 1
    the file must hold 1 + 3*points further lines; else stop
    skip one line                       # one number, not used
    p = to_real of the next `points` lines
    q = to_real of the next `points` lines
    r = to_real of the next `points` lines
    (n, kappa) must not be present already; else stop
    store; position moves past the block
  at least one orbital is required
  return the dict

to_real(text): one field only; replace "D" or "d" by "E";
  float(); a failure stops, naming the file and the line
to_int(text): int(); the same on failure
```

No point is dropped. `to_real` and `to_int` are the whole of
what the reader accepts (ARCHITECTURE 13: the file is data).

```
read_run(run_dir, norm_limit) -> run:
  record = tomllib of run_dir/record.toml
  orbitals = read_rwfn(run_dir/rwfn.out)
  rnt, h, hp = record.recipe.grid
  r = the longest r among the orbitals
  check_grid_law(r, rnt, h, hp)
  for each orbital:
    its r must equal the beginning of the longest r exactly
    p, q = filled with zeros to the length of r
  weights = grid_weights(r, rnt, h, hp)
  occupations = occupations_by_kappa(record.recipe.core,
                                     record.recipe.occupation)
  every key of occupations must be among the orbitals; else stop
  for each orbital:
    norm = sum(weights * (p^2 + q^2))
    |norm - 1| > norm_limit: stop, naming the orbital
  return {dir, record, r, weights, rnt, h, hp, orbitals,
          occupations,
          converged = record.result.converged,
          target = record.recipe.target or none}

check_grid_law(r, rnt, h, hp):
  t = [0, h, 2h, ...] of the length of r
  law = ln(r / rnt + 1) + hp * r
  max |law - t| > GRID_LAW_LIMIT: stop -- "the radii of <file>
    do not follow the grid its record states"

grid_weights(r, rnt, h, hp) -> array:
  slope = (r + rnt) / (1 + hp * (r + rnt))       # dr/dt
  w = h * slope;  w[first] *= 0.5;  w[last] *= 0.5
  return w

occupations_by_kappa(core_text, occupation_text)
      -> dict (n, kappa) -> electrons:
  for each label in core_text.split(): electrons = 2(2l + 1)
  for each "nl(q)" in occupation_text.split(): electrons = q
  a label present twice: stop
  for each (n, l, electrons):
    l == 0:  (n, -1) gets all
    l > 0:   (n, l)      gets electrons * 2l / (4l + 2)
             (n, -l - 1) gets electrons * (2l + 2) / (4l + 2)
```

`parse_label(text) -> (n, l)` accepts digits followed by one of
`ORBITAL_LETTERS` and nothing else, and requires n > l.

```
read_basis_lists(element, filename = none)
      -> {core: [labels], basis: {label: 1, 2 or 3}}:
  filename none means $IMAGO_DIR/share/isotopes.dat
  find the line "ATOM_SYM: <element>"; absent: stop
  from there, the line after the next line "CORE" is the core
  list (it may be empty); the three lines after the next line
  "VALE" are the lists for MB, FB, EB
  every label passes parse_label
  basis[label] = the number of the first list that holds it
  a label of the core list that is also in a VALE list: stop
```

The reader finds its lines by their words, not by a count of
lines, and stops searching at the next `ATOM_SYM:`.

### 45.4 The radial functions of each kind (library)

```
mean_radius(run, function) = sum(run.weights * function^2 * run.r)

one_component(run, n, l) -> function:
  l == 0:  p = run.orbitals[(n, -1)].p
  l > 0:   lower = orbitals[(n, l)].p
           upper = orbitals[(n, -l - 1)].p
           if sum(weights * lower * upper) < 0: upper = -upper
           p = (l * lower + (l + 1) * upper) / (2l + 1)
  a missing orbital stops, naming the run and the label
  p = p / sqrt(sum(weights * p^2))
  return positive_first(p)

positive_first(p): let i be the first index where
  |p| > 1e-6 * max|p|; return -p if p[i] < 0, else p

entries(run, n, l, kind) -> list of {label, power, function}:
  one_component:  [ {"<n><letter>", l + 1, one_component(...)} ]
  two_component:  for each kappa of l that the run holds:
                    p rescaled to unit norm, positive_first;
                    label "<n><letter>-" for j = l - 1/2 and
                    "<n><letter>" for j = l + 1/2; power l + 1
  four_component: for each kappa: p and q as read (the integral
                    of p^2 + q^2 stays 1; the sign of both
                    follows positive_first of p); the entry of q
                    has power l' + 1, where l' = l - 1 for
                    kappa > 0 and l + 1 for kappa < 0, and the
                    label of p with ":small" added

radial_density(run) -> array:
  sum over (n, kappa) in run.occupations of
      electrons * (p^2 + q^2)
```

### 45.5 The definition (fitter)

```
definition = record of:
  name, element, kind, runs, reference_run,
  compression = {method, reference, multiple, power, applies_to}
  exponents = {series, smallest, largest, terms, largest_trials}
           or the same with series: widening, growth,
              growth_trials
           or {series: explicit, values, terms_by_l}
  tolerance = {class: {fit_error or none, energy_error or none}}
  rcond, norm_limit, sign_threshold
  orbitals = list of {label, run, role, basis,
                      compression (table or none),
                      accept_unconverged (false)}

load_definition(path, defaults) -> definition:
  data = tomllib of the file
  a key that is not a field above, at any depth: stop naming it
  every field absent from data is taken from defaults
  return validate(definition)

rule_definition(element, basis_name, charge, defaults, lists)
      -> definition:
  lists = read_basis_lists(element)
  wanted = number of basis_name in BASIS_NAMES
  for each label of lists.core, then each label of lists.basis
      whose number <= wanted, sorted by (l, n):
    role = "core" if in lists.core else "valence"
    basis = 1 for a core label, else lists.basis[label]
    run = defaults.reference_run if the label is occupied
          there (below), else "q<charge>_<label>"
  name = the one given, if one was given (else left out, so
         that validate supplies it)
  all else from defaults
  return validate(definition)
```

*Occupied there* is read from the record of the reference run:
the label is in its `core` text or has electrons in its
`occupation` text. The reference run is therefore read while
the definition is built, and its absence stops the program with
the path that was looked for.

```
apply_options(definition, args) -> definition:
  each option of DESIGN 19.12 that was given replaces its field;
  --largest and --terms with one value give a number, with two
  a pair [low, high]
  return validate(definition)

validate(definition) -> definition, rebuilt field by field:
  element is a symbol ElementData knows
  name = the one given, which must match NAME_PATTERN; if none
         was given (absent from the definition and absent or
         nothing in the defaults), ElementData's own lower-case
         symbol of the element (DESIGN 19.3)
  kind in KINDS; method in COMPRESSION_METHODS;
  reference in REFERENCES; applies_to in APPLIES_TO
  multiple > 0; power > 0; smallest > 0
  geometric: largest a number or an ascending pair, all above
    smallest; terms an integer >= 2 or an ascending pair;
    largest_trials >= 1
  widening: as geometric, and growth a number >= 1 or an
    ascending pair with the lower >= 1; growth_trials >= 1.
    A geometric series keeps no growth field.
  explicit: values strictly ascending, all > 0; terms_by_l four
    integers, non-increasing, the first equal to len(values);
    a search is not possible and tolerance still applies
  each tolerance limit is none or > 0
  each orbital: label passes parse_label; run and reference_run
    match NAME_PATTERN; role in {core, valence}; basis in
    {1, 2, 3}; a core orbital has basis 1; no label twice;
    its own compression table, if any, validated as above
  at least one orbital
  numbers are rebuilt with float() or int(), texts with str()
```

`write_definition(definition, path)` writes every field as TOML
through the small writer of 45.11. The file it writes is
accepted by `load_definition` and yields the same definition.

### 45.6 Loading the functions and compressing them (fitter)

```
load_functions(definition) -> (runs, items, reference_length):
  runs = {}                              # by run name
  for each run name used by an orbital, and reference_run:
    run_dir = definition.runs / element / run name
    runs[name] = read_run(run_dir, norm_limit)
  the rnt, h, hp of every run must be equal; else stop naming
    two runs that differ
  grid = the longest r among the runs; every run's functions
    are filled with zeros to it and its weights recomputed
  items = []
  for each orbital of the definition:
    run = runs[orbital.run]
    if not run.converged and not orbital.accept_unconverged:
      stop -- "<run> did not converge; an orbital from it is
              used only if its entry says accept_unconverged"
    (n, l) = parse_label(orbital.label)
    class = "core" if role is core
            else "added" if run.target == orbital.label
            else "valence"
    for each entry of entries(run, n, l, definition.kind):
      items.append({orbital, class, l, entry.label, entry.power,
                    original = entry.function, run})
  candidates = items with class "valence" whose run is the
               reference run
  valence_radius = max(mean_radius(item.original))
                   over candidates, large components only
  no candidate and a "valence_radius" reference is in use: stop
  for each item:
    rule = item.orbital.compression or definition.compression
    compressed = (class != core) and
                 (rule.applies_to == valence or
                  (rule.applies_to == added and class == added))
    if compressed and rule.method != "none":
      length = valence_radius if rule.reference ==
               "valence_radius" else 1.0
      item.target = COMPRESSION_METHODS[rule.method](
                        grid, weights, item.original,
                        rule, length)
      item.compressed = true
    else:
      item.target = item.original;  item.compressed = false
  return (runs, items, valence_radius)

compress_none(grid, weights, function, rule, length):
  return function

compress_cutoff(grid, weights, function, rule, length):
  r_cut = rule.multiple * length
  changed = function * exp(-(grid / r_cut)^rule.power)
  return changed / sqrt(sum(weights * changed^2))
```

A four-component small function is compressed by the same
factor as its large partner and the pair is rescaled together;
that case is coded when the kind first has a use.

### 45.7 The exponents and the fit (fitter)

```
rounded(x) = float(fortran_e(x))        # the digits of the file

geometric_series(smallest, largest, count) -> list:
  [ rounded(smallest * (largest / smallest)^(k / (count - 1)))
    for k in 0 .. count - 1 ]

widening_series(smallest, largest, count, growth) -> list:
  # count - 1 steps in ln(exponent), growing linearly from
  #   d to growth * d
  count == 2: return [rounded(smallest), rounded(largest)]
  weights = [1 + (growth - 1) * k / (count - 2)
             for k in 0 .. count - 2]
  d = ln(largest / smallest) / sum(weights)
  logs = ln(smallest) + running sum of d * weights, from 0
  return [rounded(exp(x)) for x in logs]
  # the first and last are set to rounded(smallest) and
  #   rounded(largest) exactly

fit_group(grid, weights, exponents, power, targets, rcond)
      -> coefficients, one row per target; condition number:
  # `exponents` is the beginning of the list that this l uses
  root = sqrt(weights)
  matrix[i, k] = root[i] * grid[i]^power
                 * exp(-exponents[k] * grid[i]^2)
  lengths = norm of each column;  matrix = matrix / lengths
  right = root[:, none] * targets as columns
  solution, singular values = numpy.linalg.lstsq(matrix, right,
                                                 rcond)
  coefficients = (solution / lengths[:, none]) as rows
  for each row c:
    norm = exact_norm(exponents, power, c)
    if norm is not finite or norm <= 0:
      c = all not-a-number          # see below
    else:
      c = c / sqrt(norm)
      c = [rounded(x) for x in c]
  condition = largest / smallest singular value
  return coefficients, condition
  # A norm that is not positive means the exponents are so nearly
  #   dependent that the coefficients are huge and cancel, and
  #   the sum for the norm has lost every digit. Such a fit is
  #   unusable. Not-a-number coefficients make every measure
  #   not-a-number, which `judge` counts as failing, so the trial
  #   fails and the search goes on to the next one.

exact_norm(exponents, power, c):
  # integral of ( r^power sum c_k exp(-a_k r^2) )^2 dr
  pair[j, k] = gamma(power + 1/2)
               / (2 * (exponents[j] + exponents[k])^(power + 1/2))
  return c . pair . c

evaluate_fit(grid, exponents, power, c) -> function on the grid:
  grid^power * sum_k c[k] * exp(-exponents[k] * grid^2)
```

All targets of one power that use the same count of exponents
are solved in one call. The first grid point is r = 0, where
every function and every column is zero; it stays in the sums.

### 45.8 The measures (fitter)

```
sign_changes(function, threshold) -> int:
  kept = values with |value| > threshold * max|function|
  count of neighbours in kept with different sign

derivative(function, run grid) -> dP/dr on the grid:
  dP/dt by the five-point central formula with spacing h,
  with one-sided five-point formulas at the two points next to
  each end;  dP/dr = (dP/dt) / slope,  slope as in grid_weights

potential(run, atomic_number) -> V on the grid:
  n = radial_density(run)
  inner[i] = integral of n from 0 to r_i     (running_integral)
  outer[i] = integral of n / r from r_i out  (the whole
             running_integral minus its value at i; the
             integrand at r = 0 is 0)
  hartree = inner / r + outer;  at r = 0: outer[0]
  exchange = -(3 n / (4 pi^2 r^2))^(1/3); at r = 0 the value
             of the next point
  nuclear = -atomic_number / r;  at r = 0: 0 (see below)
  return nuclear + hartree + exchange

running_integral(values, run grid) -> integral from 0 to each
                                      point:
  g = values * slope                     # the integrand in t
  each interval [t_i, t_i+1] contributes
      (h / 24) (-g[i-1] + 13 g[i] + 13 g[i+1] - g[i+2]),
  the first and the last
      (h / 24) (9 g[0] + 19 g[1] - 5 g[2] + g[3])  and its mirror
  return the running sum, starting at 0

energy(function, l, V, run grid) -> (total, kinetic):
  slope_part = 0.5 * derivative(function)^2
  centrifugal = l (l + 1) * function^2 / (2 r^2);  0 at r = 0
  kinetic = sum(weights * (slope_part + centrifugal))
  total = kinetic + sum(weights * V * function^2)
  return (total, kinetic)
```

The running integral is not a running trapezoid sum. The
trapezoid rule owes its accuracy in 45.3 to integrands that
vanish at both ends; a running integral stops where the
integrand is large, and there the trapezoid rule is good only to
about one part in 10^4 on this grid. The interval rule above is
exact for cubics. Measured when the code was written, with h =
0.05: the kinetic energy of a hydrogen-like function is right to
about one part in 10^6, and the potential of one hydrogen
electron to 10^-6 Hartree.

At r = 0 every P is zero and P^2 / r and P^2 / r^2 tend to zero
for the powers that occur, so each term of the integrand is set
to zero there and no division by zero is made. One potential is
built per run and kept. The `l` passed to `energy` is the power
minus one.

```
measure(item, fitted, V of item.run, definition) -> record:
  fit_error = sqrt(sum(weights * (fitted - item.target)^2))
  signs_target = sign_changes(item.target, sign_threshold)
  signs_fitted = sign_changes(fitted, sign_threshold)
  radius_original, radius_target, radius_fitted
  e_original, e_target, e_fitted = energy(...) of the three
  compression_cost = e_target - e_original      (total, kinetic)
  energy_error = e_fitted - e_target            (total, kinetic)
  grid_norm = sum(weights * fitted^2)
  largest_coefficient = max |c|
  cancellation = cancellation_factor(exponents, item.power, c)

cancellation_factor(exponents, power, coefficients) -> number:
  # DESIGN 19.9 measure 7. Decimal arithmetic of 50 digits; the
  #   exponents and coefficients are taken as their rounded
  #   values (the numbers of the file), converted exactly.
  total = 0; total_of_magnitudes = 0
  for each pair (j, k), both orders, j == k included:
    s    = a_j + a_k
    term = c_j * c_k / ( s^power * sqrt(s) )
    total += term; total_of_magnitudes += |term|
  if total == 0: return infinity
  return total_of_magnitudes / |total|      (as a float)
```

The constant Gamma(p + 1/2) / 2 is common to every term and is
left out. `power` is a whole number (l + 1), so the half-integer
power of s is a whole power times a square root, both of which
decimal arithmetic has. The factor is not passed to `judge`.

```

judge(record, limits of item.class) -> (passed, ratio):
  ratios = []
  limits.fit_error given:  ratios += fit_error / limit
  limits.energy_error given:
                           ratios += |energy_error| / limit
  ratio = max(ratios), or 0 if no limit is stated
  passed = (ratio <= 1) and (signs_fitted == signs_target)
```

The energy measures are computed for the one-component and the
two-component kinds. For the four-component kind they are left
out and the record says so: the energy of 19.9 is defined for a
single radial function.

```
onsite_overlaps(items, fitted functions) -> list:
  for each pair of items with the same power:
    numerical = sum(weights * target_a * target_b)
    fitted    = sum(weights * fitted_a * fitted_b)
```

### 45.9 One trial, and the search (fitter)

```
trial(items, exponents, terms_by_l, definition, potentials)
      -> {exponents, terms_by_l, records, passed, failing,
          worst_ratio, conditions}:
  for each power present among the items:
    l_count = terms_by_l[power - 1]
    coefficients, condition = fit_group(grid, weights,
        exponents[: l_count], power, targets of that power,
        rcond)
  for each item: fitted = evaluate_fit(...);
                 record = measure(...);  judge(...)
  failing = labels of items that did not pass
  worst_ratio = max of the ratios

better(a, b): a is better if it has fewer failing items, or the
  same number and a smaller worst_ratio

search(items, definition, potentials) -> trial:
  highest_l = largest (power - 1) among the items
  explicit series:
    return trial(items, values, terms_by_l, ...)
  term_counts = [terms] or low .. high
  largest_values = [largest] or `largest_trials` values evenly
      spaced in the logarithm from low to high, ends included
  growth_values = [none] for a geometric series; for a widening
      one [growth] or `growth_trials` values evenly spaced in
      the logarithm from low to high, ends included
  best = none
  for count in term_counts:
    for largest in largest_values:
      for growth in growth_values:
        exponents = geometric_series(smallest, largest, count)
            or widening_series(smallest, largest, count, growth)
        counts = [count for l <= highest_l, else 0]
        this = trial(items, exponents, counts, ...)
        if best is none or better(this, best): best = this
    if best.passed: break                 # smallest count wins
  if best.passed and `terms` was a pair:
    for l in 1 .. highest_l:
      upper = best.terms_by_l[l - 1]
      for count from upper down to 2:
        counts = best.terms_by_l with [l] = count
        this = trial(only the items of this l, ...)
        if not this.passed: break
        kept = count
      best.terms_by_l[l] = kept
    best = trial(items, best.exponents, best.terms_by_l, ...)
  return best
```

The trial records the `largest` and `growth` it used, and the
fit record carries them, since a search chose them. When
`best.passed` is set inside the loops over `largest` and
`growth`, the loops over that count still finish, so that the best `largest`
for the count is the one kept. The lowering of the counts runs
only when a range of terms was given: a single number of terms
is a request for exactly that basis.

### 45.10 Writing the basis file (fitter)

```
fortran_e(value) -> 18 characters, as the present routine

write_wf(path, trial, items, with_core):
  one_component kind only
  functions = for each item: (n, l, basis, role, coefficients)
  if not with_core: every role becomes valence (basis stays 1
    for those that were core)
  core = functions with role core, sorted by (l, n)
  vale = the rest, sorted by (l, n)
  write "NUM_ALPHA_S_P_D_F"
  write the four counts, each in a field of 8
  write "ALPHAS"
  write_values(exponents)
  write "NUM_CORE_RADIAL_FNS"
  write len(core) three times, each in a field of 8
  if core: write "NL_RADIAL_FUNCTIONS"; write_functions(core)
  write "NUM_VALE_RADIAL_FNS"
  write the number of vale functions with basis <= 1, <= 2,
    <= 3, each in a field of 8
  if vale: write "NL_RADIAL_FUNCTIONS"; write_functions(vale)

write_functions(list):
  for each: write 1 and basis, each in a field of 8
            write n, l, 2l, 2(2l + 1), 1, each in a field of 8
            write_values(coefficients)

write_values(values): fortran_e of each, VALUES_PER_LINE to a
  line, the last line shorter if need be
```

The exponents written are all of the list, whose length is the
s count. The coefficients of a function are as many as the
count of its l.

### 45.11 The fit record and the table (fitter)

```
write_fit_record(path, definition, runs, reference_length,
                 trial, items, overlaps):
  [fit]         date, fitter_version (source_version()),
                passed, failing labels
  [definition]  every field, as write_definition writes them
  [[run]]       name, date, driver_version, converged -- copied
                from each run's record.toml
  [compression] reference_length (Bohr)
  [exponents]   values, terms_by_l
  [[orbital]]   label, class, run, compressed, passed, ratio,
                every field of its measure record, coefficients
  [[overlap]]   the two labels, numerical, fitted
```

```
GIT_PROGRAM = "git"     # the only program the fitter starts

source_version() -> text:
  run [GIT_PROGRAM, describe, --always, --dirty] in the
  directory the fitter is in: a list, shell=False, a time limit
  return its output with the surrounding space removed, or
  "unknown" if git cannot be started, fails or prints nothing
```

This is how the driver states its version (PSEUDOCODE 44.10), so
both programs do so in the same terms (DESIGN 19.11).

The TOML is written by a small writer in the fitter (texts
quoted and escaped, numbers by `repr`, lists, tables, arrays of
tables). The fitter does not import the driver's.

`print_table` writes to standard output one line per orbital:
label, class, run, mean radius original / target / fitted, fit
error, sign changes target / fitted, compression cost, energy
error, cancellation factor, pass or FAIL; then the exponents, the counts and the
verdict on the basis.

### 45.12 Entry point and settings (fitter)

```
main(argv = none) -> exit status:
  settings = defaults from interFitrc, then the command line
    (argparse; the help text states every default)
  exactly one of --definition FILE or ELEM BASIS is required;
    ELEM BASIS without --charge: stop -- "no default charge"
  definition = load_definition or rule_definition,
               then apply_options
  write_definition(definition, "<name>.definition.toml")
  if --write-definition: return 0
  runs, items, reference_length = load_functions(definition)
  potentials = {run name: potential(run, Z)} for each run used
  best = search(items, definition, potentials)
  overlaps = onsite_overlaps(...)
  if kind is one_component:
    write_wf("<name>.wf", ..., with_core = true)
    write_wf("<name>_nocore.wf", ..., with_core = false)
  write_fit_record("<name>.fit.toml", ...)
  print_table(...)
  return 0 if best.passed else 1

if run as a program: record_command(); exit with main()
```

`record_command` is the module-level helper every runnable
script carries, called from the entry point and not from `main`.

### 45.13 What is carried over from the present scripts

- From `org_radwavefn.py`: the helpers that convert between
  kappa and l (`lktol`, `sktol`, `ltosk`, `ltok`, `ltolsym`)
  with their documentation, and the description of the file
  format in the reader's docstring, corrected.
- From `interFit.py`: `fortran_e` with its documentation, and
  the layout of the basis part of `write_imago_atom_type`.
- The note in the present `interFit.py` on giving s and p
  different numbers of terms is answered by 45.9, where each l
  has its own count; its reasoning is kept in the docstring of
  `search`.
- **Not carried:** the classes `isodata_file`, `orbital_file`
  and `atomic_system` of the parser; the merged grid and its
  interpolation; `apply_shrinking_function`; the table of
  largest exponents by atomic number; the pivotless LU solver
  and the performance notes that concern only it and the loops
  it sat in; `write_imago_pot_type`; the plotting and `pandas`
  imports. Each is replaced or made unnecessary by DESIGN 19.

### 45.14 Tests

`src/tests/test_org_radwavefn.py` and
`src/tests/test_interfit_output.py` are rewritten, since the
classes they exercise are withdrawn. Tests build small `rwfn.out`
and `record.toml` files of their own in a temporary directory;
none depends on a run under `jobs/`.

Library:

1. `read_rwfn` returns every point, r = 0 included, and reads a
   `D` exponent; it stops on a bad header, a short block, a
   repeated orbital, a non-numeric field.
2. `check_grid_law` accepts a grid made by the law and stops on
   one with a changed h.
3. `grid_weights`: the integral of a hydrogen 1s function
   squared is 1 to 1e-10 on a grid of 590 points.
4. `occupations_by_kappa`: `2p(3)` gives 1 and 2 electrons.
5. `one_component`: for a p orbital whose partners are two known
   functions, the result is the weighted mean, of unit norm,
   positive first; a partner of opposite sign is turned.
6. `read_basis_lists` on the tracked `src/data/isotopes.dat`:
   silicon and potassium give the lists of DESIGN 19.13.
7. `read_run` stops when an orbital of the configuration is
   absent and when a norm is off.

Fitter:

8. A target that is exactly a sum of three Gaussians of the
   series is recovered with a fit error below 1e-7.
9. `exact_norm` agrees with the norm on the grid to 1e-8.
10. `energy` of a hydrogen-like 1s function with V = -Z/r gives
    kinetic Z^2/2 and total -Z^2/2 to 1e-6; `derivative` of a
    fitted function agrees with its exact derivative.
11. `potential`: for the density of one hydrogen 1s electron
    the electrostatic part equals the known closed form.
12. `compress_cutoff` returns unit norm, a smaller mean radius,
    and at r much less than r_cut a function proportional to the
    original.
13. `judge`: each limit alone, both, none; a sign-change
    mismatch fails whatever the ratios.
14. `search` with ranges returns the smallest passing count; with
    limits that cannot be met it returns a trial that is not
    passed and `main` returns 1.
15. `validate` refuses an unknown key, an unknown method, a core
    orbital with basis 2, a name with a path separator.
16. `write_wf`: the file for a made-up silicon basis has the
    layout of DESIGN 19.13 line for line, and the parsing code
    of `makeinput.py` (`_print_basis_set`'s reading of counts)
    returns the right numbers of states from it.
17. The no-core file has `0 0 0` core functions, no
    `NL_RADIAL_FUNCTIONS` line before the valence count, and
    every function listed.
18. A definition written and read again is unchanged; the fit
    record is valid TOML and names every run.
19. An unconverged run is refused, and accepted with
    `accept_unconverged`.

### 45.15 Order of work, and checks on real runs

1. The library and tests 1 to 7.
2. The fitter and tests 8 to 19.
3. The security ledger (`dev/campaigns/security.md`): both
   scripts read files they did not write; record what was done.
4. On real runs, under `jobs/claude/grasp_basis/`: silicon `EB`
   at one charge with the provisional values. To be looked at:
   that the measures agree with the probe tables for the same
   orbitals (`charge_tables/tables.txt`) where they overlap;
   that the energy of each uncompressed occupied orbital is near
   the orbital energy in the run's record (it will not equal it,
   DESIGN 19.9, and how near is to be reported, not assumed);
   that `makeinput.py` and the engine accept the `.wf` file,
   which needs the route of task R17 and may wait for it.
