#### CLI override cleanup (DESIGN 5.6.1)

- [ ] C85. Make `-pot` scoped and repeatable in
  `makeinput.py` per DESIGN 5.6.1 / 5.6.5.  Change the
  argparse definition from a single `type=str` to a
  repeatable `action="append"` accepting `LABEL` plus an
  optional `scope=SPEC` / `scope=~SPEC` keyword, where
  `SPEC` is an element (`si`) or species (`si1`) tag.
  Thread the scoped overrides into
  `_select_augmented_pot_entry` / `_obtain_pot_info` so the
  per-element pick becomes a per-(element, species) pick:
  an unscoped `-pot` is the global default, a scoped `-pot`
  applies only to its element/species, and more-specific
  scopes win over broader ones (species > element >
  global), with two equally-specific scopes on the same
  species a parse-time error.  Keep the existing
  hard-error-on-missing-label and legacy-fallback-with-
  warning semantics.  Update the OPTIONS EXPLANATIONS and
  DEFAULTS help text and the selection tests.  Closes the
  gap that today `-pot` can only target the augmented
  database globally while only the legacy `-subpot` could
  target a single species.
- [ ] C86. Remove the `-subpot` option from `makeinput.py`
  (DESIGN 5.6.1 retirement note).  An audit of all 103
  installed element directories found only `pot1`/`coeff1`
  -- no `pot2`-or-higher ever shipped, so `-subpot` had
  nothing to substitute and was never exercised.  Its
  capability is subsumed by the augmented database plus the
  scoped `-pot` from C85.  Delete the argparse definition,
  the `pot_sub_*` parsing, and the path-1 substitution
  branch in `_obtain_pot_info`, collapsing its three-path
  precedence (subpot > augmented > legacy) to two
  (augmented > legacy).  Leave `-subbasis` in place: it
  deprecates together with `-subpot` only once the basis-
  set database gains an augmented, labeled form (a future
  task), preserving the long-standing subbasis/subpot
  symmetry.  Do C86 after C85 so the replacement capability
  lands before the legacy option is withdrawn.

