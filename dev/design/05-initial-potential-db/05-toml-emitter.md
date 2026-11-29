### 5.5 Hand-Formatted TOML Emitter

The emitter is deterministic at the bit level: given
the same `ElementDatabase` as input, it produces
byte-identical output bytes.  Emitter determinism is
non-negotiable because it cleanly separates
"formatting changed" from "numbers changed" in any
diff of a produced file.  It does **not** imply
file-level byte-identity across pipeline runs: the
build pipeline (5.7) refreshes provenance
timestamps every run, and SCF / fit numerical drift
(floating-point accumulation order, threading,
external library versions, and development changes
to the solver) can perturb the numerical content as
well.  The strict bit-level guarantee lives at the
emitter, not at the pipeline.

**Layout:**
- One blank line between the top-level keys block and
  the first `[[potential]]` block.
- One blank line between each entry's numerical body
  and its `[potential.provenance]` sub-block.
- One blank line between consecutive `[[potential]]`
  blocks.
- File ends with exactly one trailing newline.

**Scalar formatting:**
- Integers: bare digits; no underscores or signs.
- Floats: `"%.16e"` -- 16 significant digits in
  scientific notation.  This guarantees round-trip
  safety for IEEE-754 doubles.
- Strings: double-quoted; backslash-escape `"`, `\`,
  and control characters per TOML 1.0.

**Array formatting:**
- `coefficients` and `alphas` are emitted as multi-line
  arrays: opening `[`, one value per line indented by
  3 spaces, then closing `]`.  Trailing comma on every
  element (TOML 1.0 allows it) keeps diffs clean when
  arrays are extended.

**Key alignment within a block:**
- All `=` signs are vertically aligned at one space
  past the longest key name in that block.  The exact
  alignment column depends on which fields are present,
  but is fully deterministic for any given entry's
  data, satisfying idempotency.

