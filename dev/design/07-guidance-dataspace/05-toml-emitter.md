### 7.5 Hand-Formatted TOML Emitter

The emitter is hand-written -- not delegated to a third-
party TOML writer -- for the same reasons as DESIGN 5.5:
bit-deterministic output (so version-control diffs are
meaningful), tight control over float formatting (so
numerical comparisons are unambiguous), and freedom from a
third-party dependency.

**Emitter contract:**

- Floats are written with the format string `"%.16e"`,
  yielding 16 significant digits in scientific notation.
- Integers are written as bare decimals.
- Strings are written in TOML basic-string form
  (double-quoted).  Quotes and backslashes inside strings
  are escaped per TOML spec.
- The key order within a block is fixed (per the field-
  list order in 7.2), so the same in-memory entry always
  produces byte-identical TOML output.
- The top-level block sequence is fixed:
  `[entry.signature]` (with its sub-block
  `[entry.signature.composition_vector]` written as
  multi-line inline-table-like form -- one key per line,
  the 13 group keys in canonical order),
  `[entry.measured]`, `[entry.context]`,
  `[entry.verification]` (when present),
  `[entry.provenance]`.
- Arrays of floats are written one element per line, with
  4 leading spaces of indent and a trailing comma after
  every element (including the last), to make per-element
  diffs minimal.  Arrays of strings or integers stay
  inline.
- A blank line separates top-level blocks; no blank lines
  inside a block.

**Slug derivation for entry filenames** (and `entry_id`):

```
slug = system_type + "-" + short_sha
short_sha = first 6 hex digits of SHA-256 over the bytes
            (flight_id || source_structure || generated_at)
```

Two virtues of putting `system_type` in the slug rather
than chemistry: (1) it reflects the on-disk partition
(`entries/<system_type>/<system_type>-<sha>.toml`), so a
human glancing at a single file path can tell what kind
of system it describes; (2) it removes the variable-
length elements_part of the previous design, so every
slug is exactly the same length (about 20 chars).

The `short_sha` is the collision guard discussed in
ARCH 10.8: two flights harvesting an entry at the same
instant produce different hashes (because either
`flight_id` or `source_structure` will differ), so
their files do not collide.  If by extreme coincidence
they do, `save_entry` raises a hard error (rule 2) and
the harvest script retries with a fresh `generated_at`.

