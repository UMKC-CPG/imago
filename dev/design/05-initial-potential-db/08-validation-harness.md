### 5.8 Validation Harness Algorithm

`bench_initial_potential.py` implements the headline
metric from VISION Principle 7: a >= 20% reduction in
average SCF iteration count when starting from improved
initial potentials versus the isolated-atom baseline.

**Inputs:**
- A benchmark manifest (TOML) listing test systems and
  their SCF settings.
- The augmented database from 5.7.

**Procedure:**

1. Load and validate the benchmark manifest.
2. For each test system:
   a. Run Imago with `-pot isolated`; record
      `iter_isolated`.
   b. Run Imago with `-pot default_solid`; record
      `iter_default_solid`.
   c. Compute per-system reduction:

      pct = (iter_isolated - iter_default_solid)
            / iter_isolated * 100

3. Aggregate:
   - `mean_pct` over all test systems.
   - `held_out_mean_pct` over only the test systems
     whose `reference_id` does not appear in the
     curation manifest.  The benchmark manifest must
     include at least one held-out system, or the
     harness aborts with a configuration error.
4. Emit a comparison report
   (`share/curation/bench_report.md`) listing per-
   system counts, per-system reductions, the overall
   mean, and the held-out mean.  The report ends with
   a pass/fail line: PASS if `mean_pct >= 20`, FAIL
   otherwise.  The held-out mean is reported as a
   sanity indicator but does not gate PASS/FAIL on
   its own.
5. Exit 0 on PASS, 1 on FAIL, so CI can gate on the
   harness if desired.

