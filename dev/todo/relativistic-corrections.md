## RELATIVISTIC CORRECTIONS

The scalar-relativistic option (the mass-velocity and Darwin
terms, switched on by the `Rel` column of `xc_code.dat`) was
carried from OLCAO and predates the document chain. It was
brought under the chain on 2026-11-29: VISION Goal 9,
ARCHITECTURE 15, DESIGN 16 and PSEUDOCODE 42. The
mass-velocity integral was found correct; the Darwin term and
the total energy were not (DESIGN 16.12).

The entries below only name the increments. What each one
contains, and the checks that close it, are PSEUDOCODE 42.12
and DESIGN 16.13; an entry here is a pointer and not a
specification. Each increment is built and checked before the
next is started.

- [ ] R0. Run `/refine` across VISION Goal 9, ARCHITECTURE 15,
  DESIGN 16 and PSEUDOCODE 42 and resolve what it finds. To be
  done before R3, the first increment that changes a result.
- [x] R1. The standing test of the mass-velocity kernel and
  the one named constant (PSEUDOCODE 42.3, 42.4). Changes no
  result. Closed by DESIGN 16.13 check 1. DONE 2026-11-29,
  not committed: `massVelKernelTest` in `src/imago/auxiliary/`,
  `src/tests/test_massvel_kernel.py` (six tests), and
  `pauliPrefactor` in `constants.f90`, used by `massvel2CIntg`
  and by both copies in its generator. All six tests pass
  before and after the constant was introduced, and the 3600
  printed kernel elements are identical byte for byte across
  the change. Built in a scratch tree; the production build
  trees were not touched, the test program is not installed
  (so the tests skip, visibly, in an ordinary run of the
  suite), and the engine itself was not rebuilt or run.
  Found on the way: the first form of the test's reference
  lost seven digits when one exponent was 1e6; the kernel was
  right to 6e-16 against a 40-digit calculation. PSEUDOCODE
  42.4 now gives a second form of the reference for that case.
  Left as they were: the written-out prefactor in the
  numerical reference routines of `osrecurintgnum.py`, which
  PSEUDOCODE 42.3 does not name.
- [x] R2. The Darwin module and its tests (PSEUDOCODE 42.5,
  42.10). The engine does not call it yet. Changes no result.
  Closed by DESIGN 16.13 checks 4 and 5. DONE 2026-11-29, not
  committed: `darwin.f90` (module `O_Darwin`), `darwinTest` in
  the auxiliary directory, and `src/tests/test_darwin.py`.
  Eleven tests pass and one is an expected failure. Lead
  agrees with the truth to 0.57 %; the grid-fit control misses
  by a factor of 5500. Oxygen fails the strict comparison
  because its 16-Gaussian potential is too coarse near the
  nucleus, not because of the projection. By the programmer's
  ruling the exchange-correlation part is kept for every type
  and the limit is documented (DESIGN 16.5, "A second
  element", with a table for Pb, O, C and H). The oxygen case
  is an expected failure that becomes an error if it ever
  passes, so an improved potential form announces itself.
  Both engine programs were built with the module in their
  source lists, in a scratch tree; neither was run, and the
  production build trees were not touched.
- [ ] R3. Wiring into `makeSCFPot`, the Darwin energy, the
  output, and the removal of the old Darwin routines
  (PSEUDOCODE 42.6 to 42.8). Relativistic results change here
  and only here. Closed by DESIGN 16.13 checks 2 and 6 and the
  further checks listed in PSEUDOCODE 42.12.
- [ ] R4. Stating and selecting the layer: the statement at
  input, `makeinput.py -rel`, the `Family` column of
  `xc_code.dat`, and the exact row match in `imago.py`
  (PSEUDOCODE 42.9).
- [ ] R5. Measure the narrow-Gaussian stand-in for the delta
  function, element by element (DESIGN 16.13 check 3). Begins
  by reading the contracted basis file format and writing the
  tool's specification into PSEUDOCODE 42; not to be coded
  before that.
- [ ] R6. Published comparison (Ni, Nb, Ce, ferromagnetic Fe)
  and dependence on the basis (DESIGN 16.13 checks 7 and 8).
  Runs and a judgment by the programmer, not code.

Open questions that are not increments:

- [ ] R7. Per-spin total energies: `makeSCFPot` gives the
  whole electrostatic energy to each spin direction, so the
  two do not add up to the total (PSEUDOCODE 42.13). Is the
  per-spin number used for anything?
- [ ] R8. The relativistic layer as an input of its own,
  separate from the exchange-correlation code, with the
  permitted pairs of functional and layer recorded as data and
  a forbidden pair refused by both `makeinput.py` and the
  engine (ARCHITECTURE 15.3). Needs its own design.
- [ ] R9. Forces omit the mass-velocity term and have not been
  examined for the Darwin term (DESIGN 16.9).
