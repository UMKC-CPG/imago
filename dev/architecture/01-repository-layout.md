## 1. Repository Layout

```
src/
  imago/              Primary production program
    imago.F90          Top-level dispatcher
    kpoints.f90        O_KPoints module (mesh, weights, phases)
    dos.F90            O_DOS module (TDOS, PDOS)
    bond.F90           Bond order (Mulliken overlap population)
    populate.F90       Electron population / occupancy
  makeKPoints/
    makekpoints.F90    Standalone k-point mesh generator
  atomicBasis/         Atomic basis functions from a solve of the
                       atom in a list of Gaussians (section 17)
    basisContract.f90  The program: Schroedinger, scalar or Dirac
    contract*.f90      Its modules: data, input, matrices, solve,
                       results, output
    atomicLabels.f90, radialMoments.f90, radialTerms.f90
                       Shared by every program of the directory
    atomicPhysics.f90  Equation names and the speed of light,
                       shared by basisContract and atomRSCF
    radialIntegralTest.f90   Test of the radial integrals
    atomRSCF.f90       The program: the atom on a radial grid,
                       Schroedinger, scalar or Dirac (17.6)
    atomData.f90, atomInput.f90, atomGrid.f90, atomRadialEq.f90,
    atomOrbital.f90, atomXC.f90, atomPotential.f90,
    atomMeasures.f90, atomOutput.f90
                       Its modules
    atomXCTest.f90     Test of its functionals
  scripts/             Python tools: flat .py files are CLI
                       entry points; subdirectories are Python
                       packages
    imago.py           Imago driver: CLI and callable API (9.2)
    makeinput.py       Input file orchestrator
    makegroups.py      Bispectrum type-grouping helper (8.9,
                       DESIGN 5.10): CLI + importable
    matchers.py        Matcher protocol library: Reduce/Bispec
                       matchers + MATCHERS registry (8.9)
    ase_imago.py       ASE Calculator, ImagoCalculator (9.3)
    cod_fish.py        COD acquisition front-end -> CIF (9.5)
    cif2skl.py         CIF -> imago.skl converter (9.5)
    kaleidoscope/      Parsl flight dispatcher, "kaleidoscope" (9.4)
  kinds.f90            Shared precision kinds
  constants.f90        Shared physical/mathematical constants
  mathSubs.f90         Shared mathematical helpers: the cube root
                       and the power 3/2 that every program uses,
                       and the engine's special functions
  xcFunctionals.f90    Shared exchange-correlation functionals: one
                       coding for the engine and for atomRSCF (18)
dev/
  README.md            The layout rule for this directory; what is
                       and is not part of the chain
  VISION.md            Index of the vision sections
  vision/              Goals and principles, one file per section
  ARCHITECTURE.md      Index of the architecture sections
  architecture/        One file per section (this is section 1)
  DESIGN.md            Index of the design sections
  design/              Algorithmic design, one file per section; a
                       large section is a directory of its own
  PSEUDOCODE.md        Index of the pseudocode sections
  pseudocode/          Algorithm specifications, likewise
  TODO.md              Index of the task lists
  todo/                One list per chain level and per campaign
  campaigns/           Findings ledgers: debug, performance,
                       security (not chain levels)
  notes/               Working notes (never binding)
  tools/               Analysis programs used on the project
  env/                 Captured environment specifications
LICENSE                ECL-2.0, verbatim (1.1)
LICENSES/              Same text as LICENSES/ECL-2.0.txt, the
                       location the REUSE tooling reads (1.1)
NOTICE                 Attribution notices that travel with any
                       redistribution (1.1)
CITATION.cff           Machine-readable citation metadata (1.1)
REUSE.toml             Blanket licensing for files that cannot
                       carry a comment header (1.1)
CONTRIBUTING.md        Licensing, credit, and chain discipline
README.md              Landing page: what Imago is, license,
                       citation
BUILD.md               Production and debugging builds
```

### 1.1 Licensing and Attribution Files

Imago is licensed under the Educational Community License,
Version 2.0 (ECL-2.0), the same license used by the OLCAO
codebase it succeeds. This section implements VISION principle
15. Six root-level files carry the licensing and attribution
machinery, and they divide the work along a distinction that is
easy to blur: `LICENSE` states the terms, `NOTICE` states who
must be credited, and `CITATION.cff` states how to cite the work
in a paper. `REUSE.toml` supplies that same information in bulk
for files that have nowhere to put a comment, `LICENSES/` holds
a second copy of the license text at the path the REUSE tooling
requires, and `CONTRIBUTING.md` tells a contributor how to keep
all of them correct.

`NOTICE` is the load-bearing one. Section 4(d) of the license
requires that any derivative work reproduce its contents, so it
is the mechanism by which credit -- to Imago itself and to
upstream sources such as the Birkbeck College space group tables
used by `makeSGDB.py` -- survives into work built on top of this
code. Third-party material added to the tree must gain an entry
there.

**File header convention.** Every shipped source file carries a
two-line header identifying the license and the copyright
holder. This covers Fortran, Python, CMake, shell, and XML, and
it applies wherever the file lives -- not only under `src/`, but
also the nanoHUB integration in `rappture/` and `middleware/`,
which is distributed just as the engine is:

```fortran
!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis
```

Python, CMake, and shell files use `##` in place of `!!`. The
doubled comment markers mark these lines as structured content
so that `rewrap_prose.py` will not reflow them. XML takes a
plain `<!-- -->` comment instead, because the doubling convention
exists solely for the reflow tool and that tool does not process
XML.

Anything the language requires to come first stays first, and
the header slots in beneath it: a `#!/usr/bin/env python3`
shebang in Python and shell, and the `<?xml version="1.0"?>`
declaration in XML.

The header is uniform across the tree and does not vary per
file. `SPDX-License-Identifier` is a machine-readable tag that
license scanners recognize, which makes the tree auditable
without reading it. Per-file authorship is recorded separately,
in an `Author:` line inside the file's own header block or
docstring, and cumulatively in the `authors:` list of
`CITATION.cff`. Copyright ownership and authorship credit are
distinct, and conflating them in the copyright line is the
failure mode this convention exists to prevent.

**Verification.** The tree is compliant with version 3.3 of the
REUSE specification, which is checked by running `reuse lint` at
the repository root. It reports every file lacking recognizable
copyright and licensing information and exits non-zero if any
are found, so adding an untagged file breaks a check that
currently passes. A new file either gains a header or gains
coverage from a `REUSE.toml` annotation.

**Why this level.** File headers are governed here rather than
in PSEUDOCODE because they carry no algorithmic content: there
are no inputs, outputs, or control flow for a pseudocode section
to specify. The gate requiring pseudocode before editing `src/`
therefore does not apply to them, and this section is the
specification the header pass was written against.

**The runtime half.** Everything above is addressed at someone
redistributing or packaging Imago. It never reaches the person
who ran a calculation and is writing up the results, who will
cite whatever the output puts in front of them. That reader is
served by the runtime citation banner specified in DESIGN 10,
governed by section 12, and the two halves together are what
VISION principle 15 asks for.

---

