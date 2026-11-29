## 6. High-Throughput Calculation Flights

This section holds the algorithm- and contract-level
designs for VISION Goal 4, whose architecture is laid
out in ARCHITECTURE 9 (the layering, the four
scripts/packages, and the load-bearing VISION
principles).  Where ARCHITECTURE 9 says *what* each
layer is and *why* the boundaries fall where they do,
this section says *how* each one behaves in enough
detail to implement.

The designs land incrementally, one subsection per
TODO item, in dependency order: 6.1 is the `imago.py`
callable API (TODO D11), the foundation every higher
layer reaches through; the kaleidoscope dispatcher (D13),
the ASE adapter (D12), and structure acquisition (D14)
follow in later subsections.  Note the section-number
offset from ARCHITECTURE: DESIGN 6 corresponds to
ARCHITECTURE 9, just as DESIGN 5 corresponds to
ARCHITECTURE 8.  The mapping is by name and
cross-reference, not by number.

### Sections

This file is the index of `06-calculation-flights/`; the subsections
live there, one per file.

| # | Section |
| --- | --- |
| 6.1 | [imago.py callable API][6.1] |
| 6.2 | [kaleidoscope flight dispatcher][6.2] |
| 6.3 | [makeinput callable build API][6.3] |

[6.1]: 06-calculation-flights/01-imago-callable-api.md
[6.2]: 06-calculation-flights/02-flight-dispatcher.md
[6.3]: 06-calculation-flights/03-makeinput-build-api.md

