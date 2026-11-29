### 5.1 Overview

This section pins down the algorithms, data structures,
and exact TOML schema for the augmented initial-potential
database introduced in VISION Goal 3 and architected in
ARCHITECTURE Section 8.  The augmented per-element file
`share/atomicPDB/<elem>/s_gaussian_pot.toml` carries
multiple labeled potential entries; `makeinput.py` reads
the file at input-generation time and emits the chosen
entry's numerical content into the Imago input file in
today's on-the-wire format.  The Fortran side does not
change.

