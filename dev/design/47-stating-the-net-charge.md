## 47. Stating the Net Charge of a Cell

Serves VISION Goal 11 ("the user states the charge") and is step 3
of ARCHITECTURE 21.9, under the ruling of ARCHITECTURE 21.11, item
2. It follows DESIGN 46, which fixed the energy of a charged cell;
this section fixes how such a cell is asked for and how the engine
knows that the charge it finds is the charge that was meant. The
PSEUDOCODE is section 75. Nothing here changes the energy, the
potential or the levels of any run.

### 47.1 The Defect This Removes

The number of electrons of a run is the line after `NUM_ELECTRONS`
in `imago.dat`. `makeinput.py` writes it as the nuclear charge of
the cell less two electrons for each core state, and the engine
reads it and compares it with nothing. A charged cell can therefore
be made in one way only, by editing that line, and an edit made by
mistake produces a charged cell that looks like any other run. The
charged-cell tests of 2026-12-30 were made by such an edit
(`jobs/claude/charged_cell/change_electrons.py`).

### 47.2 The Charge Is a Whole Number, in Units of the Proton Charge

The net charge q of a cell is the charge of its nuclei and
electrons together, in units of the proton charge: `+1` is a cell
that has lost one electron, `-1` a cell that has gained one, and
`0` a neutral cell. This is the sign a chemist writes on an ion and
a defect physicist writes on a charge state. It is the opposite of
the sign the engine uses inside (DESIGN 46: charge counts
electrons), and the two are related at one place only (47.5):

    net electrons of DESIGN 46.2  =  -q

Only whole numbers are accepted. The electron count of the engine
is a whole number, and a fraction of an electron has no state to
occupy that this goal describes.

### 47.3 The Option of makeinput

`makeinput.py` gains one option, `-charge Q`, with default 0 held
in `makeinputrc.py` beside the other defaults. With it:

    electrons written  =  neutral electrons - Q

where the neutral count is the one computed today. Three things
follow from making the change inside the one function that
computes the count (`_get_elec_and_states`):

- **The number of states follows the charged count**, because the
  same function derives it from the electrons. A cell with an
  electron added is given the states to hold it.
- **The memory estimate and the summary file agree with the deck**,
  because both call the same function. The summary gains a line
  that states the net charge.
- **No second place computes electrons**, so nothing can disagree.

`makeinput.py` refuses, with a message that says why:

- a charge that would leave the cell with no valence electron;
- `-charge` other than zero together with `-xanes`. A core-hole run
  changes its own electron count while it runs (ARCHITECTURE
  21.10), and the two have not been examined together.

### 47.4 The Record in imago.dat

The block `SHARED_INPUT_DATA` gains one tag, written directly after
the electron count:

    NUM_ELECTRONS
    31
    NET_CHARGE
    1

**The tag is required, zero included** (ruled by the programmer
2026-12-30). The engine's reader takes
the tags of this block in a fixed order and stops when the one it
expects is absent; `NET_CHARGE` is read the same way. A deck made
before this section therefore stops with the reader's usual
message, "NET_CHARGE label not found", until the two lines are
added to it or `makeinput.py` is run again.

*Rejected: a tag that may be left out, with zero assumed.* It would
keep every existing deck running. It would also let the mistake of
47.1 through: an old deck, or a new one from which the two lines
were removed, with its electron count edited, would run as a
neutral cell that is not neutral, or would need the engine to
decide by itself that the charge it found was intended. The
purpose of the record is that the engine never decides that.

*Rejected: no record; the engine reports the charge it finds and
nothing more.* DESIGN 46 already makes every run print its net
electrons. A printed number is seen only by a reader who looks; the
stop of 47.5 does not depend on one.

### 47.5 The Check in the Engine

The engine computes the neutral count from its own data, not from
anything `makeinput.py` told it:

    neutral electrons = sum over potential sites of the nuclear
                        charge of the site's type
                        - 2 * (core dimension)

The core dimension is the number of core states of the cell, which
the engine counts when it builds its list of atomic sites. On the
21 neutral reference runs and the nine charged runs of
`jobs/claude/charged_cell/runs_net_charge/` this expression equals
the electron count of the deck, or differs from it by exactly the
electron that was added or removed (checked 2026-12-30 from the
decks and the printed core dimension).

The run continues only if

    NUM_ELECTRONS  =  neutral electrons - NET_CHARGE

Otherwise it writes the three numbers and what each should have
been, and stops, before any integral is computed. The check is made
in every phase of a run (self-consistent, post-self-consistent and
local environment), because each reads the deck again.

Every run prints one line with the net charge it was asked for.
With the lines of DESIGN 46 (the net electrons found in the fitted
charge, each iteration) a reader has both the charge asked for and
the charge present.

**Why the check uses whole numbers.** The nuclear charges are read
as real numbers and are whole for every element. Their sum is
rounded to the nearest whole number before the comparison, and a
sum that is not within 1e-6 of a whole number stops the run with
its own message: a cell with a fractional nuclear charge is the
older practice that VISION Goal 11 does not adopt.

### 47.6 What This Does Not Do

- It does not test spin polarization for an odd number of
  electrons. That is step 4 of ARCHITECTURE 21.9 (task Q4).
- It does not let a later stage change the charge. A core-hole run
  adds its electron in `populate.F90` after the check has passed,
  as it does today.
- It does not pass the charge through the Python layers above
  `makeinput.py` (the flight runner, the ASE adapter). They call
  `makeinput.py` with its options, and a charge reaches them when
  their own design asks for it (ARCHITECTURE 21.7).

### 47.7 Acceptance

Stated in PSEUDOCODE 75.5. In short: a neutral deck differs from
today's by the two new lines only; `-charge 1` and `-charge -1` on
the 8-atom silicon cell reproduce the energies of the hand-edited
runs exactly; a deck whose electron count is then edited stops; a
deck without the tag stops; a core-hole deck with no charge passes
the check.
