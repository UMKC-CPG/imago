### 13.1 Data model and flight.toml (DESIGN 6.2.1)

```
dataclass KeyFile:
    path   : str     # where the staged copy sits, RELATIVE to
                     #   the unit's directory.  Usually carries a
                     #   directory part -- the producer declares
                     #   `inputs/structure.dat` -- and the same
                     #   path is joined onto the prepare dir and
                     #   the run dir alike (13.4 / DESIGN 6.2.5)
    source : str     # the current input byte-compared against
                     #   that staged copy

dataclass KeyFields:
    scalars : dict   # verbatim-compared identity fields; for the
                     #   producer just {converg} (DESIGN 6.2.5).
                     #   The engine build is NOT among them: it is
                     #   recorded per run and never compared
    files   : list   # KeyFile entries to byte-compare (path +
                     #   source); naming both keeps the core from
                     #   guessing how inputs map onto staged files

dataclass CalcUnit:
    id          : str          # stable per-structure key
    calc        : tuple[str,...]  # per-axis directory
                               #   components (DESIGN
                               #   6.2.1); () = no second
                               #   level; one element per
                               #   varied sweep axis
    structure   : str          # path to an imago.skl
    prepared_dir: str | None   # per-unit staging dir the
                               #   driver's prepare step fills
                               #   with the built inputs
                               #   (structure.dat, imago.dat...):
                               #   the structure.dat KeyFile's
                               #   source points here for the
                               #   hit-test, and the wingbeat
                               #   commits it into the run dir on
                               #   a miss (DESIGN 6.2.5, Model A).
                               #   None until prepared.
    options     : dict         # makeinput options
    wingbeat    : str | None   # wingbeat name; None -> the
                               #   flight default
    kind        : str          # run role (DESIGN 6.2.9): a
                               #   short label the core stores
                               #   and round-trips but never
                               #   interprets.  Default
                               #   "convergence"; each
                               #   harvester reads only the
                               #   kinds it understands (e.g.
                               #   "fingerprint" for loen runs)
    key_fields  : KeyFields    # client-declared identity
    record      : dict         # free-form facts ABOUT the run
                               #   that are not inputs TO it --
                               #   the engine build identity is
                               #   the standing case.  Copied
                               #   verbatim into status.toml's
                               #   [record] at launch and never
                               #   compared, interpreted, or put
                               #   in the report (DESIGN 6.2.4/
                               #   6.2.5).  Default {}

dataclass Flight:
    root             : str     # workspace root directory
    units            : list    # list[CalcUnit]
    default_wingbeat : str     # wingbeat name for None units
    parsl_config     : object  # a Parsl Config (deployment)
    sweep            : SweepRecord | None  # varied/fixed axes
                               #   when built by the predict-
                               #   then-verify helper (DESIGN
                               #   6.2.8); None otherwise
    on_outcome       : callable | None  # per-unit callback
    metadata         : dict    # opaque per-key tables the
                               #   core round-trips verbatim
                               #   as [flight.<key>] and never
                               #   reads (Principle 9); 6.2.8/
                               #   6.2.9 stash the per-structure
                               #   predictions mapping here

dataclass SweepRecord:
    varied_axes : tuple[str,...]  # axis names, in the order
                               #   they appear at each level
                               #   of CalcUnit.calc
    fixed_axes  : dict         # axis -> value for axes held
                               #   constant across the flight
```

```
function serialize_flight(flight):
    # Write flight.toml: the authoritative record of
    # WHAT was asked for, separate from each run's
    # status.toml record of WHAT HAPPENED (13.3).  A resume
    # (13.5) reads the units back from here.  The optional
    # [flight.sweep] block is emitted only when the
    # flight was built by the predict-then-verify helper
    # (DESIGN 6.2.1/6.2.8); each unit's calc tuple serializes
    # as a TOML array of directory-component strings.
    record = { root = flight.root,
               default_wingbeat = flight.default_wingbeat,
               units = [ as_dict(u) for u in flight.units ] }
    if flight.sweep is not None:
        record["sweep"] = as_dict(flight.sweep)
    # Each metadata[key] becomes a verbatim [flight.<key>]
    # table; the core never reads the contents (Principle 9).
    # The 6.2.8/6.2.9 builder stashes the predictions mapping
    # this way, emitted as [flight.predictions.<id>] sub-tables.
    for key, table in flight.metadata.items():
        record[key] = table
    write_toml(join(flight.root, "flight.toml"), record)
```

