### 13.4 Cache hit-test (DESIGN 6.2.5)

Mechanism owned by kaleidoscope; the key *fields* are
supplied by the client on each `CalcUnit`.

```
function is_cache_hit(unit, wingbeat_dir):
    # Hit iff the dir exists, its recorded key still
    # matches the unit's current key, AND its status is
    # "done".  Anything else is a miss -> (re)launch.
    if not is_dir(wingbeat_dir):
        return False
    st = read_status(wingbeat_dir)
    if st is None or st["status"] != "done":
        return False
    return cache_key_matches(unit, wingbeat_dir)
```

```
function cache_key_matches(unit, wingbeat_dir):
    saved = read_toml(join(wingbeat_dir, "cache_key.toml"))
    if saved is None:
        return False
    # Scalar fields: verbatim field-by-field compare.
    if saved["scalars"] != unit.key_fields.scalars:
        return False
    # Each key file is checked TWICE, for two different things
    # (DESIGN 6.2.5).  No hashing anywhere -- a developer can diff
    # the files to see why a cache missed (DESIGN 6.2.5 / 5.7).
    #
    # files_byte_equal READS BOTH FILES, every call.  It must not
    # memoize on a stat signature: size and mtime are exactly what
    # a same-size in-place rewrite leaves unchanged, and mtime
    # resolution is coarse enough that two writes a few
    # microseconds apart routinely share one tick -- measured at
    # 169 of 200 on this filesystem.  A memoized comparison then
    # answers "equal" for files that differ, which is a false HIT:
    # the stored result is returned for a calculation whose inputs
    # have changed.  Python's `filecmp.cmp` memoizes exactly this
    # way, so an implementation built on it must clear that cache
    # before use (TODO D23).
    for key_file in unit.key_fields.files:

        # (1) IDENTITY.  Both sides at the SAME relative path,
        # which for the producer is under inputs/ -- the one
        # surface makeinput writes for every unit, whatever that
        # unit's job reads.  Declaring a name the run directory
        # carries only for some job kinds makes the other kinds
        # permanently uncacheable (TODO D23).
        #
        # BOTH sides are guarded, and a file that cannot be read
        # is a MISS rather than an error (DESIGN 6.2.5).  Either
        # may be absent -- a prepare directory reclaimed as
        # scratch, a structure cache that moved, a run directory
        # left half written by a job that died -- and all of those
        # mean the one thing: this unit's identity cannot be
        # established, so re-run it rather than trust it.  Raising
        # here would let a single unreadable file abort a campaign
        # that had already paid for hours of converged rungs.
        staged = join(wingbeat_dir, key_file.path)
        if not exists(staged) or not exists(key_file.source):
            return False
        if not files_byte_equal(key_file.source, staged):
            return False

        # (2) AGREEMENT.  The flattened root copy is the file
        # imago actually reads, so it must not say something the
        # key does not.  ABSENT is not a fault: it means this
        # unit's job does not read that file, and identity has
        # already been settled on inputs/.  PRESENT and
        # disagreeing means the engine would run inputs the key
        # does not describe -- miss, and re-run (DESIGN 6.2.5).
        #
        # A client declaring a bare name (no directory part)
        # lands root_copy on staged itself, so the compare is
        # self against self and the test is a no-op.  That is the
        # intended behaviour, not a case to special-case away.
        root_copy = join(wingbeat_dir, basename(key_file.path))
        if exists(root_copy):
            if not files_byte_equal(root_copy, staged):
                return False
    return True
```

```
function write_cache_key(wingbeat_dir, unit):
    # The identity snapshot, written on launch (13.5).  Only the
    # key-file PATHS are recorded (for inspection); the byte
    # compare reads the staged files themselves, not this list.
    # So changing what the declared paths are called does NOT
    # invalidate a stored unit -- nothing compares this array.
    write_toml(join(wingbeat_dir, "cache_key.toml"),
        { scalars = unit.key_fields.scalars,
          files   = [kf.path for kf in unit.key_fields.files] })
```

Each `KeyFile` names both halves the compare needs -- the
`source` (the current input) and the `path` (where the staged
copy sits, relative to the unit's directory) -- so the core
stays oblivious to how a client's inputs map onto staged files
(DESIGN 6.2.5).  The field is `path` rather than `name`
precisely because it routinely carries a directory part:
the producer declares `inputs/structure.dat` and
`inputs/kp-scf.dat`, and a reader who takes it for a bare
filename will put the compare back on the run-directory root,
which is the D23 defect.  For the producer, the driver's
prepare step (11.4, Phase 1b) points each KeyFile's `source`
at the copy it builds.

