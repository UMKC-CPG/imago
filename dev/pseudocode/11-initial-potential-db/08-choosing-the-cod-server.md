### 11.8 Choosing the COD server (DESIGN 5.7)

The Crystallography Open Database is served from one main address
and from several mirrors that carry the same files. On 2026-12-06
the main address did not answer for hours while a mirror did, and
`cod_fish.py` knew only the main one, so nothing could be
searched or fetched. This section lets a person name another
server.

**What does not change.** A manifest pins an entry by its number
and its revision, and the revision is read from the `$Revision$`
line inside the CIF itself (11.6). A mirror serves the same file
with the same line (checked 2026-12-06: entry 9008463 from the
mirror carries revision 291735, as from the main address), so the
strict check is the same check whichever server answered. A
mirror that has fallen behind serves an older revision, and the
fetch of a newer pin is then refused exactly as any other
mismatch is. No server is ever tried in place of another without
being asked: an outage stays visible.

**The servers are a closed list.** A server is chosen by a short
name, never by an address typed in, so that the address a request
goes to is always one written in the module (ARCHITECTURE 13).

```
COD_SERVERS = {                      # name -> base address
    "main": "https://www.crystallography.net/cod",
    "ugr":  "https://qiserver.ugr.es/cod",
}
DEFAULT_COD_SERVER   = "main"
COD_SERVER_VARIABLE  = "IMAGO_COD_SERVER"

function cod_base(server = None) -> str:
    # the base address every request is built on
    name = server                       if server is not None
           else environment[COD_SERVER_VARIABLE] if set and not empty
           else DEFAULT_COD_SERVER
    if name not in COD_SERVERS:
        raise CodFishError: "unknown COD server <name>; the
              servers are <sorted names>"
    return COD_SERVERS[name]            # the table's own entry
```

Two ways of naming a server, for two kinds of caller:

- `cod_fish.py --server NAME`, for a person at the command line.
  The option applies to every verb and its help text lists the
  names and states the default.
- the environment variable `IMAGO_COD_SERVER`, for the programs
  that fetch through `cod_fish.fetch_cif` without a command line
  of their own (`reference_structures.py`, and through it the
  producer and the basis runner). It is read as a name and looked
  up in the table; its text is never used as an address.

The option wins over the variable, and the variable over the
default.

**Seam inventory.** `COD_BASE`, a module constant, is read in
two places, `fetch_cif` and `search`; both build one address and
pass it to `_http_get`. It is replaced by a call of `cod_base()`
at each. `fetch_cif(cod_id, revision, timeout)` and
`search(...)` each gain a last keyword argument `server = None`
that they pass on, so every existing caller is unchanged:
`reference_structures._fetch_cod_structure` calls
`cod_fish.fetch_cif(cod_id, revision)`; `pin` and `get` call
`fetch_cif`; `main` calls `search`. `main` passes `args.server`
to the verbs, which pass it down. No other module reads
`COD_BASE` (searched 2026-12-06).

The message of a failed request already names the address that
was asked, so which server failed is visible without a change.

**Tests** (`src/tests/test_cod_fish.py`, added to): `cod_base`
with no choice gives the main address; with a name, that
server's; the variable is used when no name is given and
overridden when one is; an unknown name from either source is
refused and the message lists the servers; `fetch_cif` and
`search` build their addresses on the chosen server (the HTTP
call replaced by a stand-in that records the address); the
`--server` option reaches both.
