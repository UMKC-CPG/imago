## 13. kaleidoscope Flight Dispatch (DESIGN 6.2)

The Parsl-based dispatcher that drives a *set* of Imago
calculations, per DESIGN 6.2.  It builds on §12: the
default wingbeat calls the §12 callable API and persists
its `ImagoResult`.  The pieces, helpers first then the
driver: the data model and `flight.toml` (13.1); the
wingbeat protocol and the Imago wingbeat (13.2); the
workspace paths, id rules, and `status.toml` (13.3); the
cache hit-test (13.4); the dispatch driver with
complete-and-report (13.5); and the report plus the
client-side harvest handoff (13.6).

The governing rule (VISION Principle 9): kaleidoscope is
domain-agnostic.  It dispatches, tracks, and caches; it
never interprets what a run computed.  The wingbeat's
`detail` string is recorded verbatim and never parsed;
all domain harvest is client-side (13.6).

### Sections

This file is the index of `13-flight-dispatch/`; the subsections live
there, one per file.

| # | Section | Design |
| --- | --- | --- |
| 13.1 | [Data model and flight.toml][13.1] | 6.2.1 |
| 13.2 | [Wingbeat protocol and ImagoWingbeat][13.2] | 6.2.2 |
| 13.3 | [Workspace paths, ids, status.toml][13.3] | 6.2.4 |
| 13.4 | [Cache hit-test][13.4] | 6.2.5 |
| 13.5 | [Dispatch driver][13.5] | 6.2.3 |
| 13.6 | [Report and client-side harvest][13.6] | 6.2.6 |
| 13.7 | [Cluster dispatch configuration][13.7] | 6.2.11 |
| 13.8 | [Scratch reclamation][13.8] | 6.2.12 |

[13.1]: 13-flight-dispatch/01-data-model.md
[13.2]: 13-flight-dispatch/02-wingbeat-protocol.md
[13.3]: 13-flight-dispatch/03-workspace-paths.md
[13.4]: 13-flight-dispatch/04-cache-hit-test.md
[13.5]: 13-flight-dispatch/05-dispatch-driver.md
[13.6]: 13-flight-dispatch/06-report-and-harvest.md
[13.7]: 13-flight-dispatch/07-cluster-dispatch-config.md
[13.8]: 13-flight-dispatch/08-scratch-reclamation.md

