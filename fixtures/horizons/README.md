# Horizons vector tables

Geocentric states (ICRF, TDB, km and km/s) of five spacecraft, in seven tables, from the
[JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) system, fetched through its API on the dates in
each header and thinned: every row kept is a row of the original table, verbatim; the header is
verbatim but for the `Step-size` line (and, where a table was also cut in time, the `Start time` and
`Stop time` lines), which say what was done; the explanatory footer after `$$EOE` is cut.

| file | spacecraft | span (TDB) | rows kept |
|---|---|---|---|
| `juice_2026-11-21.txt` | JUICE (ESA) | 2026-11-21 to 11-26 | hourly, of 1 min |
| `juice_2027-02-13.txt` | JUICE (ESA) | 2027-02-13 to 03-30 | 6-hourly, of 4 min |
| `escapade_blue_2027-02-27.txt` | ESCAPADE Blue (NASA) | 2027-02-27 to 03-13 | 2-hourly, of 30 min |
| `europa_clipper_2027-02-27.txt` | Europa Clipper (NASA) | 2027-02-27 to 03-13 | 2-hourly, of 30 min |
| `tgo_2016-10-03.txt` | ExoMars Trace Gas Orbiter (ESA/Roscosmos) | 2016-10-03 to 10-17 | 2-hourly, of 30 min |
| `mars_express_2013-12-26.txt` | Mars Express (ESA) | 2013-12-26 to 12-31 | hourly, of 1 min |
| `europa_clipper_2026-12-03.txt` | Europa Clipper (NASA) | 2026-12-03 08:00 to 12-04 08:00, its Earth fly-by | every 5 min, of 1 min |

What they are for: the first row of a table is where a simulated truth orbit starts, and for all
but Mars Express the rest, up to the span replayed, is what the propagator is compared with
(`tibro qualify`); the Mars Express table only starts the orbiter of the sweep and of one check of
the derivatives. The 2026 and 2027 tables were predictions when fetched; Horizons revises them as
the missions deliver new trajectories, which is why they are frozen here.

Credit: Giorgini, J. D. et al., JPL Solar System Dynamics Group, Horizons On-Line Ephemeris System;
the trajectories are those the missions (ESA, NASA) deliver to it, named in each header as `{source: ...}`.
Horizons output states no licence; JPL asks for the credit above.
