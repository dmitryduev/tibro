# GR035: Mars Express, 2013-12-29

Tracking data of EVN experiment GR035 (the fly-by of Phobos; Duev et al. 2016, A&A 593, A34), for
`tibro fit examples/gr035-ht.json`, the test that runs it and the solution it wrote
(`fixtures/gr035-ht.json`).

`Fdets.mex2013.12.28.Ht.flyby.r2i.txt`: PRIDE frequency detections of the carrier of Mars Express
at the 15 m antenna of Hartebeesthoek (Ht), 658 rows at 1 s, received 07:04:00 to 07:24:57 UTC.
A copy, byte for byte, of `crates/doppio-io/tests/data/Fdets.mex2013.12.28.Ht.flyby.r2i.txt` of
[doppio](https://github.com/dmitryduev/doppio) at the commit this repository pins (`c5abcd5`), where
it is published under doppio's MIT licence; sha256
`9b472c0ff7f62ce78a756a1fec7cfc6a602f7af7e38813d183a6c67075677674`. Format: four
header lines (the base frequency is in the second), then UTC at mid-window, signal-to-noise,
spectral maximum, detected frequency relative to the base [Hz], Doppler noise [Hz].

`ramp-dss63.txt`: the frequency DSS-63 (Robledo, 70 m) transmitted to the spacecraft that day, as
27 linear segments. Derived, not copied: it is the ramp group of station 63 of the DSN Orbit Data
File `m00odf0l1a_odf_133630350_00.dat` (Mars Express radio science, NASA Planetary Data System,
Geosciences Node,
<https://pds-geosciences.wustl.edu/mex/mex-m-mrs-1_2_3-ext4-v1/mexmrs_3648/data/level1a/closed_loop/dsn/odf/m00odf0l1a_odf_133630350_00.dat>),
read with doppio and written out one segment per line; read back, it is the same history to the
last bit (a test compares a fit with the table and with the file). The label of the data set
states no terms of use. The group does not say when the transmitter was radiating: the jobs give
the coherent arc.

The sky offsets inside `examples/gr035-sky.json` and `examples/gr035-sky-pinned.json`: the 150
points in right ascension (times the cosine of the declination) and 165 in declination of
`crates/doppio-validate/tests/data/gr035/fig14_digitized.csv` of doppio at the same commit, which
were read there off Fig. 14 of Duev et al. (2016): the phase-referenced position of Mars Express
minus its a priori position, in mas. That file gives its accuracy as 0.03 mas and 2 minutes, with
overlapping markers split by a heuristic. The time column (hours from 2013-12-28 00:00 UTC) is
written here as UTC to the second; the values are the file's. The weights of the two jobs, 0.15
and 0.34 mas, are the scatter of the points of 2013-12-29 01:00 to 14:30 UTC about their means, as
doppio's `docs/verification/gr035_offsets.md` gives it.

The orbit data file itself is not in this repository: five of the six jobs in `examples/` want it
beside them.
