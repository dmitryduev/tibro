# What comes from where

## Software

* **doppio** (Dmitry Duev, MIT), <https://github.com/dmitryduev/doppio>, pinned at commit `c5abcd5`:
  the Doppler and near-field delay models, the near-field Jacobian, the SPK reader, the station
  catalogue, Earth rotation, the data store. Its own sources are in its `REFERENCES.md`.
* `src/svg.rs` is adapted from `crates/doppio-tui/src/export.rs` of doppio, and the theme, the
  Braille canvas, `put`, `fit` and `panel` of `src/screen.rs` from its `theme.rs` and `draw.rs`
  (same author, MIT).
* The referee runs on numpy (BSD-3-Clause), scipy (BSD-3-Clause) and jplephem (Brandon Rhodes,
  MIT), fetched by `uv` when `--referee` asks for it; none of them is in this repository.
* The wheel is built by maturin (PyO3 project, MIT or Apache-2.0); the layout of a program with a
  Python module beside it is the one ruff ships with. No code of either is in this repository.
* No code from Tudat or Nyx.

## Data in this repository

* `fixtures/horizons/*.txt`: state vectors of JUICE, ESCAPADE Blue, Europa Clipper, ExoMars TGO and
  Mars Express from JPL Horizons (Giorgini et al., JPL Solar System Dynamics), thinned; details and
  what was changed in `fixtures/horizons/README.md`. The trajectories are those the missions (ESA,
  NASA) deliver to Horizons.
* `fixtures/gravity/jgmro_120f_deg20.tab`: the head, to degree and order 20, of the Mars gravity field JGMRO_120F
  (MRO120F), Konopliv, A. S., Park, R. S., Rivoldini, A., et al. 2020, Geophys. Res. Lett. 47,
  e2020GL090568; NASA PDS Geosciences Node, data set MRO-M-RSS-5-SDP-V1.0. Details in
  `fixtures/gravity/README.md`.
* `fixtures/gr035/Fdets.mex2013.12.28.Ht.flyby.r2i.txt`: PRIDE frequency detections of Mars
  Express at Hartebeesthoek during EVN experiment GR035 (Duev et al. 2016, below), a copy of the
  file doppio publishes in its repository under its MIT licence. `fixtures/gr035/ramp-dss63.txt`:
  the uplink frequency of DSS-63 that day, written out from the DSN orbit data file named below
  (NASA PDS Geosciences Node). The sky offsets inside `examples/gr035-sky.json` and
  `examples/gr035-sky-pinned.json`: the phase-referenced positions of Mars Express of Fig. 14 of
  Duev et al. 2016 (below), as doppio's repository has them, read off the figure. Details in
  `fixtures/gr035/README.md`.
* `fixtures/juice-cruise.json`, `fixtures/gr035-ht.json`, `docs/img/*.svg`, `tests/snapshots/*`:
  written by `tibro sim`, `tibro fit` and `tibro play` (and the tests) from the above;
  `docs/img/fit.svg` from a fit of that orbit data file. Nothing else external.

## Data fetched at run time (not in this repository)

* **DE440s** (32.7 MB), the planetary ephemeris: Park, R. S., Folkner, W. M., Williams, J. G. &
  Boggs, D. H. 2021, AJ 161, 105; from NAIF, <https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/>
  (or, failing that, JPL's SSD server). doppio's data store fetches it once into `~/.doppio` (or
  `$DOPPIO_DATA`).
* For `tibro fit` on the examples and for the Mars Express appendix, through doppio's store: the
  ROB (appendix only) and ESOC orbits of Mars Express ("ESA SPICE Service, Mars Express Operational SPICE Kernel Dataset,
  https://doi.org/10.5270/esa-trn5vp1", the line that service asks for), `mar099s.bsp` (NAIF), and
  the Earth orientation and media files doppio fetches (their sources are in its `REFERENCES.md`).
  The position of DSS-63 goes back to DSN 810-005, module 301 (Rev. P, Table 2), through doppio's
  verification of this experiment. And one DSN orbit data file of Mars Express from the NASA PDS
  Geosciences Node (`tibro mex` prints its URL): data set `MEX-X-MRS-1/2/3-EXT4-3648-V1.0` by the
  file's own label, in the archive volume `mex-m-mrs-1_2_3-ext4-v1`.

## Methods

* Dormand, J. R. & Prince, P. J. 1980, J. Comput. Appl. Math. 6, 19: the integrator.
* Montenbruck, O. & Gill, E. 2000, Satellite Orbits (Springer): Cunningham's recursion for the
  harmonics, the variational equations.
* Tapley, B. D., Schutz, B. E. & Born, G. H. 2004, Statistical Orbit Determination (Elsevier): the
  batch processor.
* Bierman, G. J. 1977, Factorization Methods for Discrete Sequential Estimation (Academic Press):
  the square-root information filter.
* Duev, D. A., et al. 2012, A&A 541, A43: the near-field VLBI delay and its Jacobian (in doppio).
* Duev, D. A., et al. 2016, A&A 593, A34: the Mars Express fly-by of Phobos observed with PRIDE;
  the 1 mas used for VLBI here is the size of the offset of its positions, and the positions of
  its Fig. 14 are the sky offsets of the real VLBI case.
* Moyer, T. D. 2000, Formulation for Observed and Computed Values of Deep Space Network Data Types
  for Navigation (JPL): the Doppler formulation doppio follows.
* Thornton, C. L. & Border, J. S. 2003, Radiometric Tracking Techniques for Deep-Space Navigation
  (JPL DESCANSO): why Doppler is weak in declination near the celestial equator.
* Rosenblatt, P., et al. 2008, Planet. Space Sci. 56, 1043: the ROB orbits of Mars Express.
* Seidelmann, P. K., et al. 2002, Cel. Mech. Dyn. Astron. 82, 83: the IAU 2000 pole and prime
  meridian of Mars (`src/mars.rs`).
* Through doppio, which the simulated stations and their Earth rotation run on: Petit, G. & Luzum,
  B. (eds.) 2010, IERS Conventions (2010), IERS Technical Note 36 (doppio's routines derive from
  the software of the Conventions: its `LICENSE-IERS-CONVENTIONS`); Altamimi, Z., et al. 2023,
  J. Geod. 97, 47 (ITRF2020, the positions of the VLBI stations; Cebreros and Malargüe are rows of
  doppio's legacy catalogue); Desai, S. D. & Sibois, A. E. 2016, J. Geophys. Res. Solid Earth 121,
  5237 (sub-daily Earth orientation).

## Done before

* Sánchez Rodríguez, A., Dirkx, D., Bocanegra, T., Molera Calvés, G., Cimò, G., Fayolle, S.,
  Gisolfi, L., Gurvits, L. I. & LeMaistre, S. 2026, "Orbit determination and error quantification
  of planetary missions using PRIDE open-loop Doppler data: Application to the Mars Express flyby
  of Phobos", Europlanet Science Congress 2026, EPSC2026-166,
  <https://doi.org/10.5194/epsc2026-166>: orbit determination and the GM of Phobos for the fly-by
  the appendix takes its DSN pass from, from closed-loop and PRIDE open-loop Doppler, with Tudat.
  The appendix compares nothing with it and contains none of its code.
