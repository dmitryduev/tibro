# tibro

*Orbit, in a mirror: from what the antennas measured back to where the spacecraft was.*

tibro does orbit determination on top of [doppio](https://github.com/dmitryduev/doppio): it fits a
spacecraft trajectory to Doppler and to near-field VLBI delays. In a simulated five days of tracking
JUICE in cruise, 0.4 au away and sitting on the celestial equator, five daily Doppler passes leave
its place on the sky known to 93 x 1.5 km (1 sigma; Doppler at 2 mHz a minute, each pass with its
own unknown offset of 2 mHz; 31 km without that offset). Four VLBI points at 1 mas turn that into
0.33 x 0.29 km. From 59 million km, those 93 km subtend the angle of a one-euro coin seen from
15 km; the 0.33 km, that of the same coin seen from 4200 km.

![tibro play: the error ellipse of JUICE on the sky after five days, Doppler only on the left, with VLBI on the right](docs/img/end.svg)

*`tibro play`, at the end of the five days. Left: the Doppler-only ellipse, a needle 186 km long
pointing north. Right: the same sky zoomed about 290 times, after four VLBI points. Below: both
semi-major axes against time on a log scale, and the post-fit residuals. It is a terminal.*

| ![just before the second VLBI point](docs/img/before.svg) | ![just after it](docs/img/after.svg) |
|---|---|
| 30 hours in, before the second VLBI point: 49 km with one, 4258 km without | Half an hour later the point is in: 1.9 km, 22 times down from the 43 km just before it (the step on the strip below) |

Why Doppler has trouble there: it measures velocity along the line of sight, and it gets the
declination from the daily swing of the antenna, with a sensitivity that goes as the sine of the
declination. On the equator that is zero, and the ellipse is a needle along declination. VLBI
measures angles, both of them if its baselines run both ways (Yebes to Hartebeesthoek is the
north-south one here). This is why deep-space navigation has delta-DOR; here the VLBI observable is
doppio's near-field delay, used directly, with its analytic Jacobian.

In 2013 I pitched this as a research programme: orbit determination from phase-referenced VLBI with
a near-field delay model, combined with Doppler, with a Kalman filter. doppio now has the pieces the
pitch assumed. tibro is the rest, thirteen years late and one evening long.

## Fit your own tracking data

```
pip install tibro                 # the program and a small Python module; or: uv tool install tibro
tibro fit job.json                # writes out/job.json
tibro play out/job.json           # and plays it
```

```python
import tibro
job = tibro.Job.load("job.json")  # or tibro.Job(...), with the measurements in it as arrays
solution = tibro.fit(job)         # a tibro.Solution: verdict, estimate, sigmas, residuals
tibro.play(solution)              # the same screen
```

A job says where the a priori orbit is (an SPK kernel, an ESA mission by name, a Horizons table, an
OEM file) and what was measured:

* Doppler, two-way or three-way: DSN orbit data files, PRIDE frequency detections, or rows of
  your own;
* near-field VLBI delays, baseline by baseline;
* offsets on the sky from a reference orbit, which is what phase-referenced VLBI imaging gives.

`tibro fit --help` describes every field, and `help(tibro.Job)` says the same. Out comes the state
at the epoch, a scale of the radiation pressure and one constant offset per input of Doppler and
of sky offsets, with formal sigmas and their covariance, the residuals row by row, and the history
of the filter, which is what `tibro play` plays.

![tibro play on a fit of real data: the formal error ellipse of Mars Express on the sky, the a priori at the crosshair](docs/img/fit.svg)

*`tibro play` on real data: the pass of Mars Express [fitted below](#and-on-real-data). The
crosshair is the orbit the fit started from, the dot its estimate 616 m away, the ellipse 351 m
by 1.8 m: one station's Doppler pins one direction on the sky and not the other.*

The fit passes a verdict on itself. If the residuals of an input scatter by more than 1.5 times
the noise they were weighted with, tibro says NOT A FIT and exits with code 2 (in Python it raises
`tibro.NotAFit`): the estimate and its sigmas then mean nothing. The verdict catches a model that
has failed, not one that is slightly wrong, and the sigmas are formal in either case.

tibro reduces no VLBI data: a delay or a sky offset is a number something else measured, and the
job carries it. One job runs from a clean checkout, six minutes of Mars Express seen from
Hartebeesthoek:

```
tibro fit examples/gr035-ht.json  # the first run fetches 127 MB into doppio's data store
```

## Try it

```
git clone https://github.com/dmitryduev/tibro && cd tibro
cargo run --release -- sim                          # simulate, solve with and without VLBI: 1 s
cargo run --release -- play out/juice-cruise.json   # watch the ellipse collapse
cargo run --release -- sweep                        # where VLBI helps, and where it does not
cargo run --release -- qualify                      # the checks: 2 min
```

You need Rust 1.92 or later, a C compiler (one dependency of the downloader wants it) and access to
GitHub and crates.io, where cargo gets doppio and the rest. The first run fetches the planetary
ephemeris DE440s (32.7 MB, from NAIF or, failing that, JPL's SSD server) into doppio's data store,
`~/.doppio` or wherever `DOPPIO_DATA` points; with `DOPPIO_OFFLINE=1` nothing touches the network.
`qualify --referee` adds a referee in Python and wants [`uv`](https://docs.astral.sh/uv/) for it,
which goes to PyPI: the first time to fetch numpy, scipy and jplephem, on later runs to ask for
newer ones, and the referee counts as failed if it cannot (the first time uv also downloads a
Python, from its own release server or GitHub, if it finds none of 3.10 or later); with
`DOPPIO_OFFLINE=1` it is told to use what it has. The times are my laptop's, after the build. In
`play`: space plays and pauses, the arrows step, `+` and `-` change the speed, `q` quits. No data
are needed to play the solution in the repository: `cargo run -- play fixtures/juice-cruise.json`.
With the wheel installed, read `tibro` for `cargo run --release --`.

Some of what `sim` prints:

```
JUICE in cruise, 0.4 au out on the celestial equator: 5 Doppler passes, 4 VLBI points
noise: Doppler 2 mHz per 60 s point, 2 mHz per-pass offset; VLBI point 0.98 x 1.10 mas (east, north)
Doppler only     3064 Doppler,  0 delays, 4 iterations: sky ellipse 93.1070 x 1.5384 km at PA 1.3 deg, line of sight 201.7910 km ...
Doppler + VLBI   3064 Doppler,  8 delays, 3 iterations: sky ellipse 0.3279 x 0.2901 km at PA 23.8 deg, line of sight 25.4360 km ...
```

The ellipse is two directions out of three. Along the third, the line of sight, the position is
known to 202 km with Doppler alone and to 25 km with VLBI, where that is 80 times worse than
across it: nothing here measures range.

## What is in it

| | |
|---|---|
| a propagator | point masses from DE440s, the Earth's J2, a cannonball radiation pressure; Dormand-Prince 5(4) with the state-transition matrix alongside. The arc it returns is a doppio `Worldline`, so every doppio observable works on it |
| partials | of the two/three-way Doppler (new) and of the near-field delay (doppio's own Jacobian), chained with the transition matrix |
| two estimators | batch least squares with an a priori, and a sequential square-root information filter |
| a simulation | truth orbits started from JPL Horizons states, real antennas, noise, and a sweep over geometries |
| a fit of measured data | `tibro fit`: Doppler (DSN orbit data files, PRIDE detections) against doppio's Doppler pipeline, VLBI delays and sky offsets, with a verdict on its own residuals; `import tibro` for scripts |
| a screen | the one above, for the simulation and for a fit |
| a qualification | `tibro qualify`: the checks, and with `--referee` a referee in Python that shares no code |

Estimated: position and velocity at the epoch, a scale of the radiation pressure, and one Doppler
offset per pass. doppio is a pinned git dependency and is not touched.

## Is the collapse real

It depends on where you look, so I asked the code before choosing the scenario. `tibro sweep`, the
1-sigma ellipse on the sky at the end of the arc, in km:

| target | declination | arc | Doppler only | with VLBI | gain |
|---|---|---|---|---|---|
| JUICE, Nov 2026, 0.37 au | +0.3 | 0.5 d | 9112 x 114 * | 5.76 x 0.834 | 1583 |
| JUICE, Nov 2026, 0.37 au | +0.2 | 1 d | 8782 x 118 * | 14.0 x 1.86 | 629 |
| JUICE, Nov 2026, 0.38 au | -0.1 | 3 d | 556 x 2.64 | 0.432 x 0.316 | 1285 |
| JUICE, Nov 2026, 0.40 au | -0.5 | 5 d | 93.1 x 1.54 | 0.328 x 0.290 | 284 |
| JUICE, Feb 2027, 0.555 au | -7.5 | 3 d | 14.2 x 7.16 | 0.360 x 0.305 | 39.5 |
| JUICE, Feb 2027, 0.56 au | -6.5 | 10 d | 5.09 x 1.41 | 0.369 x 0.283 | 14 |
| JUICE, Feb 2027, 0.60 au | -2.5 | 30 d | 3.15 x 0.538 | 0.404 x 0.282 | 7.8 |
| ESCAPADE Blue, Feb 2027, 0.39 au | +27.0 | 3 d | 7.57 x 1.37 | 0.322 x 0.238 | 23.5 |
| ESCAPADE Blue, Feb 2027, 0.44 au | +25.9 | 10 d | 3.26 x 0.515 | 0.286 x 0.204 | 11 |
| Europa Clipper, Feb 2027, 0.89 au | +26.3 | 3 d | 20.2 x 3.15 | 0.742 x 0.545 | 27 |
| Europa Clipper, Feb 2027, 1.01 au | +25.7 | 10 d | 11.3 x 1.17 | 0.658 x 0.463 | 17 |
| ExoMars TGO, Oct 2016, 1.08 au | -26.1 | 3 d | 19.0 x 5.15 | 1.03 x 0.682 | 18.5 |
| ExoMars TGO, Oct 2016, 1.13 au | -25.5 | 10 d | 5.91 x 1.86 | 0.796 x 0.522 | 7.4 |
| Mars Express in orbit, Dec 2013, 1.415 au | -1.7 | 1 d | 0.00342 x 0.000050 | 0.00342 x 0.000050 | 1.0 |
| Mars Express in orbit, Dec 2013, 1.395 au | -2.0 | 3 d | 0.000688 x 0.000020 | 0.000688 x 0.000020 | 1.0 |

On the equator: three orders of magnitude after three days, 284 times after five. JUICE in
February 2027, 7.5 to 2.5 degrees south of it: 39.5 times after 3 days, 8 after 30, because the
dynamics of a longer arc do for Doppler what the geometry does not. At 26 degrees: 7 to 27 times.
For an orbiter: nothing at all for the orbit about the planet, which the dynamics pin down to
metres on paper. What VLBI would give there is the position of the planet itself, and tibro does
not estimate that.

Two things that table hides, and `tibro sweep` prints. The starred rows are mostly the a priori I
put in, not the data: one pass from one station measures the declination worse than that. And
off the equator most of the gain comes from one assumption, that every Doppler pass carries its own
constant offset, 2 mHz at 1 sigma. Take the offset away and VLBI gains 95 on the equator, not 284,
and 1.9 at 26 degrees, not 11. Where Doppler is geometrically strong and its passes are tied to each
other, a milliarcsecond of VLBI is worth a factor of two. The noise was fixed before the sweep was
run; the reasons for each number are in
[the notes](docs/NOTES.md#the-scenario-and-where-vlbi-helps).

## How it was checked

Every result in the tables and captions of this page is printed by `tibro qualify` (the scipy row
and the two p-values by `qualify --referee`), `tibro sweep`, `tibro sim`, `tibro fit`, `tibro mex`
or `tibro play`, or is arithmetic on those (the zoom of 290 is the ratio of the two north-south
extents the screen prints). One is not on any screen: the 43 km under the third picture is a frame
of the file `sim` writes. Two of the second real pass are arithmetic on the file `fit` writes,
spelled out in the notes: its 315 km and its 75 mHz.

| what | against | result |
|---|---|---|
| propagator, two-body mode | doppio's Kepler propagator, 30 days | 1.4e-14 |
| propagator, 5 days of JUICE | JPL Horizons | 4.6 km with gravity alone, 0.64 km with one fitted radiation-pressure scale |
| propagator, 7 days of Europa Clipper | JPL Horizons | 24 m with one fitted scale |
| propagator, Clipper's Earth fly-by, 3231 km up | JPL Horizons | within 0.27 km over 24 hours; 26 km without the Earth's J2 |
| 5 days of JUICE about the Sun and about the barycentre | each other | 0.35 mm |
| the same forces | scipy's DOP853 on jplephem | within 7 mm per coordinate over 5 days |
| state-transition matrix | central differences | 4e-8 in cruise, 1.4e-7 on a Mars orbiter |
| Doppler partials | central differences through doppio | 1.5e-7 |
| near-field delay partials | central differences through doppio | 2.3e-8 |
| batch against sequential | each other | 3e-12 of a sigma |
| the filter a third of the way through | a batch solve of that third | 3e-11 of a sigma |
| the row of `tibro sweep` for this arc | the ellipses of the two fits | 1.3e-4 and 2e-7 |
| the sweep's "no offset" | the same normal equations without the offset columns | 9e-14 |
| consistency over 200 noise realisations | chi-square with 6 degrees of freedom | means 6.08 and 5.54 for 6; Kolmogorov-Smirnov p = 0.725 and 0.300 |
| the sky ellipse, each axis, over the same 200 | the estimate propagated again to the end of the arc, minus the truth | squared error over variance 1.02 and 0.97 (Doppler only) and 0.98 and 0.96 (with VLBI), for 1 |
| the line of sight, over the same 200 | the same | 0.93 and 0.86, for 1 |
| the velocity along east, north and the line of sight, over the same 200 | the same | 0.91, 0.97 and 1.03 (Doppler only) and 0.84, 1.00 and 1.04 (with VLBI), for 1 |
| post-fit Doppler residuals | the noise that went in | rms 0.9993 of it, lag-1 autocorrelation -0.003 |

The 0.64 km is honest work by a wrong model: what is left after the fit is a steady push across the
Sun line, a seventh of the radiation pressure itself, which a sphere cannot produce and tilted
solar arrays can (my reading; the table does not say). And the checks were themselves checked: of
the first thirteen bugs planted on purpose, five were not caught by a check of their own (two passed
everything); the list, what catches each one now, and what nothing checks, are in
[the notes](docs/NOTES.md#the-checks).

## And on real data

One real pass: Mars Express at DSS-63 on 2013-12-29, 3.6 hours of two-way Doppler ending in the
fly-by of Phobos. The orbit data file is public (the notes say where); it goes into `examples/`.

```
tibro fit examples/gr035-odf.json                          # the pass before the fly-by, as a job
tibro mex --odf examples/m00odf0l1a_odf_133630350_00.dat   # what that fit stands on, and the fit again
```

The first run of `mex` fetches about 140 MB of kernels (the two orbits of Mars Express and the
moons of Mars), and the Earth-orientation and media files doppio wants for those days; a later run
asks for a fresh Earth-orientation file, unless `DOPPIO_OFFLINE=1`.

* Propagated from the state of the precise orbit of the Royal Observatory of Belgium (ROB), with
  Mars to degree 20, Phobos and one fitted radiation-pressure scale, tibro stays within 0.3 m of
  that orbit for 3.8 hours.
* Through doppio's Doppler pipeline the ROB kernel gives doppio's published residuals, +1.0512 mHz
  in the mean and 3.3586 mHz of scatter, to the last digit. With tibro's propagation in its place:
  +1.09 and 3.24 with the Mars-system GM of DE430 in the place of Mars's (a preset: with it the
  0.3 m above is 0.11 m, as if that orbit had been computed with it), +1.25 and 3.39 with the one
  on the label of the gravity field. The gate, 0.1 mHz from the ROB numbers before the fly-by, is
  passed with the DE430 value and missed by 0.024 mHz with the label's.
* Fitted from the ESOC operational orbit, the pass before the fly-by goes from a trend of -3.5 mHz
  an hour to none, and its residuals end at 0.97 of the noise they were weighted with: a fit, by
  its own verdict. At mid-arc two directions come out with formal sigmas of a metre or less: the
  line of sight (1.0 m) and one direction on the sky (0.4 m), and the estimate is 0.4 m and 0.2 m
  from the ROB orbit there. Formal: the weights assume white noise, which these data are not, and
  the ESOC orbit was already within a metre of ROB in both. The third direction, the orbit turned
  about the line of sight, is not known: the fit moved the spacecraft 2 km along it and ended
  1.5 km from the ROB orbit, further away than it started.
* The next pass of the same file goes through pericentre, 315 km above Mars
  (`examples/gr035-pass2.json`). The same command converges on it in three iterations and reports
  an ellipse of 367 m by 0.2 m. Its residuals scatter by 4.61 times their noise, 75 mHz around
  pericentre: NOT A FIT, exit code 2. The force model that stays within 0.3 m of a precise orbit
  at apocentre does not hold down there, and only the verdict says so.
* The first pass together with six minutes of the same carrier at Hartebeesthoek, PRIDE detections
  on a three-way link (`examples/gr035-joint.json`): the two stations come out 4.18 +- 0.31 mHz
  apart. doppio's own analysis of that experiment has Hartebeesthoek 4.1 mHz off.
* The first pass with VLBI: the 26 positions of that session that fall inside it, read off Fig. 14
  of Duev et al. (2016) and taken as offsets on the sky from the ESOC orbit, each component with a
  constant of its own (`examples/gr035-sky.json`). The direction the Doppler left at 0.70 of its a priori
  comes down to 0.12 of it, 204 m, and the fit now stays 0.17 km from the ESOC orbit where the
  Doppler alone went 2.1 km. Formal, from points digitised off a figure, and on one assumption:
  the figure gives displacements from the a priori position of the correlation, and that this was
  the ESOC orbit of the job is not recorded. The fit follows the orbit it is told. Without the
  constants (`examples/gr035-sky-pinned.json`) it would be 0.02, and it is NOT A FIT, the
  declinations at 3.87 times their noise: the milliarcsecond those points have in common is not
  the orbit of the spacecraft about Mars.

So this pass pins two directions out of three to a formal metre and leaves the third hardly better
known than before (0.70 of its a priori sigma). That was the pitch. What is reproduced here is
doppio's published residuals, and none of it is an independent test; the
[notes](docs/NOTES.md#the-mars-express-appendix) say why.

## Before you rely on it

* The headline is a simulation twin. The estimator's dynamics are exactly those of the truth, the
  noise is white apart from one offset per pass, and there are no troposphere, ionosphere,
  station, Earth orientation or frame-tie errors. Real Doppler is not white and real spacecraft
  are not cannonballs.
* No ranging. In the headline scenario the line of sight stays at 25 km with VLBI (202 km
  without).
* The force model is good to between 24 m and 2 km over a week or two against the cruise
  trajectories the missions publish, once a radiation-pressure scale is fitted to each arc. No
  relativity in the dynamics, no manoeuvres, no process noise.
* On the very arc of the headline that model is 0.64 km off after five days. Fitted to noise-free
  tracking of the mission's own trajectory, the estimate ends 0.66 km from it on the sky, 2.3
  formal sigma across the ellipse, and 66.5 km along the line of sight, 2.6 sigma. On real JUICE data
  this estimator would be limited by its force model, not by the noise, and the line of sight is
  where it is weakest.
* The gain depends on what Doppler is assumed to suffer from pass to pass (above). That number is a
  choice, not a measurement.
* Not estimated: station positions, media, clocks beyond the Doppler offsets, calibrator positions,
  the planetary ephemeris, any gravity field.
* The filter estimates the state at the epoch and has no process noise. It reaches the batch
  solution one observation at a time and cannot do more than that.
* `tibro fit` is that estimator pointed at real data, and no more: no drag, no manoeuvres,
  nothing empirical to absorb what the force model lacks. Its dynamics were compared with a real
  orbit on one arc of 3.8 hours. Anywhere else the verdict is the only guard, and it catches
  gross failure, not small error. It reduces no VLBI data: delays and sky offsets come from
  something else, and are weighted as white noise per point.
* A one-day estimator does not match agency orbit determination, and does not try. The full list is
  in [the notes](docs/NOTES.md#limits).

Written in an evening with an AI coding assistant. What keeps it honest is `tibro qualify`, and
the reviewers, AI as well, who were told to break it.

## Prior art

The estimator is textbook (Tapley, Schutz and Born; Bierman) and open implementations exist: Tudat,
Orekit, GMAT, and in Rust, Nyx. tibro contains no code from any of them. Orbit determination on the
Mars Express fly-by of Phobos of 2013-12-29 has been done, and far more fully than here: an EPSC
2026 abstract (Sánchez Rodríguez et al., [EPSC2026-166](https://doi.org/10.5194/epsc2026-166))
reports the trajectory of Mars Express and the GM of Phobos from the closed-loop Doppler and from
PRIDE open-loop Doppler, with Tudat, the latter as the first end-to-end orbit estimation of a
planetary mission from PRIDE data. What is particular here is the combination: pure Rust on
doppio's observables, the near-field VLBI delay as a direct observable with an analytic Jacobian,
and a terminal you can watch it in.

## Credits

doppio does the physics of the observables. DE440s is JPL's (Park et al. 2021), the truth orbits
start from JPL Horizons, the antennas come from doppio's catalogue. The real tracking data are the
DSN's, from NASA's Planetary Data System, and PRIDE's, from doppio's repository and from Fig. 14 of
Duev et al. (2016). Everything, with the papers behind the methods: [REFERENCES.md](REFERENCES.md).
The code is MIT; the data in `fixtures/` keep their sources' terms.
