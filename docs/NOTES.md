# tibro: the notes

Everything the [README](../README.md) left out: what is modelled, how the scenario was chosen, what
each check is a check against, what is not checked, how measured data are fitted, the limits, and
who did it before.

Every result here was printed by `tibro qualify` (its section 4 by `qualify --referee`),
`tibro sweep`, `tibro sim`, `tibro fit`, `tibro mex` or `tibro play` (release build, DE440s,
2026-12-04), is in a file they write, or follows from those by arithmetic, unless the sentence says
it is an estimate, somebody else's, or read off a table in `fixtures/`. Three kinds of number are
history and no shipped command prints them: the two mutation tables with the paragraphs under them
(builds broken on purpose: make the change of a row and run `tibro qualify` or `cargo test`), the
timings, and the step lengths of the fits.

## What is in the box

| module | what |
|---|---|
| `force` | point masses from one ephemeris, spherical harmonics of a body (Cunningham), cannonball SRP |
| `prop` | Dormand-Prince 5(4) over state, state-transition matrix and SRP sensitivity; the arc as a doppio `Worldline` |
| `obs` | doppio's Doppler and near-field delay as observables, and a sky offset, with partials |
| `est`, `linalg` | batch least squares and a sequential square-root information filter |
| `sim` | truth orbits, stations, noise, the two solutions, the sweep |
| `qualify`, `referee/referee.py` | the checks, and the Python that redoes three of them |
| `fit` | measured Doppler, delays and sky offsets from a job: which rows, the fit, its verdict, the solution |
| `screen` | plays a solution file in the terminal |
| `mars`, `mex` | the Mars Express appendix |
| `python/tibro` | the job and the solution as Python objects over the program, in the same wheel |

doppio is a pinned git dependency (`c5abcd5`) and is not modified.

## The model

**Estimated.** The state of the spacecraft at the epoch (position and velocity, ICRF axes, TDB,
relative to the solar-system barycentre for a cruise and to the planet for an orbiter), one scale
factor of the solar radiation pressure, and one constant Doppler offset per tracking pass (in a
fit of measured data: per Doppler input, and one constant per input of sky offsets). The a priori
covariance is diagonal in these.

**Forces.** Newtonian point masses: the eleven bodies of doppio's light-time model (the Sun, the
Earth, the Moon and the barycentres of the other eight planetary systems), positions from DE440s,
GMs from NAIF's `gm_de440.tpc` (compiled into doppio). The Earth's J2, with the pole frozen at the
epoch of the arc. Solar radiation pressure as a cannonball: an inverse-square term pointing away
from the Sun, `scale * C_r (A/m) (S/c) au^2 / r^2`, of which the scale is estimated. Nothing else:
no relativity in the dynamics, no drag, no thermal recoil, no manoeuvres, no wheel off-loadings.

**Propagation.** Dormand-Prince 5(4), relative tolerance 1e-13 on |r| and |v|, stepping exactly
onto nodes every 600 s (10 s for the orbiter); between nodes, cubic Hermite on the stored values
and derivatives. In the cruise scenario it is the node spacing that sets the step, not the
tolerance: a build with the error control switched off writes the same solution file, byte for
byte. The 6x6 state-transition matrix and the sensitivity to the SRP scale are integrated with the
state (48 numbers). The gravity gradient is analytic for the point masses and the SRP and a central
difference of the acceleration for the harmonics.

**Observables.** Both are doppio's own functions on the propagated arc, which implements doppio's
one-method `Worldline` trait: the instantaneous two-way Doppler ratio (`three_way`), expressed as a
shift in Hz at an X-band downlink of 8419.3 MHz, and the near-field VLBI delay
(`near_field_delay`), times c. The delay is used as it is, one number per baseline and epoch: it is
not turned into a position on the sky first.

**Partials.** The delay partial is the analytic near-field Jacobian doppio already had
(`delay_partials().gradient`). The Doppler partial is new: both legs, the shift of the transponding
epoch and through it of the transmit epoch, the stations moving along their own worldlines
(their acceleration matters at about 1e-3 of the partial: row 6 of the mutation table below). The
dependence of the relativistic rate terms on the spacecraft (1e-7 of the partial, an estimate) is
neglected. Both are chained with the transition matrix at the epoch the signal left the spacecraft.

**Estimators.** Both work in parameters scaled by their a priori sigma, where the a priori is the
identity. The batch stacks `[I; H]` and triangularises it by Householder reflections; Gauss-Newton
until a step is below 1e-2 of the formal sigma in every direction (three or four iterations here;
twelve without getting there is an error). Not lower: doppio's Doppler ratio is an f64 near 1, a
computed frequency is rounded at 1e-6 Hz, and that alone moves the solution by 2e-3 sigma from one
iteration to the next (an estimate: 5e-4 of the noise of a point, over a dozen parameters). Twelve
thousand measured points raise that floor: the last steps of the fits of `examples/` are 0.003 to
0.008 of a sigma, and those of one more joint job wandered between 0.012 and 0.023 until the
twelfth iteration happened to fall below 0.01 (step lengths from a build that printed them). So the
iteration also ends when its steps are below a tenth of a sigma and no longer halve; that job now
takes four. A fit of that size is settled to a few hundredths of its formal sigma, not better. The
sequential filter is a square-root information filter (Bierman 1977): it starts from the a priori
and folds the same rows in one at a time, in time order, by Givens rotations. It estimates the
epoch state, has no process noise, and is linearised about the trajectory the batch converged to.
So it is the batch solution reached one observation at a time: their agreement checks the
arithmetic of two algorithms, not the physics. Its history is what the screen plays.

## The scenario, and where VLBI helps

The claim to test was the one from the 2013 pitch: Doppler alone leaves a long thin error ellipse
on the sky, a few VLBI points collapse it. It holds in some geometries and not in others, and how
well it holds depends on what one assumes about Doppler. So the scenario was picked from a sweep,
not asserted. `tibro sweep`:

```
1-sigma error ellipse on the sky at the end of the arc, formal (no noise drawn)
target                              dec     au  days passes VLBI         Doppler only, km     Doppler + VLBI, km      gain    VLBI pt, mas
JUICE, Nov 2026                    +0.3  0.368   0.5      1    1          9112 x      114        5.76 x    0.834    1583.2    0.98 x  1.10 *
JUICE, Nov 2026                    +0.2  0.371   1.0      1    1          8782 x      118        14.0 x     1.86     629.2    0.98 x  1.10 *
JUICE, Nov 2026                    -0.1  0.384   3.0      3    3           556 x     2.64       0.432 x    0.316    1285.4    0.98 x  1.10
JUICE, Nov 2026                    -0.5  0.397   5.0      5    4          93.1 x     1.54       0.328 x    0.290     283.9    0.98 x  1.10
JUICE, Feb 2027                    -7.5  0.555   3.0      4    4          14.2 x     7.16       0.360 x    0.305      39.5    0.99 x  1.02
JUICE, Feb 2027                    -6.5  0.555  10.0     11    4          5.09 x     1.41       0.369 x    0.283      13.8    0.98 x  1.05
JUICE, Feb 2027                    -2.5  0.599  30.0     31    4          3.15 x    0.538       0.404 x    0.282       7.8    0.98 x  1.11
ESCAPADE Blue, Feb 2027           +27.0  0.387   3.0      4    3          7.57 x     1.37       0.322 x    0.238      23.5    0.99 x  1.11
ESCAPADE Blue, Feb 2027           +25.9  0.437  10.0     11    4          3.26 x    0.515       0.286 x    0.204      11.4    0.99 x  1.11
Europa Clipper, Feb 2027          +26.3  0.892   3.0      4    3          20.2 x     3.15       0.742 x    0.545      27.3    0.99 x  1.11
Europa Clipper, Feb 2027          +25.7  1.006  10.0     11    4          11.3 x     1.17       0.658 x    0.463      17.2    0.99 x  1.11
ExoMars TGO, Oct 2016             -26.1  1.077   3.0      4    3          19.0 x     5.15        1.03 x    0.682      18.5    0.97 x  1.15
ExoMars TGO, Oct 2016             -25.5  1.129  10.0     11    4          5.91 x     1.86       0.796 x    0.522       7.4    0.97 x  1.14
Mars Express in orbit, Dec 2013    -1.7  1.415   1.0      1    1       0.00342 x 0.000050     0.00342 x 0.000050       1.0    0.98 x  1.11
Mars Express in orbit, Dec 2013    -2.0  1.395   3.0      3    3      0.000688 x 0.000020    0.000688 x 0.000020       1.0    0.98 x  1.10
* mostly the a priori (10 000 km, 10 m/s), not the data: with one ten times looser the Doppler-only semi-major axis grows by more than a tenth

the same, by the 1-sigma of the Doppler offset per pass (the table above has 2 mHz): semi-major axes in km
target                            days    offset, mHz   Doppler only    with VLBI    gain
JUICE, Nov 2026                    5.0           none           31.0        0.327    94.8
JUICE, Nov 2026                    5.0            0.2           33.8        0.328   103.1
JUICE, Nov 2026                    5.0              2           93.1        0.328   283.9
JUICE, Nov 2026                    5.0             20            211        0.328   642.9
JUICE, Feb 2027                   10.0           none           2.91        0.365     8.0
JUICE, Feb 2027                   10.0            0.2           3.06        0.366     8.4
JUICE, Feb 2027                   10.0              2           5.09        0.369    13.8
JUICE, Feb 2027                   10.0             20           14.4        0.369    38.9
ESCAPADE Blue, Feb 2027           10.0           none          0.450        0.240     1.9
ESCAPADE Blue, Feb 2027           10.0            0.2          0.549        0.252     2.2
ESCAPADE Blue, Feb 2027           10.0              2           3.26        0.286    11.4
ESCAPADE Blue, Feb 2027           10.0             20           5.99        0.295    20.3
```

The truth of each row starts from the first row of a JPL Horizons table and is propagated with
tibro's forces. One two-way Doppler pass a day from one deep-space antenna (Cebreros; Malargüe for
the southern target), a point every 60 s whenever the target is more than 10 degrees up. One VLBI
point per window in which Yebes, Hartebeesthoek and Zelenchukskaya all see it (about one a day; two
baselines from Yebes, one of them north-south), and never more than four, whatever the length of
the arc. "Gain" is the ratio of the semi-major axes.

How to read it:

* **On the celestial equator: two to three orders of magnitude.** Doppler gets the declination
  from the daily motion of the station, with a sensitivity that goes as the sine of the
  declination: the textbook weakness, and the reason deep-space navigation uses delta-DOR. At
  0.4 au and declination 0, five passes leave 93.1 x 1.54 km, and four VLBI points take that to
  0.328 x 0.290 km: 284 times. After three days it is 1285 times.
* **The one-pass rows (starred) are mostly the a priori, not the data.** One pass from one station
  hardly determines the declination: the 9112 km is mostly the 10 000 km that went in, and it
  grows when the a priori is loosened. Their "gain" is the a priori divided by VLBI.
* **JUICE in February 2027, 7.5 to 2.5 degrees south of the equator: 39.5 times at 3 days, 14 at
  10, 8 at 30.** The dynamics of a longer arc do for Doppler what the geometry does not (and the
  VLBI stays at four points).
* **At 26 degrees: 7 to 27 times** for arcs of 3 to 10 days, on these assumptions.
* **How much of that is the Doppler offset per pass: most of it, off the equator.** The second
  table solves three of the rows again with other 1-sigma values of the constant offset each pass
  is allowed. With no offset at all, ESCAPADE at +26 degrees over 10 days gains a factor 1.9 from
  VLBI, not 11; JUICE on the equator still gains 95, not 284. With 20 mHz the gains are 20 and 643.
  The offset is what stops Doppler passes from being tied to each other, and how large it really
  is for a given spacecraft and station is the number this whole comparison turns on. Where Doppler
  is geometrically strong and its passes are well tied, VLBI at 1 mas adds a factor of two.
* **An orbiter: nothing.** For Mars Express the formal Doppler-only ellipse relative to Mars is
  metres, and a VLBI point worth 1 mas (1 km at 1.4 au) adds nothing to it: the orbit about the
  planet, a revolution and a half in one pass, does the work. What VLBI could add there is the
  position of the planet, which tibro does not estimate. The metres are a statement about geometry
  with a perfect force model (a point-mass Mars, no occultations), not about a real orbiter: the
  two real orbits of Mars Express used in the appendix differ by up to 0.67 km on that day, nearly
  all of it on the plane of the sky.

The scenario of the README and of the screen is the fourth row: JUICE, five days from 2026-11-21.
Its Doppler-only ellipse does not depend on the a priori of position and velocity (the row is not
starred), but it does depend on the pass offset, as above.

The ellipse is the plane of the sky only. Along the line of sight the same two solutions are worse
(`tibro sim`): 202 km with Doppler alone, 25.4 km with VLBI. Doppler measures the rate of the range
and nothing here measures the range. On the orbiter of the appendix it is the other way round: the
line of sight is one of the two directions that pass determines.

### The noise, and why these numbers

| | value | why |
|---|---|---|
| Doppler, white | 2 mHz per 60 s point at X band (0.036 mm/s of two-way range rate, by arithmetic) | the usual order for X-band two-way Doppler at 60 s. doppio's own residuals on Mars Express at DSS-63 are 3.4 mHz at 1 s, which would average to 0.4 mHz if they were white; they are not |
| Doppler, per pass | a constant offset, 2 mHz 1-sigma, estimated | doppio's pass means on that session are about 1 mHz with the best orbit, and one station sits 4 mHz off. This is thin evidence (the 1 mHz may be orbit error at Mars, not a measurement offset), and it is the assumption that matters most: see the second table |
| VLBI | 1 mas along the projection of each baseline (58 and 119 ps on these two baselines, 89 on average), white from point to point; one point is worth 0.98 x 1.10 mas (east, north) | the size of the systematic offset of the published phase-referenced positions of Mars Express (Duev et al. 2016: about 1 mas), not their scatter of 0.15 and 0.34 mas |
| a priori | 10 000 km and 10 m/s per axis; SRP scale 1 +- 0.3 | loose in position and velocity, so that those are what the data say (true of the unstarred rows). Not loose in the other two: the Doppler-only fit leaves the SRP scale at +- 0.25 and the pass offsets between 1.0 and 1.7 mHz (the sigmas in the solution file) |

Nothing was tuned to make the ellipse collapse: the noise was fixed first, the sweep run after.

What the simulation is kind and unkind to:

* It is kind to both: the estimator's dynamics are exactly those of the truth, and there are no
  media, station-position, Earth-orientation or frame-tie errors and no process noise.
* Doppler gets a systematic (the pass offset). VLBI gets white noise at the level of a systematic:
  an error common to all four points, which is what a calibrator position or a frame tie makes,
  would not average. That case is not simulated.
* The simulated spacecraft is not JUICE in one respect that the replay below measures: its
  radiation pressure is 2.6 times what the JUICE table implies (a nominal 1.3 x 90 m2 / 5500 kg
  against a fitted 0.38 of that), and it is a perfect cannonball, which JUICE is not.

## The checks

`tibro qualify --referee` (2 min on my laptop, 26 minutes of CPU; `--seeds 20` for a quick look,
with the limits of the checks over seeds about three times wider, the two on the post-fit residuals
about twice). Sections 1 to 3 are `tibro qualify`, which asks nothing of the network once DE440s is
in the store. Section 4 comes with `--referee`: `uv` runs `referee/referee.py` and goes to PyPI for
it, the first time to fetch numpy, scipy and jplephem, on later runs to ask for newer ones: the
script pins no versions, so uv asks the index again once its cached pages expire, and the referee
counts as failed if it cannot. The first time uv also downloads a Python, from its own release
server or GitHub, if it finds none of 3.10 or later. With `DOPPIO_OFFLINE=1` uv is told to use what
it has. This transcript was made with CPython 3.15.0, numpy 2.5.5, scipy 1.18.1 and jplephem 2.24.

```
1 propagator
  two-body mode vs doppio's Kepler propagator, +-30 d of cruise, relative          1.41e-14  (limit 1.0e-12)  ok
  replay of Horizons tables from their first row (11 point masses and the Earth's J2), position error:
    target                      days    no SRP: max, end [km]    one SRP scale: scale, max, end [km]   that end: along Sun line, across, out [km]
    JUICE, Nov 2026                5        4.644,      4.644        0.382,     0.6416,     0.6416         0.0540,       0.6393,      -0.0000
    JUICE, Feb 2027               30      117.816,    117.816        0.761,    11.7002,    11.7002        -4.5238,     -10.7903,       0.0003
    ESCAPADE Blue, Feb 2027       14       27.721,     27.721        0.653,     2.1417,     2.1417        -0.0921,       2.1388,      -0.0618
    Europa Clipper, Feb 2027       7        6.890,      6.890        1.164,     0.0236,     0.0236         0.0001,       0.0235,      -0.0025
    ExoMars TGO, Oct 2016         10       10.032,     10.032        0.529,     1.0312,     1.0312        -0.0587,      -1.0117,       0.1910
    JUICE, Nov 2026: what is left, as a steady acceleration 2 x / t^2: 6.82e-9 m/s^2 at half time, 6.88e-9 at the end; the fitted radiation pressure is 4.97e-8
  JUICE, 5 d of cruise against Horizons with one fitted SRP scale, max [km]         6.42e-1  (limit 1.0e0)  ok
  Europa Clipper through its Earth fly-by of 2026-12-03 (the lowest row of the table: 3231 km up at 14.7 km/s), 24 h, Earth-centred, one fitted SRP scale: 0.2650 km from Horizons at most; without the Earth's J2: 26.317 km
  Europa Clipper, Earth fly-by, 24 h against Horizons, max [km]                     2.65e-1  (limit 5.0e-1)  ok
    and J2 is what does it: that error over the error without J2                    1.01e-2  (limit 1.0e-1)  ok
  JUICE, 5 d: integrated about the Sun against about the barycentre, position [m]    3.49e-4  (limit 1.0e-2)  ok
2 derivatives (JUICE, 5 d, full force model, real station geometry)
  transition matrix and SRP sensitivity vs central differences, relative            3.76e-8  (limit 1.0e-6)  ok
  Doppler partials vs central differences through doppio, relative                  1.53e-7  (limit 1.0e-6)  ok
  near-field delay partials vs central differences through doppio, relative         2.27e-8  (limit 1.0e-6)  ok
  the same transition matrix check on a Mars-centred orbiter, 1 d, relative         1.36e-7  (limit 1.0e-6)  ok
  axes of the sky ellipse vs doppio's light-time direction and its RA, Dec [rad]    2.68e-5  (limit 3.0e-4)  ok
3 estimator (JUICE, 5 d: 3064 Doppler points in 5 passes, 8 delays)
  the row of `tibro sweep` vs the ellipse of the fit, Doppler only: axes, relative    1.26e-4  (limit 1.0e-3)  ok
  the filter a third of the way through vs a batch solve of that third, Doppler only, in sigma   3.25e-11  (limit 1.0e-8)  ok
  batch vs sequential filter, Doppler only: estimate and sigma, in sigma           3.21e-12  (limit 1.0e-8)  ok
  the row of `tibro sweep` vs the ellipse of the fit, Doppler + VLBI: axes, relative    2.20e-7  (limit 1.0e-3)  ok
  the filter a third of the way through vs a batch solve of that third, Doppler + VLBI, in sigma   1.02e-13  (limit 1.0e-8)  ok
  batch vs sequential filter, Doppler + VLBI: estimate and sigma, in sigma         1.81e-13  (limit 1.0e-8)  ok
  the sweep's "no offset" vs normal equations without the offset columns, Doppler only: axes, relative   8.68e-14  (limit 1.0e-6)  ok
  the sweep's "no offset" vs normal equations without the offset columns, Doppler + VLBI: axes, relative   5.55e-15  (limit 1.0e-6)  ok
  Doppler only: mean squared state error in units of its covariance over 200 seeds: 6.083 (expected 6)
    |mean - 6|, Doppler only (3 sigma of the mean)                                  8.33e-2  (limit 7.3e-1)  ok
    Kolmogorov-Smirnov distance from chi-square(6), Doppler only (1% point)         4.81e-2  (limit 1.2e-1)  ok
  Doppler only: mean squared sky error along the major and minor axis of the ellipse, in units of their variance: 1.024, 0.970 (expected 1)
    the worse of |mean - 1| along the two axes of the sky ellipse, Doppler only (3 sigma)    3.04e-2  (limit 3.0e-1)  ok
  Doppler only: the same along the line of sight: 0.926 (expected 1)
    |mean - 1| along the line of sight, Doppler only (3 sigma)                      7.44e-2  (limit 3.0e-1)  ok
  Doppler only: the same for the velocity along east, north and the line of sight: 0.914, 0.969, 1.029 (expected 1)
    the worst of |mean - 1| of those three, Doppler only (3 sigma)                  8.57e-2  (limit 3.0e-1)  ok
  Doppler + VLBI: mean squared state error in units of its covariance over 200 seeds: 5.536 (expected 6)
    |mean - 6|, Doppler + VLBI (3 sigma of the mean)                                4.64e-1  (limit 7.3e-1)  ok
    Kolmogorov-Smirnov distance from chi-square(6), Doppler + VLBI (1% point)       6.80e-2  (limit 1.2e-1)  ok
  Doppler + VLBI: mean squared sky error along the major and minor axis of the ellipse, in units of their variance: 0.977, 0.959 (expected 1)
    the worse of |mean - 1| along the two axes of the sky ellipse, Doppler + VLBI (3 sigma)    4.08e-2  (limit 3.0e-1)  ok
  Doppler + VLBI: the same along the line of sight: 0.860 (expected 1)
    |mean - 1| along the line of sight, Doppler + VLBI (3 sigma)                    1.40e-1  (limit 3.0e-1)  ok
  Doppler + VLBI: the same for the velocity along east, north and the line of sight: 0.837, 0.997, 1.043 (expected 1)
    the worst of |mean - 1| of those three, Doppler + VLBI (3 sigma)                1.63e-1  (limit 3.0e-1)  ok
  post-fit Doppler residuals over 200 seeds: rms 0.9993 of the injected sigma, lag-1 autocorrelation -0.00306
    |rms / sigma - 1| of post-fit Doppler residuals, mean over seeds                7.07e-4  (limit 4.7e-3)  ok
    |lag-1 autocorrelation| of post-fit Doppler residuals, mean over seeds          3.06e-3  (limit 7.7e-3)  ok
  the force model in a fit: JUICE, 5 d, fitted to noise-free tracking of the Horizons table itself
    Doppler only: the estimate ends 16.557 km from the table on the sky (0.17 and 3.12 formal sigma along the major and minor axis) and 379.3 km along the line of sight (1.88 sigma); fitted SRP scale 0.879
    Doppler + VLBI: the estimate ends 0.659 km from the table on the sky (0.22 and 2.26 formal sigma along the major and minor axis) and 66.5 km along the line of sight (2.61 sigma); fitted SRP scale 0.158
4 referee (numpy, scipy, jplephem)
  propagation, 5 d: position against scipy DOP853 [m]                              6.79e-03  (limit 0.1)  ok
  propagation, 5 d: velocity against scipy DOP853 [m/s]                            2.86e-09  (limit 1e-07)  ok
  least squares: step against LAPACK's SVD solve, in sigma                         3.45e-13  (limit 1e-06)  ok
  least squares: formal sigma against the SVD, relative                            2.55e-11  (limit 1e-06)  ok
  Doppler only: 200 runs, mean 6.083, Kolmogorov-Smirnov p-value against chi-square(6) 0.725
    1 - p, Doppler only (a consistent estimator stays under 0.99)                  2.75e-01  (limit 0.99)  ok
  Doppler + VLBI: 200 runs, mean 5.536, Kolmogorov-Smirnov p-value against chi-square(6) 0.300
    1 - p, Doppler + VLBI (a consistent estimator stays under 0.99)                7.00e-01  (limit 0.99)  ok
referee: all ok
30 checks, 0 failed; referee passed; numbers in out/qualify.json (119 s)
```

What each one is a check against, and what it would catch:

1. **Propagator.**
   * Two-body mode (a lone Sun) against doppio's universal-variable Kepler propagator, between the
     nodes: 1.4e-14.
   * Replay of five Horizons tables from their first row. An external trajectory, but not a
     measurement of anything: the 2026 and 2027 tables are the missions' predictions (ExoMars TGO
     is a reconstruction), so this compares tibro's force model with theirs. Gravity alone is 4.6 km
     off after 5 days of JUICE and 118 km after 30. With one fitted number per arc, the SRP scale
     (0.38, 0.76, 0.65, 1.16, 0.53 of the nominal), it is 0.64 km in 5 days, 12 km in 30, 2.1 km
     in 14 for ESCAPADE, 24 m in 7 for Europa Clipper, 1.0 km in 10 for TGO. For JUICE what is
     left is a steady 6.9e-9 m/s^2 (the same at half time and at the end, so it grows as the
     square of time), a seventh of the fitted radiation pressure of 5.0e-8, across the Sun line
     in the orbit plane. Across, partly by construction: the fit takes out what lies along the Sun
     line. A sphere cannot push sideways; solar arrays tilted off the Sun can, and the two JUICE
     arcs wanting different scales (0.38 and 0.76) points the same way. That reading is mine; the
     table does not say what force model is behind it. Clipper's 24 m is of the order of the
     Sun's 1PN term, which tibro lacks. Two replays stop short of their tables: that of ExoMars TGO
     before a step of 14 mm/s in the velocities of its table (2016-10-14, between 08:00 and 10:00:
     a trajectory correction), and that of Clipper before a step in its cruise table on the 8th day
     (the rows of 2027-03-06 00:00 and 02:00 are 3300 km further apart than their velocities
     allow), where two trajectory deliveries meet.
   * Europa Clipper through its Earth fly-by of 2026-12-03 (3231 km up at 14.7 km/s at the lowest
     row of the table), integrated about the Earth: within 0.27 km of Horizons over 24 h, against
     26 km without the Earth's J2. This is the one arc where J2 does anything and the one external
     test of a planet-centred integration. What J2 leaves is of the size of the rest of the Earth's
     field (J3, J4 and C22 are each 0.2% of J2); that was not isolated.
   * The same JUICE arc integrated about the Sun and about the barycentre: 0.35 mm apart. With a
     body as origin the equations carry the origin's own acceleration; this catches its sign.
   * The referee integrates the same forces with scipy's DOP853 on DE440s read by jplephem: at
     most 7 mm and 3 nm/s per coordinate over the 5 days, at daily samples. It checks the
     integrator, the reading of the ephemeris and the epoch. Its J2 term is there for completeness
     and tests nothing at JUICE's distance.
2. **Derivatives.** Central differences of re-propagated orbits for the transition matrix and the
   SRP sensitivity, at an SRP scale of 1.3 (at 1 a sensitivity wrongly multiplied by the scale
   would pass), on the cruise and on the Mars-centred orbiter of the sweep. Central differences
   through doppio's own Doppler and delay functions for the partials the estimator uses
   (observable partial times transition matrix), on the cruise. Steps are large (3000 km, 3 m/s)
   because the difference of two Doppler ratios in f64 keeps seven digits at best.
3. **Estimator.**
   * Batch against sequential on one linearisation: 3e-12 and 2e-13 of the formal sigma, in the
     estimate and in the sigma, larger or smaller.
   * The filter after the first third of the observations against a Householder solve of that
     third alone: 3e-11 and 1e-13. The history is what the screen plays; this is the one point of
     it, between the a priori and the end, that is compared with anything.
   * Consistency: 200 realisations, each with its own noise, pass offsets and an a priori drawn
     from its own covariance, each solved by the full Gauss-Newton batch. The squared error of the
     state in units of its formal covariance must follow chi-square with 6 degrees of freedom:
     means 6.08 (Doppler only) and 5.54 (with VLBI) against 6 +- 0.73 (3 sigma of the mean),
     Kolmogorov-Smirnov distances 0.048 and 0.068 against a 1% point of 0.115.
   * The ellipse of the pictures, axis by axis: the squared error on the sky along the major and
     the minor axis of the formal ellipse, in units of their variances, must average 1. It does,
     to 1.02 and 0.97 (Doppler only) and 0.98 and 0.96 (with VLBI) against 1 +- 0.30. The error is
     not taken through the matrix that maps the covariance to the sky (an error in that matrix,
     the epoch it maps to or a missing column, would then cancel in the ratio): each estimate is
     propagated again to the end of the arc and differenced with the truth there. This is the check
     behind the headline: it goes through the mapping to the sky and the position angle. A formal
     sigma wrong by less than about 15% along one axis would still pass it.
   * The same along the line of sight, for the 202 km and the 25.4 km: 0.93 and 0.86. A sigma 10%
     too large there would pass as well: the two means would be 0.77 and 0.71, inside 1 +- 0.30.
   * The same for the velocity at the end of the arc along east, north and the line of sight, the
     three rows of sigma v on the screen: 0.91, 0.97 and 1.03 (Doppler only), 0.84, 1.00 and 1.04
     (with VLBI). A sigma 10% too small there would pass as well: the worst means would be 1.27 and
     1.29, inside 1 +- 0.30.
   * The covariance analysis behind `tibro sweep` (the solve at the truth, no noise drawn), on its
     row for this arc, against the ellipses of the two fits of seed 1: the axes agree to 1.3e-4 and
     2e-7. They are not the same computation: the fits are linearised at their own estimates, 47 km
     from the truth on the sky in the first case.
   * "No offset" in the second table of the sweep is an offset pinned to a picohertz. The same arc
     with the offset columns left out of the normal equations gives the same ellipses to 9e-14.
     Together these two tie the JUICE 5 d row and its "none" row to checked code; the other rows
     are the same functions on other arcs and values, and are not compared with a fit.
   * Post-fit Doppler residuals over the 200 runs: rms 0.9993 of the injected sigma, lag-1
     autocorrelation -0.003.
4. **Referee** (`--referee`). `referee/referee.py`, run by `uv`: numpy, scipy and jplephem, no code
   shared with tibro or doppio. The propagation above; the least-squares step of the last iteration
   by LAPACK's SVD on the rows tibro dumped (3e-13 of a sigma; it checks the solver, not the
   partials, and takes its forces, GMs and initial state from tibro); the chi-square test again by
   `scipy.stats.kstest` (p = 0.725 and 0.300), which checks tibro's arithmetic of that test and
   nothing more.

**What mutation tests showed.** The code was broken on purpose, one change at a time, and the
tests and `tibro qualify` run on each (rows 1 to 13 with `--seeds 20`).

| | where | what was broken | what happened then | what catches it now |
|---|---|---|---|---|
| 1 | `force` | sign of the origin's own acceleration | passed everything | the two-origin check, by 42 km |
| 2 | `force` | sign of the harmonics | the regression test only | the Earth fly-by, by 53 km |
| 3 | `force` | SRP sensitivity multiplied by its scale | hung `qualify` on a NaN; with that guarded, the regression test only | the derivative checks at an SRP scale of 1.3, by 0.23; the propagator refuses a NaN |
| 4 | `force` | gravity gradient of every body but the Sun dropped | unit test (1.06e-6 against 1e-6), `qualify` (3.8e-4) | |
| 5 | `prop` | SRP sensitivity without its coupling to the gradient | unit test, `qualify` (3.8e-3) | |
| 6 | `obs` | station acceleration dropped from the Doppler partial | unit test, `qualify` (8.7e-4) | |
| 7 | `obs` | spacecraft acceleration dropped from it | unit test, `qualify` (4.9e-5) | |
| 8 | `obs` | delay partial chained at the reception epoch | unit test (1.27e-6 against 1e-6), `qualify` (1.6e-2) | |
| 9 | `est` | sign of the a priori, batch and filter | `qualify` only | |
| 10 | `est` | partial of the pass offset halved | `qualify` only | |
| 11 | `sim` | VLBI noise halved | `qualify` only | |
| 12 | `sim` | sky axes taken from the barycentric direction | the regression test only | the axes against doppio's light time, by 1 rad |
| 13 | `sim` | a sign inside the position-angle formula, which mirrors the ellipse (position angle to 90 degrees minus itself): a turn of 87 degrees for the Doppler-only ellipse, of 42 for the one with VLBI | passed everything | the sky check per axis: 3744 where 1 is expected, Doppler only (the nearly round ellipse with VLBI still passes: 0.13 against 0.30) |
| 14 | `sim` | covariance mapped to the sky at mid-arc | the regression test only | the sky check per axis: 0.68 and 2.97 against 0.30 |
| 15 | `sim` | SRP column dropped from that mapping | the regression test only | the sky check per axis: 0.86 and 0.88 against 0.30 |
| 16 | `sim` | delays at twice their sigma in the covariance analysis of the sweep | passed everything | the sweep row against the fit: 0.96 against 1e-3 |
| 17 | `sim` | the sweep's "no offset" pinned at 0.2 mHz | made for the check | the "no offset" check: 0.18 against 1e-6 |
| 18 | `sim` | the east axis of the sky mirrored | the regression test only | the axes against doppio's light time and its RA, Dec: 3.14 rad against 3e-4 |
| 19 | `est` | the filter fed the observations in reverse order | passed everything | the filter a third of the way through: 1.8 and 52.5 sigma against 1e-8 |
| 20 | `force` | the pole of the Earth's J2 on the ICRF axis | passed everything | a unit test of that pole; `qualify` still passes, with 0.13 km at the fly-by where it has 0.265 |

Of the first thirteen, eight were caught by the check meant for them, three of those by `qualify`
only: the unit tests (`cargo test`, no data files: the same kinds of check on an analytic solar
system) are smoke tests, and let 9 and 10 through. Five were not (1, 2, 3, 12, 13), and six more
turned up later (14 to 16, 18 to 20). "The regression test" is `tests/sim.rs`, the committed
solution against a fresh run: it needs the ephemeris, so it is skipped in CI, and it would have
frozen a number that was wrong from the start. Every one of the eleven was run again against its
new check, with the numbers in the last column. Rows 13 to 15 and 18 to 20 are at the default 200
seeds. At `--seeds 20` the limit of the sky check is 0.95: 14 still fails (1.14 and 2.49) and 15
passes (0.87 and 0.88), so the quick look does not see a dropped SRP column.

**What CI runs.** `cargo fmt --check`, clippy with warnings as errors, and `cargo test` without
kernels or tracking data: the unit tests on an analytic solar system, the snapshots of the screen
and the jobs `tibro fit` must refuse. The regression test on the committed solution and the two
tests that fit real data return at once there and count as passed (their SKIP lines show with
`cargo test -- --nocapture`); `tibro qualify`, `tibro sweep`, `tibro mex` and a fit are not run. A
second workflow builds a wheel on Linux when a push touches what a wheel is made from, installs it
and runs `tools/smoke_wheel.sh`. A green CI says the code builds, the screen has not changed and
the wheel installs. Whether a number on this page is right is what `tibro qualify` says, on a
machine with DE440s, and `cargo test` on one with the data.

### Not checked

* The observables themselves are doppio's; their verification is doppio's
  (`docs/VERIFICATION.md` there). tibro checks that it differentiates them correctly.
* The partials against anything but finite differences of the same functions, and the Doppler
  partial on a planet-centred orbit at all in `qualify`.
* `vlbi_point` (what one VLBI point is worth on the sky): no check in code.
* The sweep beyond its JUICE 5 d row and that row without the offset (above): the other fourteen
  rows, the 0.2 and 20 mHz rows and the looser a priori behind the stars are the same code on other
  inputs, compared with nothing.
* The orbiter rows of the sweep beyond their transition matrix: Mars is a point mass there and
  Mars Express is never behind it.
* The history the screen plays, beyond its end and the one point a third of the way through.
* Paths that no check and no test reaches. The harmonics in a rotating frame run only in `tibro
  mex` and in a fit with `mars20`; gate (a1) of `tibro mex` is their test (CI does not run it). The
  gradient of the harmonics in the variational equations has no check of its own: the gates pass
  without it, and what notices its absence is two pinned numbers of fits (the ellipse of the
  committed fit, the SRP scale of the appendix pass), which guard against change.
  `Trajectory::acceleration` about a moving origin and the step control are compared with nothing.
  A three-way link is fitted on measured data (the detections of Hartebeesthoek, whose offset comes
  out where doppio has it) and compared with nothing in the simulation.
* What `tibro qualify` and `tibro mex` print without a limit or a gate. Those lines are results,
  not checks: nothing fails if the code behind them is wrong. Among them: the replay table apart
  from its one number under a limit (JUICE, November 2026, with the fitted scale), the altitude and
  speed of the lowest row of the fly-by table, the fit to the Horizons table that ends section 3,
  and the fit (b) of the appendix (the gates of `tibro mex` are on (a1) and (a2); a test pins
  what that fit found, which guards against change and says nothing about its being right).
* The plumbing of two commands. That `uv` is handed `--offline` when the store is offline, that a
  failed referee fails `tibro qualify`, and that `tibro play --at` refuses a size below 64x18 have
  no test; each was tried by hand.
* The solution file of the simulation beyond what the regression test reads: how many frames,
  residuals, statistics and parameters each solution has; that the batch agrees with the filter to
  1e-8 (bounded, not compared); the last frame's ellipse, offsets and sigmas; the post-fit
  residuals over their sigma (one number for the Doppler, one for the VLBI); and the formal sigmas
  of the parameters. Compared with nothing: the estimates of the pass offsets and of the SRP scale,
  and of the state beyond its two offsets on the sky; the residuals one by one, their rms before
  the fit, their rms after it in its own unit (mHz, ps) and their lag-1 autocorrelation; the time,
  the event and the two counts of each frame; the labels; the number of iterations; the truth, the
  a priori and the scenario block but for its title; and the `covariance` field, which nothing
  reads and whose off-diagonal terms nothing checks.
* The solution of a fit beyond what its tests read (What checks a fit, below): of the committed
  one, the rows read, selected and fitted, the iterations, the number of frames, the number of the
  verdict, the formal sigmas, the estimates to a twentieth of a sigma and the last frame's ellipse
  and offset. Compared with nothing: the residuals one by one and their statistics, the frames
  before the last, the scenario block, the off-diagonal terms of the covariance.
* The epoch handed to the pole of the Earth's J2, to better than about a year: the unit test of
  that pole has a tolerance of 1e-4 rad. A build that takes the pole half a year late passes every
  test and every check, and `tibro qualify` prints 0.2722 km at the fly-by where it has 0.2650.
* In a fit of measured data, code that exists and that no measurement here exercised: the
  `cruise` dynamics; an uplink that is ramped while it is coherent (the partial has no term for
  the slope, and both passes fitted here are on a constant carrier); the three-way records of an
  orbit data file; a Horizons table or an OEM file as the a priori orbit; measured delays (there
  are none: the delays of the truth test are simulated); a reference orbit of sky offsets other
  than the a priori; a job without Doppler.
* The partials of a fit against finite differences of the values doppio computes (those of the
  simulation are checked that way).
* The verdict beyond its two cases: one pass that passes at 0.97 and one that fails at 4.61. How
  small a model error it lets through was not measured.
* The release workflow, which has never run, and the wheels it would build other than the two
  that were: macOS arm64 by hand, Linux x86_64 in the dev profile by CI.
* The sequential filter with process noise: it has none.
* That 2 mHz per point, 2 mHz per pass and 1 mas are right for JUICE in November 2026. These noise
  levels were not measured on this arc, and the second sweep table says how much the answer moves
  with one of them.

## The pictures

The three pictures of the README are frames of the committed solution:

```
tibro play fixtures/juice-cruise.json --svg docs/img/end.svg --size 160x48
tibro play fixtures/juice-cruise.json --svg docs/img/before.svg --size 80x24 --at 0.27692
tibro play fixtures/juice-cruise.json --svg docs/img/after.svg --size 80x24 --at 0.28164
```

`--at` is a fraction of the time axis: 30.2 h and 30.8 h of 109.2 h, either side of the second
VLBI point; without it the frame is the last one. Each sky view is sized to 1.15 times its own
ellipse, so in the first picture the right-hand view is zoomed 289 times against the left one
(107.0 km and 0.370 km for half the height of the view; that is arithmetic on the ellipses, the
screen does not print it). The 43 km of the third caption is the Doppler frame at 30.5 h, the last
before the point: 43.4728 km in the solution file, 22.4 times the 1.9444 km after it. The screen
cannot stop on it, because the frame of the point has the same time. In the table of the screen
"n delays" counts delays, two per VLBI point, and each column shows the last frame stored for its
own solution, so the two Doppler counts can differ by a few points.

## Fitting measured data

`tibro fit` is the estimator of the simulation on real tracking data: the same batch loop, the
same sequential filter for the history the screen plays, other sources for the computed values.
It takes a job and returns a solution. In Rust that is `tibro::fit(&Job) -> Solution`, in Python
`tibro.fit(job)`, and on the command line `tibro fit JOB.json`, where the file is the job written
out. `tibro fit --help` is the reference for the job and for the solution; this section says what
happens in between, what was run, and what the verdict is worth.

**What goes in.** Three kinds of measurement, in any mix:

* Doppler: DSN orbit data files (the count means of the two-way records at the uplink station, of
  the three-way records anywhere else), PRIDE frequency detections (instantaneous, three-way), or
  rows in the job itself. One uplink station per job, with its frequency from the ramp group of an
  orbit data file, from a ramp table or as a constant.
* Baseline delays: time, two stations, delay, in the job. The observable of the simulation.
* Sky offsets: time, a component (right ascension times the cosine of the declination, or
  declination), the offset in mas of the measured position from a reference orbit, in the job.
  This is what PRIDE's phase-referenced imaging delivers.

VLBI comes in the job because no file format for a measured near-field VLBI product exists (the
`.del` files doppio reads are the correlator's model). tibro reduces nothing: a delay or a sky
offset is a number something else made of the recorded signals, calibrated for media and clocks,
and here it is weighted as white noise per point. Not read: one-way Doppler (there is no partial
for it), range, the level-2 files of radio-science teams.

Estimated: one constant offset per Doppler input and per input of sky offsets, the scale of the
radiation pressure, the state at the epoch.

**Computed values and partials.**

* Doppler: doppio's `Context::doppler` on the propagated arc, the mean over the count or the
  instantaneous value, with doppio's troposphere, ionosphere, Earth orientation and station
  motion. The partial is tibro's: the instantaneous Doppler in vacuum between the same two
  stations of that context, taken at the time tag and scaled by the carrier that was transmitted,
  with no term for the slope of a ramp. For a count mean that is the value at mid-count.
* Delays: doppio's near-field delay in vacuum between two stations of the same context, arrival at
  the second minus arrival at the first, with doppio's analytic Jacobian: what the simulation
  uses, at other stations.
* Sky offsets: the fitted orbit minus the reference orbit, both at the moment the signal left,
  projected on the axes of the sky of the geocentre and divided by the distance, plus the constant
  of the input. The reference is by default the a priori orbit of the job.

**Which rows.** Of each Doppler input, the valid rows of its station inside `clip_utc`; of those,
the ones transmitted inside `coherent_tx_utc` (a ramp group does not say when the transmitter was
radiating); of those, the ones a clip on the a priori orbit keeps: within `clip_hz` (0.5 Hz) of
the median of the input and, where the 2-minute bins hold eight rows or more, within 5 robust
sigma of the median of their bin. With 0.5 Hz this is the selection of doppio's own verification
of GR035; it asks the a priori orbit to predict the Doppler to 9 mm/s. What is left inside
`fit_utc` is fitted. Delays and sky offsets are not clipped. An input with nothing left at any of
these stages is an error that names it.

**The a priori** is the orbit the job names (SPK kernels, an ESA mission, a Horizons table or an
OEM file), read at the epoch through doppio, with the diagonal sigmas of the job.

**The dynamics** are the two the code already had, and nothing was added for `fit`:

* `mars20`, the force model of the appendix. Compared with a real orbit on one arc: 3.8 hours about
  the apocentre of Mars Express, where it stays within 0.28 m of the ROB orbit (step (a1) below).
  Through the pericentre of the same orbit it does not hold: the second fit below.
* `cruise`, the force model of the simulation. Compared with the trajectories the missions deliver
  to Horizons (24 m to 2 km over one to two weeks with a fitted scale: section 1 of the checks),
  and never with tracking data: no cruise job has been run on measurements.

Outside those arcs nothing vouches for the dynamics, and the verdict is what stands between a
wrong model and a table of formal sigmas.

**The verdict.** One number per input: the rms of its post-fit residuals over the sigma its rows
were weighted with. Above the limit for any input, `tibro fit` prints NOT A FIT, writes the
solution with `"pass": false` and ends with exit code 2 (0 for a fit; 1 for an error, which is one
line on standard error and writes nothing). The limit is a field of the job and 1.5 by default. The
two passes of DSS-63 below end at 0.97 and at 4.61, so anything between would tell them apart; 1.5
is where the residuals hold more unexplained signal than noise (1.5^2 = 1 + 1.12^2). What it does
not see: a sigma given too large hides anything (the pass that ends at 4.61 with 4 mHz would pass
with 13), and a fit can pass with structure left in its residuals (the six minutes of
Hartebeesthoek pass at 0.90 with a lag-1 autocorrelation of 0.48, in the solution).

### Five fits of one day

Mars Express on 2013-12-29, the day of the appendix. The jobs want the orbit data file of the
appendix beside them (`examples/m00odf0l1a_odf_133630350_00.dat`: the appendix says where it is
public), and take the a priori orbit from the ESA SPICE Service (`"mission": "mex"`: the ESOC
operational orbit of that month). Each run ends with the same line on the sky: the formal ellipse
at `map_s`, the a priori sigma along its major axis, and how much of that the data leave.

The pass of the appendix, before the fly-by. This is step (b) of `tibro mex`, which builds the same
job in memory; a test requires the two to agree to the last digit.

```
tibro fit examples/gr035-odf.json
```

```
mex: 12100 Doppler points at DSS63, from 2013-12-29T03:36:00 TDB over 3.60 h
  input 0: m00odf0l1a_odf_133630350_00.dat at DSS63, two-way: 13008 rows read, 12909 after the coherent arc and the clip, 12100 fitted at 2.76 mHz
  12100 observations, 3 iterations; batch against the sequential filter 2.9e-10 sigma
  input 0, DSS63: observed minus computed before the fit -2.468 mHz in the mean, rms 5.019; after it -0.000, rms 2.671 = 0.97 sigma; offset -0.504 +- 4.994 mHz
  Cr A/m 0.0311 +- 0.0097 m2/kg; the state at the epoch moved by 2112.9 m and 132.94 mm/s from the a priori
  3.60 h after the epoch, 1 sigma: sky ellipse 0.351 x 0.00177 km at PA 135.6 deg, line of sight 0.00136 km; along the major axis the a priori had 2.57 km, and the data leave 0.14 of it
  The sigmas are formal: they assume white noise at the sigma each input was given, and a force model without error.
  verdict: a fit (the post-fit rms of every input is within 1.5 of its sigma)
wrote out/gr035-odf.json
```

The next pass of the same file, three hours through pericentre (315 km above Mars: two-body
arithmetic on the state this run ends with). It converges in three iterations and reports a sky
ellipse of 367 m by 0.2 m. It is not a fit:

```
tibro fit examples/gr035-pass2.json
```

```
mex: 11081 Doppler points at DSS63, from 2013-12-29T08:00:00 TDB over 3.50 h
  input 0: m00odf0l1a_odf_133630350_00.dat at DSS63, two-way: 11083 rows read, 11081 after the coherent arc and the clip, 11081 fitted at 4.00 mHz
  11081 observations, 3 iterations; batch against the sequential filter 2.0e-10 sigma
  input 0, DSS63: observed minus computed before the fit +5.354 mHz in the mean, rms 42.382; after it +0.000, rms 18.438 = 4.61 sigma; offset -0.749 +- 2.402 mHz
  Cr A/m 0.0344 +- 0.0057 m2/kg; the state at the epoch moved by 10.3 m and 14.57 mm/s from the a priori
  3.50 h after the epoch, 1 sigma: sky ellipse 0.367 x 0.000235 km at PA 121.7 deg, line of sight 0.000482 km; along the major axis the a priori had 6.27 km, and the data leave 0.06 of it
  The sigmas are formal: they assume white noise at the sigma each input was given, and a force model without error.
  verdict: NOT A FIT. The post-fit rms of input 0 (DSS63) is 4.61 of its sigma, the limit is 1.5: the model does not explain these data, and the estimate and its sigmas mean nothing.
wrote out/gr035-pass2.json
```

In ten-minute bins the post-fit rms is 15, 75 and 18 mHz in the first half hour and 2.4 to 4.3 mHz
after it (the residuals of the solution). Which force is missing there was not established: the
field is cut at degree 20 and there is no drag.

The first pass again, with the six minutes of Hartebeesthoek that the repository carries, fitted
together: two-way count means and three-way detections in one solution, each with its own offset.

```
tibro fit examples/gr035-joint.json
```

```
mex: 12460 Doppler points at DSS63 and HART15M, from 2013-12-29T03:36:00 TDB over 3.60 h
  input 0: m00odf0l1a_odf_133630350_00.dat at DSS63, two-way: 13008 rows read, 12909 after the coherent arc and the clip, 12100 fitted at 2.76 mHz
  input 1: Fdets.mex2013.12.28.Ht.flyby.r2i.txt at HART15M, three-way: 658 rows read, 621 after the coherent arc and the clip, 360 fitted at 5.00 mHz
  12460 observations, 3 iterations; batch against the sequential filter 1.6e-10 sigma
  input 0, DSS63: observed minus computed before the fit -2.468 mHz in the mean, rms 5.019; after it +0.000, rms 2.671 = 0.97 sigma; offset +1.816 +- 3.540 mHz
  input 1, HART15M: observed minus computed before the fit -13.586 mHz in the mean, rms 14.342; after it -0.006, rms 4.569 = 0.91 sigma; offset -2.365 +- 3.534 mHz
  offset of HART15M minus that of DSS63: -4.181 +- 0.312 mHz
  Cr A/m 0.0314 +- 0.0097 m2/kg; the state at the epoch moved by 2228.1 m and 140.82 mm/s from the a priori
  3.60 h after the epoch, 1 sigma: sky ellipse 0.350 x 0.00143 km at PA 135.6 deg, line of sight 0.00116 km; along the major axis the a priori had 2.57 km, and the data leave 0.14 of it
  The sigmas are formal: they assume white noise at the sigma each input was given, and a force model without error.
  verdict: a fit (the post-fit rms of every input is within 1.5 of its sigma)
wrote out/gr035-joint.json
```

The two offsets are 0.996 correlated and neither is determined (3.5 mHz each, of an a priori of
5); their difference is: -4.18 +- 0.31 mHz, formal. doppio's verification of this experiment finds
that Hartebeesthoek carries a constant -4.1 mHz (sd 0.4 over four arcs; its
`docs/verification/gr035_doppler.md`).

The first pass with VLBI. The session was an EVN experiment, and its phase-referenced positions
of Mars Express are Fig. 14 of Duev et al. (2016): displacements from the a priori position, in
right ascension and in declination. They are at hand as points read off that figure, to 0.03 mas
and two minutes, in doppio's repository (`fixtures/gr035/README.md`). The job carries all of them
and fits the 26 of each component that were received during the pass, as offsets from its own a
priori, the ESOC orbit. That is an assumption: the figure gives displacements from the a priori
position of the correlation, and doppio's note on these offsets finds no record of which ESOC
delivery, or which ephemeris of Mars, that was. Another ephemeris moves all points alike, which is
part of what the constant is for; another orbit does not, and the fit would follow it. They are
weighted with their scatter over the day (0.15 and
0.34 mas), each component with one constant under an a priori of 2 mas. The ellipse is taken at
mid-arc, where the appendix has its table.

```
tibro fit examples/gr035-sky.json
```

```
mex: 12100 Doppler points at DSS63, 52 sky offsets, from 2013-12-29T03:36:00 TDB over 3.60 h
  input 0: m00odf0l1a_odf_133630350_00.dat at DSS63, two-way: 13008 rows read, 12909 after the coherent arc and the clip, 12100 fitted at 2.76 mHz
  input 1: sky offsets in RA cos Dec: 150 rows read, 26 fitted at 0.150 mas
  input 2: sky offsets in Dec: 165 rows read, 26 fitted at 0.340 mas
  12152 observations, 3 iterations; batch against the sequential filter 8.2e-11 sigma
  input 0, DSS63: observed minus computed before the fit -2.468 mHz in the mean, rms 5.019; after it +0.000, rms 2.672 = 0.97 sigma; offset -0.043 +- 4.982 mHz
  input 1, RA cos Dec: observed minus computed before the fit -0.480 mas in the mean, rms 0.497; after it -0.000, rms 0.121 = 0.80 sigma; offset -0.616 +- 0.167 mas
  input 2, Dec: observed minus computed before the fit -1.049 mas in the mean, rms 1.129; after it -0.001, rms 0.420 = 1.24 sigma; offset -0.961 +- 0.126 mas
  Cr A/m 0.0384 +- 0.0090 m2/kg; the state at the epoch moved by 171.4 m and 9.86 mm/s from the a priori
  1.80 h after the epoch, 1 sigma: sky ellipse 0.204 x 0.000388 km at PA 123.6 deg, line of sight 0.000795 km; along the major axis the a priori had 1.74 km, and the data leave 0.12 of it
  The sigmas are formal: they assume white noise at the sigma each input was given, and a force model without error.
  verdict: a fit (the post-fit rms of every input is within 1.5 of its sigma)
wrote out/gr035-sky.json
```

The direction the Doppler leaves at 0.70 of its a priori (1.21 km of 1.74: the appendix) comes
down to 0.12 of it, 204 m, and the estimate stays 171 m from the ESOC orbit at the epoch where the
Doppler alone moved it 2.1 km. The two constants come out at -0.62 +- 0.17 and -0.96 +- 0.13 mas.
So with a constant per component it is the change of the offset along the pass that carries the
information, about the turn of the orbit around the line of sight, which is the one thing a
Doppler pass does not see. All of it formal, from digitised points, weighted as if white. And
staying near the ESOC orbit speaks for that orbit only if the offsets were in fact measured from
it.

The same without the constants (their a priori pinned to a millionth of a mas):

```
tibro fit examples/gr035-sky-pinned.json
```

```
mex: 12100 Doppler points at DSS63, 52 sky offsets, from 2013-12-29T03:36:00 TDB over 3.60 h
  input 0: m00odf0l1a_odf_133630350_00.dat at DSS63, two-way: 13008 rows read, 12909 after the coherent arc and the clip, 12100 fitted at 2.76 mHz
  input 1: sky offsets in RA cos Dec: 150 rows read, 26 fitted at 0.150 mas
  input 2: sky offsets in Dec: 165 rows read, 26 fitted at 0.340 mas
  12152 observations, 3 iterations; batch against the sequential filter 3.7e-11 sigma
  input 0, DSS63: observed minus computed before the fit -2.468 mHz in the mean, rms 5.019; after it -0.000, rms 2.672 = 0.97 sigma; offset +0.819 +- 4.956 mHz
  input 1, RA cos Dec: observed minus computed before the fit -0.480 mas in the mean, rms 0.497; after it -0.172, rms 0.229 = 1.53 sigma; offset -0.000 +- 0.000 mas
  input 2, Dec: observed minus computed before the fit -1.049 mas in the mean, rms 1.129; after it -1.249, rms 1.316 = 3.87 sigma; offset -0.000 +- 0.000 mas
  Cr A/m 0.0387 +- 0.0090 m2/kg; the state at the epoch moved by 375.4 m and 24.72 mm/s from the a priori
  1.80 h after the epoch, 1 sigma: sky ellipse 0.0346 x 0.000388 km at PA 123.6 deg, line of sight 0.000794 km; along the major axis the a priori had 1.74 km, and the data leave 0.02 of it
  The sigmas are formal: they assume white noise at the sigma each input was given, and a force model without error.
  verdict: NOT A FIT. The post-fit rms of input 1 (RA cos Dec) is 1.53 of its sigma, the limit is 1.5: the model does not explain these data, and the estimate and its sigmas mean nothing.
wrote out/gr035-sky-pinned.json
```

The ellipse would be 35 m, 0.02 of the a priori, and the verdict refuses it: the declinations
keep a mean of -1.25 mas and end at 3.87 times their noise. The orbit of the spacecraft about
Mars, held by the Doppler, cannot move by the milliarcsecond the points have in common. That
milliarcsecond is the subject of doppio's `docs/verification/gr035_offsets.md`, which finds that
the ephemeris of Mars and the calibrator position of the time would add up to it within 0.2 mas,
under assumptions about the original correlation that it lists.

**What a sky offset of an orbiter can and cannot determine.** It measures where the spacecraft is
on the sky against a reference, so it carries, in order of size: the error of the planet's
ephemeris and of the calibrator's position, common to all its points (a milliarcsecond is 1 km at
Mars); the orientation of the orbit about the line of sight; and, weakly, everything else. tibro
does not estimate the planet's position (The scenario, above: for an orbiter that is what VLBI
would give), so the common part must go into the constant, and only what changes along the arc
is left for the orbit. With the constant pinned the fit either fails, as here, or puts an
ephemeris error into the orbit.

### The one that runs from a clean checkout

```
tibro fit examples/gr035-ht.json
```

360 detections of the carrier at Hartebeesthoek, received 07:04 to 07:10 UTC, three-way with the
uplink of DSS-63 from a ramp table. Both files are in `fixtures/gr035` (its README says where they
come from), so this needs nothing but doppio's data store. With an empty store, on 2026-12-04, it
fetched 127 MB in 27 s: DE440s (32.7 MB) and `mar099s.bsp` (67.6 MB) from NAIF, each announced
first; then, by doppio and without a word, the ESOC orbit of December 2013 (21.1 MB) and the
mission's meta-kernel from the ESA SPICE Service, the IERS C04 Earth orientation (5.2 MB) and the
leap seconds from Paris Observatory, one day of CODE ionosphere maps (0.2 MB) from the University
of Bern and two days of VMF3 site files (0.2 MB) from TU Wien. With `DOPPIO_OFFLINE=1` a missing
file is an error that names it.

```
mex: 360 Doppler points at HART15M, from 2013-12-29T06:50:00 TDB over 0.37 h
  input 0: Fdets.mex2013.12.28.Ht.flyby.r2i.txt at HART15M, three-way: 658 rows read, 621 after the coherent arc and the clip, 360 fitted at 5.00 mHz
  360 observations, 2 iterations; batch against the sequential filter 9.7e-12 sigma
  input 0, HART15M: observed minus computed before the fit -12.369 mHz in the mean, rms 13.193; after it -0.000, rms 4.482 = 0.90 sigma; offset +0.000 +- 5.000 mHz
  Cr A/m 0.0350 +- 0.0105 m2/kg; the state at the epoch moved by 21.3 m and 58.06 mm/s from the a priori
  0.367 h after the epoch, 1 sigma: sky ellipse 1.93 x 0.510 km at PA 125.0 deg, line of sight 0.497 km; along the major axis the a priori had 1.95 km, and the data leave 0.99 of it
  The sigmas are formal: they assume white noise at the sigma each input was given, and a force model without error.
  verdict: a fit (the post-fit rms of every input is within 1.5 of its sigma)
wrote out/gr035-ht.json
```

Six minutes of Doppler from one station leave 0.99 of the a priori on the sky: this is a
demonstration that detections go through, not an orbit. The solution of this run is committed
(`fixtures/gr035-ht.json`); a test fits the job again and compares, and two snapshots of the
screen are taken from it.

### What checks a fit

Two unit tests (`cargo test`, in `src/obs.rs` and `src/fit.rs`), three tests of the program on
the jobs of `examples/` (`tests/fit.rs`) and one of its screen:

* The sky offset and its partial, on the analytic solar system of the other partials: zero on the
  reference itself, a kilometre to the east where it belongs, and the partials against central
  differences of re-propagated orbits to 1e-6.
* A known truth through the whole path, Doppler and delays together. The geometry is the Mars
  Express pass; the truth is one draw of every parameter from the a priori of the job (200 m,
  20 mm/s, an offset, an SRP scale); 190 two-way count means of 60 s with 2 mHz of noise and
  the delays of two baselines at nine epochs with 5 ps are made by the test, with its own calls
  of doppio and of the propagator, and go into a job as arrays. The fit brings the Doppler
  residuals from 3.4 Hz to 2.04 mHz and the delays from 24 and 18 ps to 3.8 and 5.5, and its
  squared error in units of the formal covariance is 7.6 for 8 degrees of freedom (the test
  prints them under `cargo test -- --nocapture`). The observations are made with the functions
  the fit computes with, on another orbit: it tests the partials, the weights and the
  parameters, not doppio's model. It is not the simulation's campaign: that one is tibro's own
  Doppler in vacuum on an Earth without polar motion, which doppio's pipeline does not reproduce.
* Eleven jobs that cannot run (an unknown key, a sigma of zero, no input, a missing file, a window
  without rows, a format without what it needs, rows and a file at once, Doppler without an
  uplink, delays that do not pair up, a time that is none, a constant without its sigma), through
  the program itself: each ends with exit code 1 and one line that says what and where, and
  nothing is written. Every example passes `tibro fit --check`. These need no data and run in CI.
* The job of the clean checkout against its committed solution: the counts (658 read, 621
  selected, 360 fitted), the iterations, the formal sigmas to one part in ten thousand, the
  estimates to a twentieth of a sigma, the number of the verdict; the same detections carried by
  the job as arrays give the same estimate, bit for bit; and four more refusals, which need
  doppio's context (nothing left inside `fit_utc`, nothing inside the coherent arc, an epoch too
  late, an arc too short, each of the last two with the number to change).
* With the orbit data file: `tibro mex` and the job of its step (b) agree to the last digit in
  the rows selected and fitted, the iterations, the offset, the radiation pressure, the state and
  the eight statistics of the residuals; what that fit found is pinned; pass 2 ends with exit code
  2 and a solution marked as not a fit; the joint fit puts the two stations 4.18 +- 0.31 mHz
  apart; the fit with sky offsets is pinned (the two constants, 204 m), with the rows of its
  three inputs in time order, and the one without its constants ends with exit code 2; and the
  uplink read from the orbit data file or from the table derived from it gives the same estimate,
  bit for bit.
* The screen (`tests/screen.rs`): two snapshots of the committed fit; at four sizes and three
  moments no word of the simulation on it (truth, SIM, VLBI, delays, seed, pass bias, the glyph of
  the second solution); NOT A FIT first in the header of a failed one; the pace.

The tests that fit return at once where the kernels or the file are missing, with a SKIP line.
`tools/smoke_wheel.sh` checks the Python objects on an installed wheel: every example job through
`Job.load`, `to_dict` and `tibro fit --check`; every field of the objects in the help and in its
docstring; a refused job raising with the program's line; the committed solution through
`Solution` and back, and on the screen as text; and, where the kernels are, a fit through
`tibro.fit`, the same from rows built in memory, and a failed one raising with its solution.

What the agreement with `tibro mex` is worth: the two run the same code, so it shows that the job
says what the appendix does, not that the fit is right. The pinned numbers guard against change,
not against having been wrong from the start. What speaks for a fit of real Doppler is thinner
than the truth test: the partial is the function the simulation checks against finite
differences, here between other stations; Gauss-Newton settles in three iterations; the trend
goes; and in the two directions that pass determines the estimate ends within half a metre of an
orbit others computed from far more data (step (b) of the appendix), which is not an independent
test either.

The help was tried on a reader who had nothing else: an AI agent with the installed program, the
three data files of that day and no repository wrote two jobs from `tibro fit --help` (the pass of
DSS-63, then the pass with Hartebeesthoek and the uplink from the table), and both ran to a
verdict at the first attempt. What it had to guess or find by trial is in the help now. Its second
job took twelve iterations, the last one allowed, which is how the floor of the arithmetic was
found (The model, above). That was before the job took VLBI; the help's part on delays and sky
offsets has had no such reader.

**Bugs planted in the new code.** As in the checks of the simulation, the code was broken on
purpose, one change at a time, and `cargo test` run on each, on a machine with the kernels and the
orbit data file. `cargo test` stops at the first group of tests that fails, so the last column is
what caught a bug first, not everything that would have.

| | where | what was broken | what caught it |
|---|---|---|---|
| 1 | `fit` | sign of the partial of a constant offset | the truth test: squared error 38.5 against 31.8 |
| 2 | `fit` | the Doppler partial without the turnaround ratio | the committed solution; the pinned SRP scale of the appendix pass |
| 3 | `fit` | the SRP partial dropped | the truth test: 72.8 |
| 4 | `fit` | the verdict always passes | pass 2 through the program: exit code 0 |
| 5 | `fit` | the clip at 50 robust sigma, not 5 | the committed solution; gate (a2) of `tibro mex` |
| 6 | `fit` | the coherent arc not applied | the job with nothing inside the coherent arc was fitted |
| 7 | `fit` | `fit_utc` of a Doppler input ignored | the public job and the appendix pass refused: the arc does not reach the last row |
| 8 | `fit` | every Doppler input taken as two-way | the public job fails its verdict; the joint job runs off its arc |
| 9 | `fit` | the rows of several inputs not put in time order | passed everything; now the fit with sky offsets, whose rows must be in time order |
| 10 | `fit` | the partial of a three-way row taken at the transmitter | the committed solution; the joint fit: +- 0.290 where 0.31 is pinned |
| 11 | `fit` | sign of estimate minus a priori in the frames | the committed solution: where the estimate went |
| 12 | `screen` | the ellipse of a fit drawn on the a priori | the snapshot of the fit |
| 13 | `main` | exit code 0 for a fit that failed its verdict | pass 2 through the program |
| 14 | `est` | the residuals before the fit taken from the last iteration | the truth test: the a priori orbit must not fit |
| 15 | `fit` | the a priori state taken one second late | the truth test: a baseline after the fit |
| 16 | `fit` | the frames keep the a priori covariance | the last frame's ellipse, in the committed solution and on the appendix pass |
| 17 | `fit` | count means computed as instantaneous values | the truth test: a baseline after the fit |
| 18 | `fit` | the three-way records of an orbit data file read as two-way | passed everything: no such record is fitted here (Not checked) |
| 19 | `fit` | every constant offset is the first parameter | the joint fit does not converge |
| 20 | `screen` | a fit played at the pace of the simulation | the snapshot of the fit |
| 21 | `force` | the gradient of the harmonics dropped from the variational equations | the ellipse of the committed solution; the pinned SRP scale of the appendix pass |
| 22 | `est` | the iteration does not end where its steps stop shrinking | the unit test of that rule: twelve iterations |
| 23 | `fit` | every row weighted with the sigma of the first input | the joint fit: +- 0.222 where 0.31 is pinned |
| 24 | `fit` | the verdict judges the residuals before the fit | the truth test: the Doppler after the fit |
| 25 | `obs` | a sky offset along east and north swapped | the unit test of the sky offset: 0.0007 mas for a kilometre to the east |
| 26 | `obs` | a sky offset taken at reception, without the light time | the fit with sky offsets: 172 m where 204 is pinned |
| 27 | `fit` | a delay computed with its two stations swapped | the truth test: the fit runs off its arc |
| 28 | `fit` | the delays of a job not turned into metres | the truth test: no convergence |
| 29 | `fit` | the constant of an input of sky offsets not estimated | the fit with sky offsets fails its verdict |
| 30 | `fit` | sky offsets in declination fitted as right ascension | the fit with sky offsets: its two constants |
| 31 | `fit` | delays reported in ns | the truth test: the units of the inputs |
| 32 | `fit` | `map_s` ignored | the fit with sky offsets: 60 m where 204 is pinned |
| 33 | `fit` | a loaded job keeps its paths as written | every job read from a file: its data are not found |
| 34 | `obs` | the velocity partial of a sky offset set to that of its position | the unit test of the partial: 2.7e-6 against 1e-6 |
| 35 | `force` | the pole of the Earth's J2 taken half a year late | passed everything: 0.2722 km at the fly-by for 0.2650 (Not checked) |

Thirty-two of the thirty-five failed a test at the first run. Three passed everything: 9, after
which the test of the fit with sky offsets requires the rows of its inputs in time order (run
again, it fails there); 18, because no three-way record of an orbit data file is fitted here; and
35, which is inside the tolerance of the pole's unit test. The last two are in Not checked. Six
were caught by tests that need no data and so run in CI (12, 20, 22, 25, 33, 34). For the other
twenty-six the first test to fail needs the kernels, and for eight of them (4, 13, 19, 23, 26,
29, 30, 32) the orbit data file too; whether a test without data would have failed after it was
not looked at. The bugs were
chosen by the author of the code and of its tests, which is the weakness of the method: a bug
nobody thought of is not on the list.

### The solution, the screen, Python

A solution has the layout of what `tibro sim` writes (`src/report.rs`), so `tibro play` shows
either. What differs in a fit: one estimate, not two; `truth` is empty; a `verdict` block at the
top, with one entry per input; and where a frame of the simulation gives the estimate minus the
truth on the sky, a frame of a fit gives the estimate minus the a priori. The frames are the
sequential filter over the last linearisation, one every 1/240 of the rows and one at every VLBI
row, mapped to the sky at `map_s`.

On the screen a fit has one sky panel and one column of numbers. The crosshair is the a priori,
the ellipse is drawn around the estimate, the legend says so, and a row of the table gives the
distance between the two. The header says REAL DATA where the simulation says SIMULATED, and NOT A
FIT if the verdict failed. The ellipse and its curve turn from the colour of Doppler to that of
VLBI with the first delay or sky offset, as in the simulation, and VLBI rows are diamonds in the
residual strip, in units of their sigma. Playback is paced to the span, so that a pass of minutes
and an arc of weeks both take 12 s at the speed it starts with. `play --at` and `--svg` work as
for the simulation, and `play -` takes the solution from standard input; the picture of the
README is

```
tibro play out/gr035-odf.json --svg docs/img/fit.svg --size 120x40
```

In Python the job and the solution are objects: `tibro.Job` with its inputs (`Doppler`, `Delays`,
`SkyOffsets`, `Uplink`, `Prior`) and `tibro.Solution`, dataclasses that take plain sequences
(lists or numpy arrays, text or datetimes for the times) and have no dependency. `Job.load` and
`save` read and write the JSON, and `help(tibro.Job)` describes the fields as `tibro fit --help`
does. `tibro.fit(job)` hands the job to the program on its standard input and reads the solution
from its standard output: no file names, no temporary files, no extension module. A job the
program refuses raises `tibro.Refused` with its one line. A fit that fails its verdict raises
`tibro.NotAFit`, with the solution as `.solution`: a script that never looks at the verdict
cannot mistake it for a result. `tibro.play(solution)` opens the screen, or with `at=` returns one frame
as text (`docs/RELEASING.md` says how the wheel is made).

## Limits

* **Force model.** Point masses, the Earth's J2, a cannonball. Against the trajectories the
  missions deliver it is good to between 24 m and 2 km over one to two weeks of cruise once a
  radiation-pressure scale is fitted to each arc, and to between 7 and 28 km without (above). No
  relativity in the dynamics (the Sun's 1PN term is of order 2e-10 m/s^2 at 1 au, some 20 m in 5
  days: an estimate, tibro does not compute it), no manoeuvres, no attitude-dependent radiation
  pressure.
* **The formal ellipse with VLBI is smaller than the model error.** On the very arc of the
  scenario, the cannonball is 0.64 km from the JUICE table after 5 days; the formal ellipse with
  VLBI is 0.33 km. That is a propagation from the table's own first state, not a fit. The fit is
  at the end of section 3 of `tibro qualify`: the campaign of the scenario observed on the table
  itself, without noise or offsets, and solved from the table's first row. With VLBI the estimate
  ends 0.66 km from the table on the sky, 0.22 and 2.26 formal sigma along the two axes of the
  ellipse, and 66.5 km from it along the line of sight, 2.61 sigma (formal: 25.4 km), with an SRP
  scale of 0.16 where the replay has 0.38. With Doppler alone: 16.6 km on the sky (0.17 and 3.12
  sigma) and 379 km along the line of sight (1.88 sigma). So a fit of real JUICE data with this
  force model would be limited by the force model, not by the noise. The line of sight is the
  weakest figure on this page under model error, and the fit would need a better radiation-pressure
  model or empirical accelerations before its formal sigmas meant anything.
* **Arc length.** Days to a month in the sweep; five days in the scenario. Longer arcs want
  process noise or stochastic accelerations, which do not exist here.
* **A priori.** Diagonal, and in the simulation the truth is drawn from it. A real a priori comes
  from a previous solution with its own correlations.
* **Not estimated.** Station positions, Earth orientation, troposphere and ionosphere, clock
  offsets and rates beyond one Doppler offset per pass, the position of the VLBI calibrators, the
  planetary ephemeris, any gravity field or GM. Each of these is solved for or considered in real
  orbit determination.
* **Observables.** The simulated Doppler is instantaneous (what open-loop PRIDE detections are),
  not a count mean; in a fit of measured count means the computed value is doppio's mean and the
  partial the value at mid-count. No ranging, so the line of sight of the scenario stays at 25 km
  with VLBI (202 km without); one VLBI delay per baseline and epoch with white noise, where a real
  phase-referenced point comes out of an image made from many baselines and its errors are common
  to them. A fit of measured data takes such points as sky offsets, with the same white noise.
* **The filter** is an epoch-state filter linearised about the batch solution. It cannot track
  anything the batch could not.
* **This is not agency orbit determination.** MONTE, GODOT and GINS model the spacecraft, the
  media and the Earth to a level that took decades; tibro is a one-day estimator that gets the
  geometry and the statistics right on simulated data and says so.
* **What `tibro fit` is not.** It is that estimator pointed at real Doppler, with the same eight
  kinds of parameter and nothing else to absorb what the model lacks: no drag, no manoeuvres, no
  empirical accelerations, no process noise, no station or media parameters. Its dynamics were
  compared with a real orbit on one arc of 3.8 hours (above); everywhere else they are unvalidated,
  and a fit that passes its verdict there has passed a test of gross failure, not of accuracy. Its
  sigmas are formal: white noise at the sigma the job gives, a force model without error. And it
  is not a reduction of VLBI data: it takes delays or sky offsets that something else measured,
  each with white noise per point and, for sky offsets, one constant per component.

## Prior art

The estimator is commodity. Weighted least squares with a state-transition matrix is in Tapley,
Schutz and Born; square-root filtering is Bierman 1977; open implementations exist in Tudat
(TU Delft, C++ with Python bindings), Orekit, GMAT, and in Rust in Nyx (which is AGPL: tibro
neither depends on it nor contains any of it, and the same goes for Tudat).

The real-data appendix is not a first. An EPSC 2026 abstract (Sánchez Rodríguez, Dirkx,
Bocanegra, Molera Calvés, Cimò, Fayolle, Gisolfi, Gurvits and LeMaistre,
[EPSC2026-166](https://doi.org/10.5194/epsc2026-166)) reports orbit determination and an estimate
of the GM of Phobos for the same Mars Express fly-by, from the conventional closed-loop Doppler and
from the PRIDE open-loop Doppler of EVN experiment GR035, with Tudat: far more than is done here.
tibro fits one pass of closed-loop data from that fly-by, the two-way Doppler of DSS-63 in a DSN
orbit data file. It compares nothing with that work and contains none of its code. What it reproduces is
doppio's published residuals for that pass, in step (a2) below.

What is particular here: it is pure Rust on doppio's observables; the near-field VLBI delay goes in
as a direct observable with an analytic Jacobian, no intermediate position on the sky; the Doppler
is the relativistic two/three-way chain doppio checked against real data at the mHz level; and it
has a terminal screen.

## The Mars Express appendix

One real pass, to see what the propagator and the partials are worth outside their own simulation:
Mars Express at DSS-63 on 2013-12-29 (experiment GR035, Duev et al. 2016), 3.6 h of two-way X-band
Doppler at 1 s around apocentre, with the fly-by of Phobos four minutes before the end.

```
tibro mex --odf examples/m00odf0l1a_odf_133630350_00.dat
```

It needs doppio's whole pipeline (troposphere, ionosphere, Earth orientation, the reader of DSN
orbit data files), as `tibro fit` does. Nothing it reads is in this repository except the gravity
field: the orbit data file is public at the NASA PDS (the URL is printed if the file is missing),
the two orbits of Mars Express (ROB and ESOC), `mar099s.bsp`, Earth orientation and the media files
come through doppio's data store: on a first run about 140 MB of kernels (`mar099s.bsp` 67.6 MB,
the ROB orbit 50.7, the ESOC orbit 21.1), each announced before it is fetched, and the smaller
Earth-orientation and media files doppio fetches itself. A missing input is an error that names it
and its source. On later runs doppio asks for a fresh Earth-orientation file once the stored one is
a day old, and the command stops if it cannot get it; `DOPPIO_OFFLINE=1` runs from the store as it
is. After a month it also asks for a fresh leap-second list, and goes on without it. The run pasted
here took 25 s on a laptop busy with other builds (17 s on a quiet one, before step (b) became a
job that reads its inputs again).

```
(a1) propagation from the ROB state, 2013-12-29 03:36:00 to 07:26:00 TDB, against the ROB kernel at its 20-s nodes
     Mars to degree 20 (MRO120F), Phobos, Deimos, Sun and planets as point masses, SRP scale fitted, state not adjusted
  GM 42828.3748574 km3/s2 (the label of the field): max 0.284 m, end 0.284 m (radial +0.221, along -0.158, cross +0.082), Cr A/m 0.0350 m2/kg
  GM 42828.3752140 km3/s2 (what the ROB orbit implies): max 0.109 m, end 0.109 m (radial +0.092, along +0.053, cross +0.027), Cr A/m 0.0357 m2/kg
  gate 1 m, on the label GM: PASS
(a2) DSS-63 two-way Doppler of pass 1 through doppio's pipeline, observed minus computed: mean, sd, trend per hour, mHz
                                                whole pass, n = 12909   received before 07:19:30 UTC, n = 12670
  ESOC kernel                             -2.6550    4.6611    -3.272      -2.5544    4.3122    -3.285
  ROB kernel                              +1.0512    3.3586    +0.622      +1.1116    2.8014    +0.765
  tibro from the ROB state, label GM      +1.2542    3.3860    +1.090      +1.1912    2.9253    +1.045
  tibro from the ROB state, GM of ROB     +1.0914    3.2384    +0.698      +1.0631    2.7784    +0.691
  harness: doppio's own verification has +1.0512 mHz, sd 3.3586, n = 12909 for the ROB kernel: reproduced
  gate before the fly-by, 0.1 mHz in mean and sd against ROB, on the GM of ROB: 0.049 and 0.023 mHz: PASS (with the label GM: 0.080 and 0.124)
  gate over the whole pass, 0.3 and 0.4 mHz: 0.040 and 0.120 mHz: PASS (with the label GM: 0.203 and 0.027)
(b) fit of the pass before the fly-by (received before 07:10:00 UTC) from the ESOC orbit, force model of (a1) with the label GM
  12100 observations at 1 s, none thinned, each weighted with 2.76 mHz (the sd of the ROB residuals); 3 iterations
  a priori: the ESOC state at 03:36:00 TDB with 2 km and 0.2 m/s per axis (ROB and ESOC are up to 0.67 km and 0.102 m/s apart on this arc), SRP scale 1 +- 0.3 on Cr A/m = 0.035 m2/kg, offset 0 +- 5 mHz
  pre-fit  O-C: 60-s means -2.463 mHz, sd 3.531, trend -3.486 mHz/h (202 of them); at 1 s sd 4.370 mHz
  post-fit O-C: 60-s means -0.001 mHz, sd 0.715, trend +0.002 mHz/h (202 of them); at 1 s sd 2.671 mHz
  estimate: offset -0.504 +- 4.994 mHz, Cr A/m 0.0311 +- 0.0097 m2/kg, state moved by 2112.9 m and 132.94 mm/s from ESOC
  position at mid-arc (2013-12-29T05:24:00.000 TDB), m:   estimate - ESOC  estimate - ROB  formal sigma  a priori sigma   ratio
    east                                      -1764.9         -1251.3        1010.5          2536.6  0.3984
    north                                     +1174.6          +832.2         671.9          3517.1  0.1910
    line of sight                                -1.3            -0.4           1.0          1772.1  0.0006
    long axis of the sky ellipse              -2120.0         -1502.8        1213.5          1735.6  0.6992
    short axis of the sky ellipse                +0.9            +0.2           0.4          3973.9  0.0001
  One direction on the sky is hardly constrained by this arc: along the long axis of the error ellipse (position angle 124 deg, 90.0 deg from the direction of Mars on the sky: the orbit turned about the line of sight) the formal sigma is 0.70 of the a priori one, against 0.0006 along the line of sight and 0.0001 along the short axis, and the estimate is 1.50 km from the ROB orbit there (the ESOC a priori: 0.62 km). The Doppler offset is not determined either: it keeps 0.999 of its a priori sigma.
  The formal sigmas assume white noise at 1 s, which these data are not: the residuals of the fit are 2.67 mHz at 1 s and their 60-s means scatter by 0.71 mHz, where white noise would leave 0.34.
  Not an independent test: the ROB orbit was computed from closed-loop Doppler of Mars Express (EPSC2026-166 says so), very probably with this pass among it. What is reproduced is doppio's own residuals, in (a2). Orbit determination on this fly-by was done before and far more fully, from the closed-loop and the PRIDE open-loop Doppler, with Tudat (EPSC2026-166); nothing here is compared with that work.
wrote out/mex.json
```

**(a1) The propagator against a precise orbit.** Mars-centred, the MRO120F field to degree 20 in
the IAU 2000 frame, Phobos and Deimos as point masses, the Sun and planets, a cannonball. From the
state of the ROB orbit, nothing adjusted but the SRP scale: 0.28 m after 3.8 h. The gate is 1 m.
Three values of "the GM of Mars" are within reach and differ at the metre level here
(`fixtures/gravity/README.md`); the ROB orbit behaves as if it had been computed with a fourth, the
Mars-system GM of DE430, with which the 0.28 m becomes 0.11 m. The kernel does not say.

**(a2) Doppler through doppio.** Observed minus computed with `doppio::Context::doppler`, count
means, media and all, on the 12909 observations doppio's own verification selects. With the ROB
kernel it gives doppio's published +1.0512 mHz and 3.3586 mHz to the last digit, which is the proof
that this harness is doppio's. With tibro's propagation in place of the kernel (GM of ROB): +1.09
and 3.24 over the pass, and before the fly-by +1.06 and 2.78 against +1.11 and 2.80: 0.049 and
0.023 mHz from the ROB numbers, inside the gate of 0.1. That gate is applied on what the program
calls the GM of ROB: the Mars-system GM of DE430, a preset. No command here fits a GM. The ROB
orbit behaves as if it had been computed with that value (0.11 m against 0.28 m in (a1)), and the
choice can absorb other radial error of the model (the field is cut at degree 20 and turned with
the IAU frame, not its own). With the GM on the label of the field the two are 0.080 and 0.124: the
scatter misses the gate by 0.024 mHz. The propagated orbit fits the data a little better through
the fly-by than the kernel it started from (3.24 against 3.36 mHz); why the ROB kernel departs from
a clean point-mass kick there is not established.

**(b) A fit.** This step is a job for `tibro fit`, built in memory: the fit of
`examples/gr035-odf.json`, with the weight that (a2) has just measured (a test requires the two to
agree to the last digit). From the ESOC operational orbit as a priori (2 km and 0.2 m/s per axis:
ROB and ESOC are 0.67 km apart on this arc), the pass before the fly-by, 12100 points: the 60-s
means go from a trend of -3.5 mHz/h and a scatter of 3.5 mHz to no trend and 0.7 mHz. At mid-arc
two directions come out with formal sigmas of a metre or less, from weights that assume white noise
(below): the line of sight, 1.0 m, and the short axis of the error ellipse on the sky, 0.4 m. The
estimate is 0.4 m and 0.2 m from the ROB orbit there; the a priori was already within a metre of it
in both. The long axis is another matter: the fit moved the spacecraft by 2.1 km along it and ended
1.5 km from the ROB orbit where the a priori was 0.6 km from it, with a formal sigma of 1.2 km,
0.70 of the a priori. That axis is 90.0 degrees from the direction of Mars on the sky: it is the
orbit turned about the line of sight, which this pass from one station hardly sees. What it reports
in that direction is the a priori plus noise. That is the argument for VLBI, made by its absence.
(Its presence, with the sky offsets of the same session: Fitting measured data, above.)

What is predicted and what is differentiated are not the same thing here: the computed values are
doppio's (the mean over each 1-s count, with the media, at the coordinates doppio's verification
adopts for the station: DSN 810-005, tied locally to ITRF2020), the partials tibro's (the
instantaneous two-way ratio in vacuum at the same station, scaled by the transmitted carrier), on
a pass whose uplink is not ramped.

What this is not: an independent test (the ROB orbit was computed from closed-loop Doppler of Mars
Express, as EPSC2026-166 says of it, very probably with this pass among it), a first (that
abstract reports orbit determination and the GM of Phobos for this fly-by, from closed-loop and
PRIDE open-loop Doppler, with Tudat), or a statement about accuracy (the formal sigmas assume
white noise at 1 s; the 60-s means scatter by 0.71 mHz where white noise would leave 0.34). Not
attempted: the fly-by itself, the GM of Phobos, the passes of the other stations. (Six minutes of
Hartebeesthoek and the VLBI positions of that session are fitted with this pass in Fitting
measured data, above; whether those positions decide between the two orbits depends on which
orbit they were measured from, and that is not recorded.)

Unit tests of `mars` (no data needed): the frame against a rotation from SPICE, the field at degree
2 and 20 against accelerations from an independent recursion in Python.
