# Mars gravity field

`jgmro_120f_deg20.tab` is the head of `jgmro_120f_sha.tab`, the JPL Mars gravity field MRO120F
(degree and order 120): its header line and the 230 rows of degree 1 to 20, byte for byte (fixed
records with trailing blanks and CR LF, as archived). 28304 bytes of 900604;
sha256 of the full file `ddd3de9c30d75879fe37aa17a1149e7c96c141c095962954cb7ea865a2c025b6`,
of this cut `bb3ac9cb8da90f03e3d845c4fd954972ac50996e115ce7ee438b608ed252cfc0`.

Source: NASA Planetary Data System, Geosciences Node, data set `MRO-M-RSS-5-SDP-V1.0`,
<https://pds-geosciences.wustl.edu/mro/mro-m-rss-5-sdp-v1/mrors_1xxx/data/shadr/jgmro_120f_sha.tab>
(label `jgmro_120f_sha.lbl` next to it), fetched 2026-11-30. The label states no terms of use.

Credit, as the label gives it: Konopliv et al. (2020), Detection of the Chandler wobble of Mars from
orbiting spacecraft, Geophysical Research Letters 47, e2020GL090568,
<https://doi.org/10.1029/2020GL090568>.

Format: line 1 is reference radius [km], GM [km^3/s^2], its uncertainty, degree, order,
normalisation flag (1: fully normalised), reference longitude and latitude; then
`degree, order, C, S, sigma C, sigma S`, starting with two zero rows of degree 1.

What the label says and `src/mars.rs` relies on: reference radius 3396.0 km; coefficients fully
normalised; the degree-2 coefficients do not include the permanent tide (k2 = 0.169); the frame of
the coefficients is the Mars-fixed frame of Konopliv et al. (2006) with the orientation angles of
this solution, not an IAU frame (`src/mars.rs` says what that is worth).

Three values of the GM of Mars are within reach, and they are not interchangeable at the metre level
over a few hours of a Mars Express orbit:

| GM, km^3/s^2 | what it is |
|---|---|
| 42828.3756640 | the header of the file: Mars with Phobos and Deimos |
| 42828.3748574 | the label: Mars alone. `mars::GM` |
| 42828.3736207 | `BODY499_GM` of NAIF's `gm_de440.tpc` (doppio's default for 499) |

tibro uses the label's value for Mars alone, as the field's own. One exception, and it is named
where it is made: `tibro mex` compares its propagation with the orbit of the Royal Observatory of
Belgium also with 42828.375214 (the Mars-system GM of DE430 and DE431), the value that orbit behaves
as if it had been computed with (`mex::GM_ROB`), and applies its Doppler gate to that run.
