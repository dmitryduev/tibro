//! What `tibro sim` and `tibro fit` return and write, and `tibro play` reads: one scenario, its
//! estimates, and for each the history of the sequential filter. The simulation has two estimates
//! (Doppler only, Doppler plus VLBI) and knows the truth. A fit of measured data has one, no truth,
//! and a [`Verdict`]; where the simulation gives a difference from the truth, a fit gives the
//! difference from its a priori. A fit's [`Report`] is its solution: `tibro::Solution`.
//!
//! Units are the ones a reader wants on a screen: kilometres, hours, mHz, picoseconds, degrees.
//! The plane of the sky is that of the geocentre at the mapping epoch: east = increasing right
//! ascension, north = increasing declination, the third axis along the line of sight.

use serde::{Deserialize, Serialize};

/// Version of this layout; a reader refuses any other.
pub const SCHEMA: u32 = 1;

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Report {
    pub schema: u32,
    /// Version of tibro that wrote the file.
    pub tibro: String,
    pub scenario: ScenarioInfo,
    /// The simulation: Doppler only first, then Doppler plus VLBI. A fit: its one estimate.
    pub solutions: Vec<Estimate>,
    /// Only in a fit of measured data (`tibro fit`): how it judged itself.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub verdict: Option<Verdict>,
}

/// What `tibro fit` says of its own fit.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Verdict {
    /// True if the post-fit residuals of every input have an rms of at most `limit` times the sigma
    /// they were weighted with. False: the solution is not a fit of these data, its estimate and
    /// formal sigmas mean nothing, and `tibro fit` ended with exit code 2.
    pub pass: bool,
    pub limit: f64,
    pub inputs: Vec<Input>,
}

/// One input of a fit: Doppler at one station, the delays of one baseline, or one component of
/// sky offsets.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Input {
    /// `doppler`, `delay` or `sky`.
    pub kind: String,
    /// The receiving station, the baseline as "A-B", or the component (`RA cos Dec`, `Dec`).
    pub name: String,
    /// The name of the file the rows came from; empty if the job carried them.
    pub source: String,
    /// `two-way` or `three-way` for Doppler; empty otherwise.
    pub link: String,
    /// Rows read (Doppler: of this station, inside the clip window), rows left by the coherent arc
    /// and the clip on the a priori orbit (other kinds are not clipped), and rows fitted.
    pub read: usize,
    pub selected: usize,
    pub fitted: usize,
    /// The unit of the next five: `mHz`, `ps` or `mas`.
    pub unit: String,
    /// The noise each row was weighted with.
    pub sigma: f64,
    /// Observed minus computed, before the fit (a priori orbit) and after it: mean and rms.
    pub pre_mean: f64,
    pub pre_rms: f64,
    pub post_mean: f64,
    pub post_rms: f64,
    /// `post_rms / sigma`: what the verdict is about.
    pub post_rms_over_sigma: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ScenarioInfo {
    /// Name on the command line, e.g. `juice-cruise`.
    pub name: String,
    /// One line for a header.
    pub title: String,
    pub target: String,
    /// Epoch of the estimated state (TDB, ISO 8601).
    pub epoch: String,
    /// Length of the tracking arc [h].
    pub arc_hours: f64,
    /// The ellipse is the position uncertainty at this time [h from the epoch].
    pub map_hours: f64,
    /// Geocentric distance [au] and declination [deg] at the mapping epoch.
    pub range_au: f64,
    pub declination_deg: f64,
    /// Doppler: white noise per point [mHz at X band], spacing of the points [s], and the
    /// 1-sigma of the constant offset of each pass [mHz]. In a fit the first two are those of the
    /// first input, and the third the a priori sigma of the offset of each input.
    pub doppler_sigma_mhz: f64,
    pub doppler_step_s: f64,
    pub doppler_bias_mhz: f64,
    /// VLBI: mean noise of a baseline delay [ps], and what one VLBI point (all its baselines) is
    /// worth on the sky, 1-sigma (east, north) [mas], computed from the partials. Zero in a fit,
    /// which takes no VLBI.
    pub vlbi_sigma_ps: f64,
    pub vlbi_point_mas: [f64; 2],
    /// A priori 1-sigma of the position [km] and velocity [m/s] at the epoch, per axis.
    pub prior_pos_km: f64,
    pub prior_vel_m_s: f64,
    /// Stations, as "NAME (role)".
    pub stations: Vec<String>,
    /// Seed of the simulated noise; a fit has none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seed: Option<u64>,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Estimate {
    /// `doppler` or `doppler+vlbi`.
    pub name: String,
    /// For a legend: "Doppler only", "Doppler + VLBI".
    pub label: String,
    /// Estimated parameters with their units, e.g. "x [km]", "bias pass 2 [mHz]": the constant
    /// offsets first (the simulation: one per Doppler pass; a fit: one per Doppler input, then one
    /// per input of sky offsets, in their order), then the scale of the radiation pressure, then
    /// position and velocity at the epoch.
    pub params: Vec<String>,
    /// Per parameter, in the units of `params`: the simulated truth (empty in a fit: nobody knows
    /// it), the a priori value, the estimate and its formal 1-sigma.
    pub truth: Vec<f64>,
    pub prior: Vec<f64>,
    pub estimate: Vec<f64>,
    pub sigma: Vec<f64>,
    /// Formal covariance, same order and units as `params`.
    pub covariance: Vec<Vec<f64>>,
    /// Gauss-Newton iterations of the batch fit.
    pub iterations: usize,
    /// Largest difference between the batch and the sequential solution, in units of the formal
    /// sigma of each parameter.
    pub batch_vs_sequential: f64,
    /// The sequential filter after each chunk of observations, in time order; the first frame is
    /// the a priori alone.
    pub frames: Vec<Frame>,
    pub residuals: Vec<Residual>,
    pub stats: Vec<ResidualStats>,
}

/// The state of knowledge after the observations up to `t_hours`.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Frame {
    /// Time of the last observation taken in [h from the epoch].
    pub t_hours: f64,
    /// What arrived last: `prior`, `doppler` or `vlbi` (a delay, or in a fit a sky offset).
    pub event: String,
    /// Observations taken in so far.
    pub n_doppler: usize,
    pub n_vlbi: usize,
    /// 1-sigma error ellipse on the plane of the sky at the mapping epoch.
    pub ellipse: Ellipse,
    /// Estimate minus truth on the sky at the mapping epoch (east, north) [km]; in a fit, estimate
    /// minus a priori.
    pub offset_km: [f64; 2],
    /// 1-sigma of the position at the mapping epoch along east, north and the line of sight [km].
    pub sigma_pos_km: [f64; 3],
    /// 1-sigma of the velocity at the mapping epoch along the same axes [mm/s].
    pub sigma_vel_mm_s: [f64; 3],
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
pub struct Ellipse {
    /// Semi-major and semi-minor axis [km].
    pub a_km: f64,
    pub b_km: f64,
    /// Position angle of the major axis [deg], from north through east, in [0, 180).
    pub pa_deg: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct Residual {
    /// Reception time [h from the epoch].
    pub t_hours: f64,
    /// `doppler` [mHz], `vlbi` (a baseline delay) [ps] or, in a fit, `sky` (a sky offset) [mas].
    pub kind: String,
    /// Receiving station, the baseline as "A-B", or the component of a sky offset.
    pub station: String,
    /// Observed minus computed before the fit (a priori orbit) and after it.
    pub pre: f64,
    pub post: f64,
    /// The noise the observation was weighted with, same unit.
    pub sigma: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
pub struct ResidualStats {
    /// `doppler`, `vlbi` or `sky`.
    pub kind: String,
    pub n: usize,
    /// Root mean square before and after the fit, in the unit of the kind.
    pub pre_rms: f64,
    pub post_rms: f64,
    /// Post-fit rms in units of the weighting sigma (1 for a consistent fit) and the lag-1
    /// autocorrelation of the post-fit residuals (0 for white noise).
    pub post_normalised: f64,
    pub post_lag1: f64,
}

impl Report {
    pub fn from_json(text: &str) -> anyhow::Result<Report> {
        let report: Report = serde_json::from_str(text)?;
        anyhow::ensure!(report.schema == SCHEMA, "report schema {} (this tibro reads {SCHEMA})", report.schema);
        Ok(report)
    }
}
