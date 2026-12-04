"""tibro: orbit determination on top of doppio.

    import tibro
    job = tibro.Job.load("job.json")       # or tibro.Job(...), built here
    solution = tibro.fit(job)              # a tibro.Solution
    solution.save("solution.json")
    tibro.play(solution)                   # the screen

`Job` and `Solution` are plain typed objects; a JSON file is how they are kept, not the
interface. The fit itself is done by the program `tibro`, which is installed with this
module and is handed the job on its standard input. `help(tibro.Job)` and its inputs
(`Doppler`, `Delays`, `SkyOffsets`, `Uplink`, `Prior`) describe a job field by field, as
`tibro fit --help` does.
"""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
import subprocess
import sys
import sysconfig
import typing
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence

__all__ = [
    "Job", "Prior", "Uplink", "Doppler", "Delays", "SkyOffsets",
    "Solution", "Verdict", "Input", "Estimate", "Frame", "Ellipse", "Residual", "Stats", "Scenario",
    "fit", "play", "program", "Refused", "NotAFit",
]  # fmt: skip


def _plain(value):
    """A value as JSON takes it: lists for any sequence (numpy arrays too), ISO text for times."""
    if isinstance(value, _Record):
        return value.to_dict()
    if isinstance(value, dict):
        return {key: _plain(item) for key, item in value.items()}
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    if isinstance(value, os.PathLike):
        return os.fspath(value)
    if hasattr(value, "isoformat"):
        return value.isoformat()
    if hasattr(value, "tolist"):
        return _plain(value.tolist())
    return [_plain(item) for item in value]


def _typed(kind, value):
    """`value`, as read from JSON, as the annotation `kind` wants it."""
    if value is None:
        return None
    if typing.get_origin(kind) is typing.Union:
        kind = next(arg for arg in typing.get_args(kind) if arg is not type(None))
    if typing.get_origin(kind) is list:
        return [_typed(typing.get_args(kind)[0], item) for item in value]
    if isinstance(kind, type) and issubclass(kind, _Record) and isinstance(value, dict):
        return kind.from_dict(value)
    return value


class _Record:
    """What `Job`, `Solution` and their parts share: a dict and a JSON file, there and back."""

    @classmethod
    def from_dict(cls, data: dict):
        """An object from the dict its JSON parses to. A key it does not know is an error."""
        kinds = typing.get_type_hints(cls)
        names = {f.metadata.get("key", f.name): f.name for f in dataclasses.fields(cls)}
        unknown = sorted(set(data) - set(names))
        if unknown:
            raise TypeError(f"{cls.__name__} has no {', '.join(unknown)} (it has {', '.join(names)})")
        return cls(**{names[key]: _typed(kinds[names[key]], value) for key, value in data.items()})

    def to_dict(self) -> dict:
        """The dict that is this object's JSON. What is None, or an empty list by default, is left out."""
        out = {}
        for f in dataclasses.fields(self):
            value = getattr(self, f.name)
            empty = f.default_factory is not dataclasses.MISSING and value == f.default_factory()
            if value is not None and not empty:
                out[f.metadata.get("key", f.name)] = _plain(value)
        return out

    @classmethod
    def load(cls, path):
        """Read one from a JSON file."""
        with open(path) as file:
            return cls.from_dict(json.load(file))

    def save(self, path) -> None:
        """Write it as a JSON file."""
        with open(path, "w") as file:
            json.dump(self.to_dict(), file)


@dataclass
class Prior(_Record):
    """A priori 1-sigma of what a fit estimates.

    srp_scale     of the scale of the radiation pressure, which starts at 1
    position_m    of the position at the epoch, per axis [m]
    velocity_m_s  of the velocity at the epoch, per axis [m/s]
    offset_hz     of the frequency offset of each Doppler input [Hz]; needed if there is one

    The a priori state itself is the orbit the job names, at the epoch.
    """

    srp_scale: float
    position_m: float
    velocity_m_s: float
    offset_hz: Optional[float] = None


@dataclass
class Uplink(_Record):
    """The station that transmitted, and its frequency: needed by Doppler inputs.

    station          its name, as doppio's catalogue has it (DSS63, CEBREROS, ...)
    odf              a DSN Orbit Data File, with
    dsn_station      the number of the ramp group to take from it, like 63; or
    table            a ramp table: per line start and stop (date, time; station UTC), the
                     frequency at the start [Hz], the rate [Hz/s] and the station; or
    constant_hz      an unramped carrier [Hz]. Exactly one of the three.
    turnaround       the ratio of the transponder as two numbers. Default: [880, 749], X/X.
    coherent_tx_utc  [from, to]: rows transmitted outside are left out. Default: the whole
                     frequency history (that of an orbit data file also covers times at which
                     the station did not transmit).
    """

    station: str
    odf: Optional[str] = None
    dsn_station: Optional[int] = None
    table: Optional[str] = None
    constant_hz: Optional[float] = None
    turnaround: Optional[Sequence[float]] = None
    coherent_tx_utc: Optional[Sequence[str]] = None


@dataclass
class Doppler(_Record):
    """Doppler received at one station, with one constant frequency offset to estimate.

    station      the receiving station. The uplink station makes it two-way, any other three-way.
    sigma_hz     the noise each row is weighted with [Hz]: the scatter expected of one row about
                 a good orbit. The verdict measures against it.

    The rows are in a file:
    format       "odf", the count means of a DSN Orbit Data File, or "fdets", PRIDE frequency
                 detections (instantaneous)
    file         its path
    dsn_station  the DSN number of the station, like 63 (odf only, and needed there)

    or here:
    utc          reception times, station UTC, at mid-count (ISO text, or datetimes)
    hz           the received sky frequencies [Hz], as many
    count_s      the count of every row [s]. Default: none, the values are instantaneous.

    fit_utc      [from, to): the rows to fit. Default: all.
    clip_utc     [from, to): the rows the clip takes its statistics from. Default: fit_utc.
    clip_hz      rows whose residual on the a priori orbit is further than this from the median
                 of the input are dropped [Hz]. Default: 0.5.
    """

    station: str
    sigma_hz: float
    format: Optional[str] = None
    file: Optional[str] = None
    dsn_station: Optional[int] = None
    utc: Optional[Sequence[Any]] = None
    hz: Optional[Sequence[float]] = None
    count_s: Optional[float] = None
    fit_utc: Optional[Sequence[str]] = None
    clip_utc: Optional[Sequence[str]] = None
    clip_hz: Optional[float] = None


@dataclass
class Delays(_Record):
    """Near-field VLBI delays of one baseline.

    stations  the two stations, [first, second]
    utc       the times at which the wavefront reaches the first (ISO text, or datetimes)
    delay_s   arrival at the second minus arrival at the first [s], as many. In vacuum: media
              and clocks have been taken out by whoever measured them.
    sigma_s   the noise each delay is weighted with [s]
    fit_utc   [from, to): the rows to fit. Default: all.
    """

    stations: Sequence[str]
    utc: Sequence[Any]
    delay_s: Sequence[float]
    sigma_s: float
    fit_utc: Optional[Sequence[str]] = None


@dataclass
class SkyOffsets(_Record):
    """One component of where the spacecraft is on the sky, measured minus a reference orbit:
    what phase-referenced imaging delivers.

    component         "ra_cosdec" (along increasing right ascension) or "dec"
    utc               the times of the observations (ISO text, or datetimes)
    mas               the offsets [mas], as many
    sigma_mas         the noise each offset is weighted with [mas]
    offset_sigma_mas  a priori 1-sigma of one constant offset of this input [mas], which is
                      estimated: what all its points have in common (the planet's ephemeris,
                      the calibrator's position). A tiny number: no constant.
    reference         the orbit the offsets are measured from, a spacecraft of the job's
                      `doppio`. Default: the job's own a priori orbit.
    fit_utc           [from, to): the rows to fit. Default: all.
    """

    component: str
    utc: Sequence[Any]
    mas: Sequence[float]
    sigma_mas: float
    offset_sigma_mas: float
    reference: Optional[str] = None
    fit_utc: Optional[Sequence[str]] = None


@dataclass
class Job(_Record):
    """What to fit, and how. `tibro.fit(job)` takes one.

    spacecraft   the name of the spacecraft in `doppio`
    doppio       doppio's own configuration, as a dict. The a priori orbit goes here:
                 {"spacecraft": [{"name": "mex", "mission": "mex"}]}, with one orbit source out
                 of "kernels" (SPK files, with "id", the NAIF id), "mission" (an ESA mission:
                 its orbit is fetched), "horizons" (a JPL Horizons vector table) and "oem" (a
                 CCSDS orbit ephemeris message). Station coordinates other than the catalogue's:
                 {"stations": {"override": [{"name": ..., "position": [x, y, z], ...}]}}.
    epoch_tdb    epoch of the estimated state, TDB (ISO text). Not later than the moment the
                 first fitted signal left the spacecraft.
    arc_s        length of the propagated arc from the epoch [s]. It must reach the last row.
    dynamics     "mars20" (about Mars: its field to degree 20, Phobos, Deimos, the Sun and the
                 planets, radiation pressure on a sphere) or "cruise" (about the barycentre: the
                 Sun, the planets and the Moon, the Earth's J2, the same radiation pressure)
    cr_am_m2_kg  C_r A/m of the radiation pressure [m2/kg]; the fit estimates a scale on it
    prior_sigma  a `Prior`
    uplink       an `Uplink`, if there is Doppler
    doppler      a list of `Doppler`
    delays       a list of `Delays`
    sky_offsets  a list of `SkyOffsets`. At least one input in all.
    span_utc     [from, to]: the span doppio loads Earth orientation and media for.
                 Default: from the first to the last row.
    map_s        where the formal ellipse on the sky is taken [s from the epoch].
                 Default: the end of the arc.
    limit        the limit of the verdict: post-fit rms over sigma, per input. Default: 1.5.
    name         a name for the solution. Default: that of the file it was loaded from.

    Paths (`Doppler.file`, `Uplink.odf`, `Uplink.table`) are relative to the current directory.
    `Job.load` reads them relative to the job file and `save` writes them so.
    """

    spacecraft: str
    doppio: Dict[str, Any]
    epoch_tdb: str
    arc_s: float
    dynamics: str
    cr_am_m2_kg: float
    prior_sigma: Prior
    uplink: Optional[Uplink] = None
    doppler: List[Doppler] = field(default_factory=list)
    delays: List[Delays] = field(default_factory=list)
    sky_offsets: List[SkyOffsets] = field(default_factory=list)
    span_utc: Optional[Sequence[str]] = None
    map_s: Optional[float] = None
    limit: Optional[float] = None
    name: Optional[str] = None

    def _paths(self, move):
        for owner, names in [(self.uplink, ("odf", "table"))] + [(d, ("file",)) for d in self.doppler]:
            for name in names:
                if owner is not None and getattr(owner, name) is not None:
                    setattr(owner, name, move(os.fspath(getattr(owner, name))))

    @classmethod
    def load(cls, path):
        """Read a job from a JSON file: its paths are taken relative to that file, its name from it."""
        job = super().load(path)
        folder = os.path.dirname(os.path.abspath(path))
        job._paths(lambda file: os.path.relpath(os.path.join(folder, file)))
        if job.name is None:
            job.name = os.path.splitext(os.path.basename(path))[0]
        return job

    def save(self, path) -> None:
        """Write the job as a JSON file, its paths relative to that file."""
        folder = os.path.dirname(os.path.abspath(path))
        there = Job.from_dict(self.to_dict())
        there._paths(lambda file: os.path.relpath(os.path.abspath(file), folder))
        _Record.save(there, path)


@dataclass
class Input(_Record):
    """What a fit says of one of its inputs.

    kind       "doppler", "delay" or "sky"
    name       the receiving station, the baseline as "A-B", or the component
    source     the name of the file the rows came from; empty if the job carried them
    link       "two-way" or "three-way" for Doppler
    read       rows read (Doppler: of the station, inside the clip window)
    selected   rows left by the coherent arc and the clip (other kinds are not clipped)
    fitted     rows fitted
    unit       the unit of the next five: "mHz", "ps" or "mas"
    sigma      the noise each row was weighted with
    pre_mean, pre_rms    observed minus computed on the a priori orbit: mean and rms
    post_mean, post_rms  the same after the fit
    post_rms_over_sigma  what the verdict is about
    """

    kind: str
    name: str
    source: str
    link: str
    read: int
    selected: int
    fitted: int
    unit: str
    sigma: float
    pre_mean: float
    pre_rms: float
    post_mean: float
    post_rms: float
    post_rms_over_sigma: float


@dataclass
class Verdict(_Record):
    """How a fit judged itself.

    passed  True if the post-fit rms of every input is at most `limit` times its sigma.
            False: this is not a fit, and its estimate and sigmas mean nothing.
    limit   that limit
    inputs  a list of `Input`
    """

    passed: bool = field(metadata={"key": "pass"})
    limit: float
    inputs: List[Input]


@dataclass
class Ellipse(_Record):
    """A formal 1-sigma ellipse on the sky: semi-axes [km], position angle of the major one
    [deg], from north through east."""

    a_km: float
    b_km: float
    pa_deg: float


@dataclass
class Frame(_Record):
    """The sequential filter after the rows received up to `t_hours` [h from the epoch].

    event           what arrived last: "prior", "doppler" or "vlbi"
    n_doppler       Doppler rows taken in so far
    n_vlbi          delays and sky offsets taken in so far
    ellipse         the formal `Ellipse` on the sky of the geocentre, where the job maps it
    offset_km       the estimate minus the a priori there, along east and north [km]
    sigma_pos_km    formal sigma of the position along east, north and the line of sight [km]
    sigma_vel_mm_s  the same of the velocity [mm/s]
    """

    t_hours: float
    event: str
    n_doppler: int
    n_vlbi: int
    ellipse: Ellipse
    offset_km: List[float]
    sigma_pos_km: List[float]
    sigma_vel_mm_s: List[float]


@dataclass
class Residual(_Record):
    """One row of a fit: when it was received [h from the epoch], its kind ("doppler" in mHz,
    "vlbi" for a delay in ps, "sky" in mas), its station, baseline or component, observed minus
    computed before (`pre`) and after (`post`) the fit, and the sigma it was weighted with."""

    t_hours: float
    kind: str
    station: str
    pre: float
    post: float
    sigma: float


@dataclass
class Stats(_Record):
    """The residuals of one kind together: how many, their rms before and after the fit (mHz,
    ps or mas), the rms after it over sigma, and the lag-1 autocorrelation after it (0 for
    white noise)."""

    kind: str
    n: int
    pre_rms: float
    post_rms: float
    post_normalised: float
    post_lag1: float


@dataclass
class Estimate(_Record):
    """What was estimated.

    params      names with units: the offset of each Doppler input [mHz] and of each input of
                sky offsets [mas], in their order, the SRP scale, x, y, z [km] and vx, vy, vz
                [m/s] at the epoch (ICRF axes, relative to the centre of the dynamics)
    prior, estimate, sigma, covariance   in that order and those units. `sigma` and
                `covariance` are formal: white noise at the sigma each input was given, a force
                model without error.
    truth       empty: nobody knows it (a simulation does)
    iterations  Gauss-Newton iterations
    batch_vs_sequential  the same least squares solved two ways, apart by this [formal sigma]
    frames      a list of `Frame`: the fit as its rows arrived, which is what the screen plays
    residuals   a list of `Residual`
    stats       a list of `Stats`
    name, label   for the screen
    """

    name: str
    label: str
    params: List[str]
    truth: List[float]
    prior: List[float]
    estimate: List[float]
    sigma: List[float]
    covariance: List[List[float]]
    iterations: int
    batch_vs_sequential: float
    frames: List[Frame]
    residuals: List[Residual]
    stats: List[Stats]


@dataclass
class Scenario(_Record):
    """What was fitted, for the screen: the target, the epoch (TDB), the arc and where the
    ellipse is mapped [h], the geocentric distance [au] and declination [deg] there, the
    stations, the a priori sigmas, and the noise and spacing of the first Doppler input."""

    name: str
    title: str
    target: str
    epoch: str
    arc_hours: float
    map_hours: float
    range_au: float
    declination_deg: float
    doppler_sigma_mhz: float
    doppler_step_s: float
    doppler_bias_mhz: float
    vlbi_sigma_ps: float
    vlbi_point_mas: List[float]
    prior_pos_km: float
    prior_vel_m_s: float
    stations: List[str]
    seed: Optional[int] = None


@dataclass
class Solution(_Record):
    """What a fit returns, and what `tibro play` shows.

    verdict    a `Verdict`
    solutions  a list of one `Estimate`; `solution.fit` is that one
    scenario   a `Scenario`
    schema, tibro   the version of this layout and of the program that wrote it

    (A file written by `tibro sim` loads too: it has two estimates, a truth and no verdict.)
    """

    schema: int
    tibro: str
    scenario: Scenario
    solutions: List[Estimate]
    verdict: Optional[Verdict] = None

    @property
    def fit(self) -> Estimate:
        """The estimate of a fit."""
        return self.solutions[-1]


class Refused(RuntimeError):
    """The program could not fit the job. The message is the one line it printed."""


class NotAFit(RuntimeError):
    """The fit ran and failed its own verdict: the model did not explain the data.

    `solution` is what the fit made all the same; its estimate and its sigmas mean
    nothing. `solution.verdict` says which input failed, and by how much.
    """

    def __init__(self, message: str, solution: Solution):
        super().__init__(message)
        self.solution = solution


def program() -> str:
    """The path of the program `tibro` that came with this module."""
    name = "tibro.exe" if sys.platform == "win32" else "tibro"
    folders = [sysconfig.get_path("scripts"), sysconfig.get_path("scripts", f"{os.name}_user")]
    for folder in folders:
        path = os.path.join(folder, name)
        if os.path.isfile(path):
            return path
    path = shutil.which(name)
    if path is None:
        raise FileNotFoundError(f"the program {name} is not in {folders[0]}, {folders[1]} or on PATH")
    return path


def fit(job: Job) -> Solution:
    """Fit what a job describes, and return its solution.

    Raises `Refused` if the job cannot be fitted (the message is the program's one line), and
    `NotAFit` if the fit fails its own verdict, with the solution as `.solution`: a failed fit
    is never returned as if it were a result. What the program says of the fit goes to
    standard error when it is done.
    """
    if not isinstance(job, Job):
        raise TypeError("tibro.fit takes a tibro.Job (tibro.Job.load reads one from a file)")
    run = subprocess.run([program(), "fit", "-", "-o", "-"], input=json.dumps(job.to_dict()), capture_output=True, text=True)
    if run.returncode not in (0, 2):
        raise Refused(_last(run))
    sys.stderr.write(run.stderr)
    solution = Solution.from_dict(json.loads(run.stdout))
    if run.returncode == 2:
        failed = [i for i in solution.verdict.inputs if not i.post_rms_over_sigma <= solution.verdict.limit]
        worst = max(failed, key=lambda i: i.post_rms_over_sigma) if failed else None
        raise NotAFit(
            f"not a fit: the post-fit rms of {worst.name} is {worst.post_rms_over_sigma:.2f} of its sigma, "
            f"the limit is {solution.verdict.limit}" if worst else "not a fit",
            solution,
        )
    return solution


def play(solution: Solution, at: Optional[float] = None, size: str = "120x40") -> Optional[str]:
    """Show a solution on the screen of `tibro play`.

    Without `at` it plays in this terminal until q is pressed. With `at`, a fraction of the
    time axis from 0 to 1, nothing is played: the one frame there comes back as text of
    `size` columns by rows.
    """
    command = [program(), "play", "-"] + ([] if at is None else ["--at", str(at), "--size", size])
    out = None if at is None else subprocess.PIPE
    run = subprocess.run(command, input=json.dumps(solution.to_dict()), stdout=out, stderr=subprocess.PIPE, text=True)
    if run.returncode != 0:
        raise Refused(_last(run))
    return run.stdout


def _last(run) -> str:
    """Why the program gave up: the one line it printed."""
    lines = run.stderr.strip().splitlines() or [f"tibro ended with exit code {run.returncode}"]
    return lines[-1].removeprefix("Error: ")
