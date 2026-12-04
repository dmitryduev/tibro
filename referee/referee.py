# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "scipy", "jplephem"]
# ///
"""The referee of `tibro qualify`: numpy, scipy and jplephem, no code shared with tibro or doppio.

Reads the numbers `tibro qualify` wrote and redoes three things its own way:

1. the propagation of the truth orbit: DE440s read by jplephem, the same forces written out again
   (point masses, the closed form of J2, an inverse-square radiation pressure), scipy's DOP853;
2. the least-squares solve of the last Gauss-Newton iteration, by LAPACK's SVD (`numpy.linalg.lstsq`)
   on the rows tibro dumped (so it checks the solver, not the partials: those have their own check);
3. the chi-square test of the consistency runs, by `scipy.stats.kstest`.

Usage: uv run referee/referee.py out/qualify.json
"""

import json
import sys

import numpy as np
from jplephem.spk import SPK
from scipy import stats
from scipy.integrate import solve_ivp

q = json.load(open(sys.argv[1]))
r = q["referee"]
failed = 0


def check(what, value, limit):
    global failed
    ok = np.isfinite(value) and value <= limit
    failed += not ok
    print(f"  {what:<78} {value:>10.2e}  (limit {limit:.2g})  {'ok' if ok else 'FAILED'}")


# --- 1. propagation -------------------------------------------------------------------------------
kernel = SPK.open(r["kernel"])


def barycentric(body, et):
    """Position [m] of a NAIF body relative to the solar-system barycentre at TDB seconds past J2000."""
    jd, frac = 2451545.0, et / 86400.0
    if body in (399, 301):
        return 1e3 * (kernel[0, 3].compute(jd, frac) + kernel[3, body].compute(jd, frac))
    return 1e3 * kernel[0, body].compute(jd, frac)


gm_earth, radius, j2, pole = r["j2"]
pole = np.array(pole)


def rhs(t, y):
    x, et = y[:3], r["et0"] + t
    a = np.zeros(3)
    for body, gm in r["bodies"]:
        d = barycentric(body, et) - x
        a += gm * d / np.linalg.norm(d) ** 3
    u = x - barycentric(10, et)
    a += r["srp"] * u / np.linalg.norm(u) ** 3
    d = x - barycentric(399, et)
    rho, z = np.linalg.norm(d), d @ pole
    a += -1.5 * j2 * gm_earth * radius**2 / rho**5 * ((1 - 5 * z * z / rho**2) * d + 2 * z * pole)
    return np.concatenate([y[3:], a])


sol = solve_ivp(rhs, (0.0, r["seconds"][-1]), r["x0"], method="DOP853", rtol=1e-13, atol=1e-9, t_eval=r["seconds"])
theirs = np.array(r["states"])
print("4 referee (numpy, scipy, jplephem)")
check("propagation, 5 d: position against scipy DOP853 [m]", np.abs(sol.y[:3].T - theirs[:, :3]).max(), 1e-1)
check("propagation, 5 d: velocity against scipy DOP853 [m/s]", np.abs(sol.y[3:].T - theirs[:, 3:]).max(), 1e-7)

# --- 2. least squares -----------------------------------------------------------------------------
rows = np.array(r["rows"])
n = rows.shape[1] - 1
a = np.vstack([np.eye(n), rows[:, :n]])
b = np.concatenate([r["prior_rhs"], rows[:, n]])
step = np.linalg.lstsq(a, b, rcond=None)[0]
# formal sigma from the singular values, not from a triangular factor
_, s, vt = np.linalg.svd(a, full_matrices=False)
sigma = np.sqrt(((vt.T / s) ** 2).sum(axis=1))
check("least squares: step against LAPACK's SVD solve, in sigma", np.abs((step - r["step"]) / sigma).max(), 1e-6)
check("least squares: formal sigma against the SVD, relative", np.abs(sigma / np.array(r["sigma"]) - 1).max(), 1e-6)

# --- 3. consistency -------------------------------------------------------------------------------
for label, key in (("Doppler only", "nees_doppler"), ("Doppler + VLBI", "nees_vlbi")):
    p = stats.kstest(q[key], "chi2", args=(6,)).pvalue
    print(f"  {label}: {len(q[key])} runs, mean {np.mean(q[key]):.3f}, Kolmogorov-Smirnov p-value against chi-square(6) {p:.3f}")
    check(f"  1 - p, {label} (a consistent estimator stays under 0.99)", 1 - p, 0.99)

print(f"referee: {'all ok' if not failed else f'{failed} FAILED'}")
sys.exit(1 if failed else 0)
