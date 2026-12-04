#!/bin/sh
# Installs a wheel into a fresh virtual environment and checks what a user gets from it: the
# program, the Python module over it, and the crate's version in the program.
#
#   tools/smoke_wheel.sh dist/*.whl          (PYTHON=python3.12 picks the interpreter)
#
# A fit of real data through the module runs only where doppio's data store already has the kernels
# of the example (nothing is fetched here); elsewhere the module is checked on the committed
# solution, on every example job, and on a job the program refuses.
set -eu
wheel=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
root=$(cd "$(dirname "$0")/.." && pwd)
version=$(sed -n 's/^version = "\(.*\)"/\1/p' "$root/Cargo.toml" | head -1)

tmp=$(mktemp -d "${TMPDIR:-/tmp}/tibro-smoke.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
venv=$tmp/venv
"${PYTHON:-python3}" -m venv "$venv"
"$venv/bin/pip" install --quiet "$wheel"
cd "$venv"                                   # not the repository: the import must be the installed one

test "$(bin/tibro --version)" = "tibro $version"
test "$(bin/python -m tibro --version)" = "tibro $version"
# the screen, from the installed program: no data store, no network
test "$(DOPPIO_OFFLINE=1 bin/tibro play "$root/fixtures/gr035-ht.json" --at 1 --size 80x24 | wc -l)" -eq 24
bin/python - "$root" <<'PY'
import dataclasses, glob, json, os, subprocess, sys

import tibro

root = sys.argv[1]
assert os.path.dirname(tibro.program()) == os.path.join(sys.prefix, "bin"), tibro.program()

# Every example job through the objects and through the program (read, not fitted), and every field
# of the objects in the program's help: the two descriptions of a job cannot drift apart unnoticed.
examples = sorted(glob.glob(f"{root}/examples/*.json"))
assert len(examples) == 6, examples
for path in examples:
    job = tibro.Job.load(path)
    assert tibro.Job.from_dict(job.to_dict()) == job, path
    check = subprocess.run([tibro.program(), "fit", "-", "--check"], input=json.dumps(job.to_dict()), capture_output=True, text=True)
    assert check.returncode == 0, (path, check.stderr)
said = subprocess.run([tibro.program(), "fit", "--help"], capture_output=True, text=True).stdout
for kind in (tibro.Job, tibro.Prior, tibro.Uplink, tibro.Doppler, tibro.Delays, tibro.SkyOffsets):
    for f in dataclasses.fields(kind):
        assert f.name in said and f.name in kind.__doc__, f"{kind.__name__}.{f.name} is not in the help or in its docstring"

# a job is refused with the program's one line; a key the objects do not have is refused here
job = tibro.Job.load(f"{root}/examples/gr035-ht.json")
job.doppler[0].file = "no-such-file.txt"
try:
    tibro.fit(job)
    raise SystemExit("a job without its data was fitted")
except tibro.Refused as refused:
    assert str(refused) == "doppler input 0 (no-such-file.txt): cannot read it: No such file or directory (os error 2)", refused
try:
    tibro.Job.from_dict({"spacecraft": "mex", "sigma": 1})
    raise SystemExit("an unknown key went through")
except TypeError:
    pass

# the committed solution as an object, there and back, and on the screen as text
with open(f"{root}/fixtures/gr035-ht.json") as file:
    written = json.load(file)
solution = tibro.Solution.from_dict(written)
assert solution.to_dict() == written and solution.verdict.passed and solution.fit.truth == []
frame = tibro.play(solution, at=1.0, size="80x24")
assert len(frame.splitlines()) == 24 and "REAL" in frame.splitlines()[0], frame

store = os.environ.get("DOPPIO_DATA") or os.path.expanduser("~/.doppio")
kernels = ["kernels/de440s.bsp", "kernels/mar099s.bsp", "esa/MARS-EXPRESS/spk/ORMM_T19_131201000000_01033.BSP"]
if all(os.path.exists(os.path.join(store, k)) for k in kernels):
    job = tibro.Job.load(f"{root}/examples/gr035-ht.json")
    solution = tibro.fit(job)
    one = solution.verdict.inputs[0]
    assert solution.verdict.passed and (one.read, one.selected, one.fitted) == (658, 621, 360), one
    assert len(solution.fit.estimate) == len(solution.fit.params) == 8
    # the same detections as numbers in memory: no file, the same fit
    rows = [line.split() for line in open(job.doppler[0].file) if not line.startswith("#")]
    carried = tibro.Doppler(station="HART15M", sigma_hz=0.005, fit_utc=job.doppler[0].fit_utc, clip_utc=job.doppler[0].clip_utc,
                            utc=[r[0] for r in rows], hz=[8412e6 + float(r[3]) for r in rows])
    again = tibro.fit(dataclasses.replace(job, doppler=[carried]))
    assert again.fit.estimate == solution.fit.estimate, (again.fit.estimate, solution.fit.estimate)
    print(f"ok: a fit through Python, post-fit rms {one.post_rms_over_sigma:.3f} sigma, and the same from rows in memory")
    # weighted with a fifth of their noise, the fit fails its verdict
    carried.sigma_hz = 0.001
    try:
        tibro.fit(dataclasses.replace(job, doppler=[carried]))
        raise SystemExit("a fit at 4.5 sigma passed its verdict")
    except tibro.NotAFit as failed:
        assert failed.solution.verdict.passed is False and "not a fit" in str(failed), failed
else:
    print("ok (no fit: the kernels of the example are not in the data store)")
print(f"ok: tibro from {tibro.__file__}, program {tibro.program()}")
PY
