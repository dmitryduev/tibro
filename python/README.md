# tibro

Orbit determination on top of [doppio](https://github.com/dmitryduev/doppio). This wheel is the
program `tibro` and a small Python module over it.

```
pip install tibro        # or: uv tool install tibro, or just: uvx tibro --help
```

Fit a spacecraft trajectory to measured Doppler (DSN orbit data files, PRIDE frequency detections,
or rows of your own), to near-field VLBI delays and to offsets on the sky from a reference orbit,
from the terminal or from a script:

```
tibro fit job.json -o solution.json
tibro play solution.json
```

```python
import tibro
job = tibro.Job.load("job.json")        # or tibro.Job(...), with the measurements in it as arrays
solution = tibro.fit(job)               # a tibro.Solution: verdict, estimate, sigmas, residuals
tibro.play(solution)                    # the screen
```

`tibro fit --help` and `help(tibro.Job)` describe the job, the solution and the verdict the fit
passes on itself. The rest (a simulation of what near-field VLBI adds to Doppler, the checks, the
limits, a real pass of Mars Express with and without its VLBI positions) is in the
[repository](https://github.com/dmitryduev/tibro).

Formal sigmas, a force model without drag or manoeuvres, no reduction of VLBI data: this is not
agency orbit determination, and the
[notes](https://github.com/dmitryduev/tibro/blob/main/docs/NOTES.md) say what was checked and
what was not. MIT.
