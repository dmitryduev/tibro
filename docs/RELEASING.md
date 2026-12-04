# Releasing tibro

Nothing has been released. This page says what a release would be, how one is cut, and what only
the owner of the repository can do. What was run and what was not is at the end.

## What a release is

One version number, the `version` of `Cargo.toml`: what `tibro --version`, the wheel and the
solution files say. A release of version X.Y.Z is the tag `vX.Y.Z` and what
`.github/workflows/release.yml` builds from it:

| artefact | for | contents |
|---|---|---|
| wheel `tibro-X.Y.Z-py3-none-<platform>.whl`, four of them | `pip install tibro`, `uv tool install tibro`, `uvx tibro` | the program `tibro`, the Python module `tibro` over it (`python/tibro`: the job and the solution as dataclasses, two files, no dependencies), `LICENSE` and `REFERENCES.md` |

The wheel is built by maturin with `bindings = "bin"`: the program is an ordinary native binary
that an installer puts on `PATH`, and the module finds it there and talks to it in JSON over its
standard input and output. There is no extension module, so one wheel serves every Python from
3.9 on. Platforms: Linux x86_64 and aarch64 (built in the `manylinux_2_28` image: glibc 2.28 or
later), macOS arm64 and x86_64. The wheel built on 2026-12-04 for macOS arm64 is 4.7 MB (the
program is 7.8 MB).

What a release is not:

- **No sdist.** doppio is a git dependency, pinned to a commit: `maturin sdist` packs tibro's own
  sources and leaves that dependency as an address on GitHub, so a build from the sdist would need
  GitHub as well as crates.io, and the pin would have to stay reachable there for ever. A platform
  without a wheel builds from the repository: `cargo install --locked --git
  https://github.com/dmitryduev/tibro`.
- **No crates.io**, for the same reason (`publish = false` in `Cargo.toml`).
- **No GitHub release, no archives, no installer script, no Homebrew formula, no `update` command.**
  The tag and PyPI are the release.
- **No Windows wheel.** Neither tibro nor doppio has been compiled there.

## Cutting a release

From a clean `main` on which CI is green:

```
V=0.2.0
sed -i.bak "s/^version = \".*\"/version = \"$V\"/" Cargo.toml && rm Cargo.toml.bak && cargo update --package tibro
git commit -am "tibro $V" && git tag "v$V"
git push origin main "v$V"
```

The first release is 0.1.0, the version `Cargo.toml` already carries: it is tagged without the
bump. A version with a hyphen (`0.2.0-rc.1`) becomes the PyPI version `0.2.0rc1`.

Then `release.yml` runs:

1. `version`: fails unless the tag is `v` + the version of `Cargo.toml`.
2. `wheels-linux`, `wheels-macos`: on each of the four platforms `maturin build --release
   --locked`, then `tools/smoke_wheel.sh` installs the wheel into a fresh virtual environment and
   requires that `tibro --version` and `python -m tibro --version` print the version, that the
   installed program draws the screen of the committed fit, that `import tibro` finds the program
   beside it, that every example job goes through `tibro.Job` and `tibro fit --check`, that every
   field of the Python objects is in `tibro fit --help` and in its docstring, that the committed
   solution goes through `tibro.Solution` and back and onto the screen as text, and that
   `tibro.fit` on a job without its data raises `tibro.Refused` with the program's one line. No
   fit of real data runs there: it would fetch 127 MB from five servers on every platform.
3. `pypi`: uploads the four wheels by Trusted Publishing, through the environment `pypi`. With the
   owner as its required reviewer the job waits for a click (Actions > the run > Review
   deployments). A PyPI upload cannot be repeated or replaced.

`.github/workflows/packaging.yml` runs on every push and pull request that touches a manifest,
`python/`, `tools/` or `.github/`: a dev-profile wheel on Linux x86_64 through the same two steps.

## Only the owner

None of this has been done, and none of it is done by a workflow or by a commit:

1. **The decision to publish**, and with it the visibility of the repository. The wheel's page on
   PyPI (`python/README.md`) links to the repository and to these notes; while the repository is
   private those links lead nowhere.
2. **A PyPI account** (and one on TestPyPI to rehearse), with two-factor authentication.
3. **The trusted publisher.** On pypi.org, Account > Publishing > "Add a new pending publisher":

   | field | value |
   |---|---|
   | PyPI project name | `tibro` |
   | owner | `dmitryduev` |
   | repository name | `tibro` |
   | workflow name | `release.yml` |
   | environment name | `pypi` |

   On test.pypi.org the same with environment `testpypi`. A pending publisher does not reserve the
   name: the first upload takes it. `tibro` was free on PyPI on 2026-12-04. No token is created or
   stored.
4. **The GitHub environments**, before the first tag. A tag pushed without them would create
   `pypi` on the fly, with no reviewer and no policy, and the upload would not wait for anybody:

   ```
   gh api -X PUT repos/dmitryduev/tibro/environments/testpypi
   echo '{"reviewers":[{"type":"User","id":USER_ID}],"deployment_branch_policy":{"protected_branches":false,"custom_branch_policies":true}}' \
     | gh api -X PUT repos/dmitryduev/tibro/environments/pypi --input -
   gh api -X POST repos/dmitryduev/tibro/environments/pypi/deployment-branch-policies -f name='v*' -f type=tag
   ```

   (`gh api user --jq .id` prints the id.) `pypi` then accepts deployments from tags `v*` only and
   needs the owner's approval; `testpypi` has no protection.
5. **The tag**, and **the approval** of each upload.

## Rehearsing

Locally, the two steps CI runs (cargo and [uv](https://docs.astral.sh/uv/) on `PATH`):

```
uvx "maturin>=1.9,<2" build --release --locked -o dist && tools/smoke_wheel.sh dist/*.whl
```

Where doppio's data store has DE440s, `mar099s.bsp` and the ESOC orbit of Mars Express (a run of
`tibro fit examples/gr035-ht.json` puts them there), the smoke test also runs that fit through
`tibro.fit`, the same from rows built in memory, and one that fails its verdict.

On GitHub, without a tag: `gh workflow run release.yml` builds and checks the four wheels and
publishes nothing. With `-f testpypi=true` it also uploads them to TestPyPI, which needs the
pending publisher and the environment there. TestPyPI keeps a version for ever as PyPI does: a
second rehearsal of the same version uploads nothing.

## Taking a release back

PyPI: project > Manage > Releases > Options > Yank, with a reason. A yanked version is skipped by
`pip install tibro` and still installable by its exact number. Deleting is final: the version
number can never be used again. Then fix and release the next patch version.

## What was run, and what was not

Run on macOS arm64 on 2026-12-04: the wheel built with maturin 1.16.0 (69 s after the crates were
fetched), `tibro-0.1.0-py3-none-macosx_11_0_arm64.whl`, 4.7 MB; `tools/smoke_wheel.sh` on it, in a
fresh virtual environment of Python 3.14, with the fit of `examples/gr035-ht.json` through
`tibro.fit` (post-fit rms 0.896 sigma, as from the program), the same fit from rows built in
memory (the same estimate), and the same rows weighted with a fifth of their noise, which raises
`tibro.NotAFit` at 4.47 sigma. `maturin sdist`, to see what it packs (above). The workflow files
parse as YAML.

Run on GitHub: `packaging.yml`, on the pushes that brought these files.

Not run: `release.yml`, by tag or by hand (a manual run publishes nothing, and spends the minutes
of two macOS runners); the wheels for Linux and for macOS x86_64 in their release form; an upload
to TestPyPI or PyPI; actionlint (not installed here).
