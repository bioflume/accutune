<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/accutune-logo-dark.png">
    <img alt="AccuTune" src="docs/assets/accutune-logo.png" width="420">
  </picture>
</p>

<p align="center">
  Choose a solver's numerical parameters to hit a target accuracy <b>in the quantity you
  care about</b>, at close to the cheapest cost that achieves it.
</p>

<p align="center">
  <a href="https://github.com/bioflume/accutune/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/bioflume/accutune/actions/workflows/ci.yml/badge.svg"></a>
  <a href="https://bioflume.github.io/accutune/"><img alt="Documentation" src="https://img.shields.io/badge/docs-bioflume.github.io%2Faccutune-blue"></a>
  <img alt="Python 3.9+" src="https://img.shields.io/badge/python-3.9%2B-blue">
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-blue"></a>
  <a href="https://doi.org/10.5281/zenodo.24774214"><img alt="DOI 10.5281/zenodo.24774214" src="https://zenodo.org/badge/DOI/10.5281/zenodo.24774214.svg"></a>
</p>

Given a driver of your solver (a Python function or a shell command), the
numerical parameters with their candidate values, the observable you want, and how
accurate you need it, AccuTune gives you a setting, an error estimate, and a statement of which
parameter is limiting the accuracy and refining which ones do not make any changes.

It costs runs proportional to the *number* of parameters. It was tested on OpenFOAM, Quantum ESPRESSO, ABINIT, GROMACS and LAMMPS, driven through their input files, and on test problems with exact solutions; the article reports every miss and its cause.

```bash
pip install "accutune[yaml] @ git+https://github.com/bioflume/accutune"
```

## How to use it?

**From the command line, for any code that runs as a command** (OpenFOAM, LAMMPS, your
own binary, `python my_solver.py`):

```bash
accutune init job.yaml    # writes an annotated job file: edit the command, the parameters, the target
accutune check job.yaml   # validates it and runs your starting setting once
accutune run job.yaml     # tunes, prints the report, writes accutune_result.json and .md
```

A job file is a page of YAML (or JSON, or TOML). Here is the one from
`examples/04_command_line/`:

```yaml
command: python3 {{job_dir}}/solver.py --steps {{steps}} --tol {{tol}} --refresh {{refresh}}

parameters:                      # values run COARSE (cheap) to FINE (accurate)
  - {name: steps,   kind: discretisation, values: [25, 50, 100, 200, 400, 800], start: 100}
  - {name: tol,     kind: nested-solver,  values: [1e-2, 1e-4, 1e-6, 1e-8, 1e-10], start: 1e-10}
  - {name: refresh, kind: cost-only,      values: [16, 8, 4, 2, 1],               start: 1}

observable: {name: u_final, regex: "u_final\\s*=\\s*([-+0-9.eE]+)"}   # read from stdout
target: 1e-4
cost: {regex: "work\\s*=\\s*([0-9]+)"}   # optional; wall-clock time by default
```

Every run has its directory (template files are copied in with `{{placeholders}}`
filled), and is logged, so a tuning that is interrupted resumes where it was.
`docs/job-files.md` is the reference and `docs/recipes.md` has job files for OpenFOAM,
LAMMPS, GROMACS and plane-wave DFT codes.

**From Python**, for a solver you can call as a function:

```python
from accutune import Parameter, tune

def solver(steps, inner_tol, inner_max, jac_every):
    ...                                  # your code, untouched
    return {"u_final": u}, work          # observables, and optionally a cost

result = tune(
    solver,
    [Parameter("steps",     [25, 50, 100, 200, 400, 800], kind="discretisation"),
     Parameter("inner_tol", [1e-2, 1e-4, 1e-6, 1e-8, 1e-10], kind="nested-solver"),
     Parameter("inner_max", [2, 4, 8, 16],               kind="nested-solver"),
     Parameter("jac_every", [16, 8, 4, 2, 1],            kind="cost-only")],
    target=1e-4, observable="u_final",
    start=dict(steps=100, inner_tol=1e-10, inner_max=16, jac_every=1))

print(result)
```

```
  Target 0.0001 MET. Estimated error 2.78e-06.

  setting:
    steps                25     (was 100)
    inner_tol            0.01   (was 1e-10)
    inner_max            2      (was 16)
    jac_every            16     (was 1)
```

That starting configuration is a reasonable, cautious guess. It costs 1000 units of work
for an error of 1.4e-7 when 1e-4 was asked for. The recommendation costs 64, **15× less**,
and still meets the target with room to spare. Run it yourself:
`python examples/02_bring_your_own_solver.py`.

## Declaring your parameters

Each parameter is declared as one of three kinds. 

| kind | meaning | examples |
|---|---|---|
| `discretisation` | refining improves the answer and costs more | mesh spacing, time step, basis size, cutoff radius, k-point mesh |
| `nested-solver` | tolerance or iteration limit of a solver nested inside the outer problem | Newton tolerance, linear-solver relative tolerance, iteration caps, Krylov restart, SCF or constraint tolerance |
| `cost-only` | changes cost but not the answer, often with an interior cost optimum | preconditioner fill or drop tolerance, how often a Jacobian or preconditioner is refreshed, neighbour-list rebuild frequency |

**AccuTune does not infer your parameters.** We tested inference and it scores
3–4 out of 8. The issue is structural: a nested-solver parameter that is *masked*,
currently buried under another parameter's error, is indistinguishable from one that does not do anything at all. In one of our tests even the mesh measured zero influence, because a loose
Newton tolerance dominated so completely that refining the mesh changed nothing.

**AccuTune falsifies what cannot be inferred.** The only declaration that is unsafe to get
wrong is calling an influential parameter `cost-only`, and that is detected by a sweep: with `screen: true` the preliminary sweep tests every declaration and the report
lists the ones its measurements contradict. Without the sweep, a parameter declared
`cost-only` is only moved to a cheaper value when the observable stays the same to within
5 % of the target, so a wrong declaration costs efficiency, not correctness.

Values are listed from coarse to fine. For a parameter whose error decays exponentially
(a plane-wave or spectral cutoff) add `model: exponential` (`Parameter(..., model="exponential")`);
its values must increase.

## Outputs

- the recommended setting, and what it changed from yours;
- whether the target was met, and, if it cannot be met with the values you offered, it
  says so instead of returning a confident wrong answer;
- which parameter is limiting the accuracy;
- which parameters are refined finer than they need to be, and by how much;
- any declaration its own measurements contradict (with the preliminary sweep).

## Three things worth knowing before you use it

**Calibration is not free.** In the article's tests it cost about a hundred to a few
hundred runs at the returned setting (more where convergence is irregular). You cannot
certify an answer without computing a better one, so part of that is irreducible. It pays
back if you are running parameter studies or ensembles; it does not pay back for a single
run.

**It does not guess (and declines) when it cannot find it.** Where an observable converges irregularly, or a target
can only be met through a lucky cancellation, it declines and says which parameter it could
not bound. Extend that parameter's list of values and run it again.

**The certificate is measured only.** You get a computed estimate with a calibrated
margin and a stopping rule that is re-verified at every step. That is stronger than a heuristic and weaker than a proof.

## Failed and unconverged runs

A run whose nested solver stopped at its iteration limit does not give an answer. From Python,
return `{"drag": cd, "converged": False}` or raise `accutune.RunFailed`; from a job file, give
a pattern that marks it (`failure: {unconverged_if_regex: "did not converge"}`). A non-zero
exit code is always a failure. Such runs are recorded with their cost but never proposed
and never fitted. 

## What it checks before it accepts a setting

- the observed order along every discretisation parameter (three runs through the current
  value): a list that starts before the asymptotic range, or an error that stalls between
  two grids, is refined or declined instead of extrapolated;
- the interaction of the parameters, by refining them all together by one step (one extra
  run): errors of different parameters that cancel at one setting but not at the next are
  not credited;
- a safety factor that grows with the misfit of the error models.

For single-precision or otherwise noisy codes,
`floor_probe` measures the round-off floor from two settings refined beyond every
candidate value and declines targets below ten times it; `screen: true` runs a
preliminary sweep (fewer runs, more expensive recommendations).

## How it was written, and how you can check it

An AI coding agent (Claude Opus 5.5, in Claude Code) wrote most of this code under the
direction of its author, Gökberk Kabacaoğlu, who is responsible for every change and every
result ([AI_USE.md](AI_USE.md)). Because a reader cannot rely on who wrote it, the evidence
for trusting it does not depend on the author or the agent:

1. **The author owns the requirements and the acceptance tests.** The rules of the method,
   the tests that pin them (`tests/test_spec_v121.py`, `tests/test_claims.py`,
   `tests/test_v122.py`) and the engine are listed in [PROTECTED](PROTECTED). CI compares them with the hashes in
   `PROTECTED.sha256` (`tools/check_protected.py`), so a change to any of them shows up and
   needs the author's approval.
2. **Agents work under written rules** ([AGENTS.md](AGENTS.md)). They may not change the
   protected files, and when a check fails they stop and report instead of weakening the
   test. A test an agent writes goes into a new file and counts as evidence only after the
   author has reviewed it.
3. **Some checks are kept out of the agent's reach.** Problems with known answers, made by a
   generator held outside this repository, test the engine on inputs the agent never saw.
4. **The tests themselves are tested.** Faults planted in the engine by a separate agent,
   which never saw the tests, measure how many wrong changes the tests catch, and harmless
   changes measure how many false alarms they raise.
5. **A different model reviews the code** without seeing its history, the agent's own
   account of its work or the test results. Its confirmed findings are fixed in engine
   1.2.2 ([CHANGELOG.md](CHANGELOG.md)).
6. **The article's program is kept.** The configuration `v1.2.1` reproduces the engine the
   article describes, search for search; the branch
   [`paper`](https://github.com/bioflume/accutune/tree/paper) replays every number of the
   article, and its pre-registered held-out tests run a frozen program whose hash CI checks.
7. **Every commit records the model** that made it, and `CITATION.cff` and `codemeta.json`
   describe the software.

[TRUST.md](TRUST.md) lists the checks you can run and what they found, failures included.
These steps follow the UKRI project "Trustworthy Agentic Workflows in Scientific
Computing".

## Documentation

The documentation is in `docs/`:

| | |
|---|---|
| `docs/guide.md` | how it works, how to choose values and a target, how to read the report, when it declines |
| `docs/job-files.md` | the job-file reference (every field) |
| `docs/recipes.md` | job files for OpenFOAM, LAMMPS, GROMACS, Quantum ESPRESSO / ABINIT, MPI codes |
| `docs/api.md` | the Python API (`Parameter`, `tune`, `TuneResult`, `RunFailed`, the engine) |
| `examples/` | four runnable examples, including the command-line one |
| `CHANGELOG.md` | what changed between versions |

## Install

```bash
pip install "accutune[yaml] @ git+https://github.com/bioflume/accutune"   # with YAML job files
pip install "accutune @ git+https://github.com/bioflume/accutune"         # Python API, JSON/TOML job files
```

Python 3.9 or later, NumPy and SciPy. From a clone: `pip install -e ".[dev]"` and `pytest`
(under a minute; the tests encode the article's claims, not just code health). To contribute, see
[CONTRIBUTING.md](CONTRIBUTING.md).

## Citing

The software is archived on Zenodo. Version 2.2.0 has the DOI
[10.5281/zenodo.24774214](https://doi.org/10.5281/zenodo.24774214); the DOI
[10.5281/zenodo.24608267](https://doi.org/10.5281/zenodo.24608267) covers every release, and
Zenodo lists each version under it. [CITATION.cff](CITATION.cff) has the details.

## Licence

MIT.
