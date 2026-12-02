"""Job files: a tuning described in YAML, JSON or TOML instead of Python.

    accutune init             # writes an annotated job file to start from
    accutune check job.yaml   # validates it and runs your starting setting once
    accutune run job.yaml     # tunes, prints the report, writes the result files

A job file says what to run (`command`), which
parameters to tune (`parameters`, each with its kind and candidate values), what to
read from the output (`observable`) and how accurate it has to be (`target`).  The
reference is in docs/job-files.md; `accutune init` writes one with every field explained.
"""
from __future__ import annotations

import inspect
import json
import math
import os
import re
import time
from dataclasses import dataclass, field
from typing import Any, Callable

from .api import (Parameter, TuneResult, tune, CONFIGURATIONS, DEFAULT_CONFIGURATION,
                  full_configuration)
from ._core import run_protocol
from .runner import (BUILTIN_PLACEHOLDERS, CommandSolver, JobError, placeholders, format_value, dry_render,
                     parse_method)

KIND_ALIASES = {
    "discretisation": "discretisation", "discretization": "discretisation",
    "mesh": "discretisation", "resolution": "discretisation",
    "nested-solver": "nested-solver", "nested_solver": "nested-solver", "nested": "nested-solver",
    "tolerance": "nested-solver",
    "cost-only": "cost-only", "cost_only": "cost-only", "cost": "cost-only",
}
TUNE_OPTIONS = ("screen", "accept_unconverged", "floor_probe", "configuration")
FAILURE_RULES = ("failed_if_regex", "unconverged_if_regex", "converged_if_regex",
                 "allow_nonzero_exit", "path")
PARAMETER_KEYS = ("name", "kind", "values", "start", "h", "model")
READ_KEYS = ("source", "path", "parse", "regex", "key", "column", "comment", "which")


_NUM = re.compile(r"^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?$")


def _num(v):
    """YAML 1.1 reads 1e-4 as a string (no dot): turn numeric strings into numbers."""
    if isinstance(v, str) and _NUM.match(v.strip()):
        s = v.strip()
        if re.match(r"^[-+]?\d+$", s):
            return int(s)
        return float(s)
    return v


@dataclass
class JobSpec:
    """A validated job file.  Build one with `load_job` or `JobSpec.from_dict`."""
    parameters: list                      # [{"name", "kind", "values", "start", "h", "model"}]
    target: float
    observable: dict                      # {"name", "source", "path", "parse", "regex"/"key"/"column", ...}
    command: str | None = None
    name: str = "AccuTune job"
    relative: bool = False
    start: dict = field(default_factory=dict)
    options: dict = field(default_factory=dict)
    workdir: str = "accutune_runs"
    template_dir: str | None = None
    files: dict = field(default_factory=dict)
    render_files: list | None = None
    env: dict = field(default_factory=dict)
    timeout: float | None = None
    keep_runs: bool = True
    cost: dict | None = None
    failure: dict = field(default_factory=dict)
    output: str = "accutune_result"
    base_dir: str = "."
    source_path: str | None = None

    # ---------------------------------------------------------------- loading
    @classmethod
    def from_dict(cls, d: dict, base_dir: str = ".", source_path: str | None = None) -> "JobSpec":
        errors: list[str] = []
        d = dict(d)
        base_dir = os.path.abspath(base_dir)
        for key in ("target", "timeout"):
            if key in d:
                d[key] = _num(d[key])
        if isinstance(d.get("start"), dict):
            d["start"] = {k: _num(v) for k, v in d["start"].items()}
        if isinstance(d.get("parameters"), list):
            d["parameters"] = [dict(p, values=[_num(v) for v in p["values"]],
                                    **({"start": _num(p["start"])} if "start" in p else {}))
                               if isinstance(p, dict) and isinstance(p.get("values"), list) else p
                               for p in d["parameters"]]
        if isinstance(d.get("options"), dict) and isinstance(d["options"].get("floor_probe"), list):
            d["options"] = dict(d["options"], floor_probe=[
                {k: _num(v) for k, v in x.items()} if isinstance(x, dict) else x
                for x in d["options"]["floor_probe"]])

        def need(key, typ):
            if key not in d:
                errors.append(f"missing field {key!r}")
                return None
            if isinstance(d[key], bool) or not isinstance(d[key], typ):
                errors.append(f"{key!r} must be {typ.__name__ if not isinstance(typ, tuple) else '/'.join(t.__name__ for t in typ)}")
                return None
            return d[key]

        command = d.get("command")
        if isinstance(command, list):
            command = " ".join(str(c) for c in command)
        if not command:
            errors.append("give 'command' (a shell command with {{placeholders}})")

        params_in = need("parameters", list) or []
        params, names = [], []
        for i, p in enumerate(params_in):
            if not isinstance(p, dict) or "name" not in p:
                errors.append(f"parameters[{i}] needs at least 'name' and 'values'")
                continue
            for key in sorted(set(p) - set(PARAMETER_KEYS)):
                errors.append(f"parameter {p['name']!r}: {key!r} is not a field "
                              f"({', '.join(PARAMETER_KEYS)})")
            if str(p["name"]) in BUILTIN_PLACEHOLDERS:
                errors.append(f"parameter {p['name']!r}: the name is reserved for the run "
                              f"directory placeholders ({', '.join(BUILTIN_PLACEHOLDERS)})")
            kind = KIND_ALIASES.get(str(p.get("kind", "discretisation")).lower())
            if kind is None:
                errors.append(f"parameter {p['name']!r}: kind must be one of {', '.join(KIND_ALIASES)} "
                              f"(got {p.get('kind')!r})")
            vals = p.get("values")
            if not isinstance(vals, list) or len(vals) < 2:
                errors.append(f"parameter {p['name']!r}: 'values' must list at least two "
                              f"candidate values, coarse (cheap) to fine (accurate)")
                vals = vals if isinstance(vals, list) else []
            q = dict(name=str(p["name"]), kind=kind, values=vals,
                     model=p.get("model", "power"), h=p.get("h"), start=p.get("start"))
            if q["model"] not in ("power", "exponential"):
                errors.append(f"parameter {p['name']!r}: model must be 'power' or 'exponential'")
            hh = q["h"]
            if hh is not None and not (hh in ("value", "inverse") or
                                       (isinstance(hh, list) and len(hh) == len(vals)
                                        and all(isinstance(_num(x), (int, float)) for x in hh))):
                errors.append(f"parameter {p['name']!r}: h must be 'value', 'inverse' or a list "
                              f"of {len(vals)} numbers (one per value)")
            elif isinstance(hh, list):
                q["h"] = [float(_num(x)) for x in hh]
            if q["start"] is not None and q["start"] not in vals:
                errors.append(f"parameter {p['name']!r}: start value {q['start']!r} is not "
                              f"among its values {vals!r}")
            if q["name"] in names:
                errors.append(f"parameter {q['name']!r} is listed twice")
            names.append(q["name"])
            params.append(q)
        if not params and not errors:
            errors.append("'parameters' is empty")

        target = need("target", (int, float))
        if target is not None and not (math.isfinite(target) and target > 0):
            errors.append("'target' must be positive and finite")
        for key in ("relative", "keep_runs"):
            if key in d and not isinstance(d[key], bool):
                errors.append(f"{key!r} must be true or false (got {d[key]!r})")

        obs = d.get("observable")
        if isinstance(obs, str):
            obs = {"name": obs}
        if not isinstance(obs, dict) or "name" not in obs:
            errors.append("'observable' needs at least a 'name' (and how to read it: "
                          "regex, key, column, or the last number of stdout)")
            obs = obs if isinstance(obs, dict) else {}
        if obs.get("source") == "file" and "path" not in obs:
            errors.append("observable: 'source: file' needs 'path'")
        for key in sorted(set(obs) - {"name", *READ_KEYS}):
            errors.append(f"observable: {key!r} is not a field (name, {', '.join(READ_KEYS)})")

        start = dict(d.get("start") or {})
        for p in params:
            if p["start"] is not None:
                start.setdefault(p["name"], p["start"])
        for k, v in start.items():
            p = next((q for q in params if q["name"] == k), None)
            if p is None:
                errors.append(f"start mentions an unknown parameter {k!r}")
            elif v not in p["values"]:
                errors.append(f"start value {v!r} for {k!r} is not among its values {p['values']!r}")

        options = d.get("options") or {}
        if not isinstance(options, dict):
            errors.append("'options' must be a mapping")
            options = {}
        options = dict(options)
        cfg = str(options.get("configuration", DEFAULT_CONFIGURATION))
        if cfg not in CONFIGURATIONS:
            errors.append(f"options.configuration must be {DEFAULT_CONFIGURATION} (default), "
                          f"{', '.join(c for c in CONFIGURATIONS if c != DEFAULT_CONFIGURATION)}")
        for key in ("screen", "accept_unconverged"):
            if key in options and not isinstance(options[key], bool):
                errors.append(f"options.{key} must be true or false")
        fp = options.get("floor_probe")
        if fp is not None and (not isinstance(fp, list) or len(fp) < 2
                               or not all(isinstance(x, dict) for x in fp)):
            errors.append("options.floor_probe must list two or more settings (dicts)")
        elif fp is not None and names:
            for x in fp:
                if set(x) != set(names):
                    errors.append(f"options.floor_probe setting {x}: give every parameter "
                                  f"({', '.join(names)}) and no others")
        engine_options = set(inspect.signature(run_protocol).parameters) - {
            "lookup", "ladders", "anchor", "eps", "hs", "kinds", "models", "noise_floor", "use_screen"}
        for key in list(options):
            if key in TUNE_OPTIONS:
                continue
            if key not in engine_options:
                errors.append(f"options.{key} is not an option; the engine options are "
                              f"{', '.join(sorted(engine_options))}")
            else:
                options[key] = _num(options[key])

        timeout = d.get("timeout")
        if timeout is not None and not (isinstance(timeout, (int, float)) and not isinstance(timeout, bool)
                                        and timeout > 0):
            errors.append("'timeout' must be a positive number of seconds")

        if command:
            known = set(names) | set(BUILTIN_PLACEHOLDERS)
            for ph in placeholders(command):
                if ph not in known:
                    errors.append(f"command uses {{{{{ph}}}}}, which is not a parameter")

        tdir = d.get("template_dir")
        if tdir is not None:
            tdir = tdir if os.path.isabs(tdir) else os.path.join(base_dir, tdir)
            if not os.path.isdir(tdir):
                errors.append(f"template_dir {d['template_dir']!r} is not a directory")
        files = d.get("files") or {}
        if not isinstance(files, dict):
            errors.append("'files' must map source file -> destination in the run directory")
            files = {}
        for src in files:
            p = src if os.path.isabs(src) else os.path.join(base_dir, src)
            if not os.path.isfile(p):
                errors.append(f"files: {src!r} does not exist")

        cost = d.get("cost")
        if isinstance(cost, str):
            cost = None if cost in ("wall", "time", "wall_time") else {"regex": cost}
        if cost is not None and not isinstance(cost, dict):
            errors.append("'cost' must be 'wall' (default) or a dict saying how to read it")
            cost = None
        if cost is not None and cost.get("source") == "file" and "path" not in cost:
            errors.append("cost: 'source: file' needs 'path'")
        for key in sorted(set(cost or {}) - set(READ_KEYS)):
            errors.append(f"cost: {key!r} is not a field ({', '.join(READ_KEYS)})")
        failure = d.get("failure") or {}
        if not isinstance(failure, dict):
            errors.append(f"'failure' must be a mapping ({', '.join(FAILURE_RULES)})")
            failure = {}
        for key in set(failure) - set(FAILURE_RULES):
            errors.append(f"failure.{key} is not a failure rule")
        # every regular expression must compile
        for what, spec in (("observable", obs), ("cost", cost or {})):
            if "regex" in spec:
                try:
                    if re.compile(str(spec["regex"])).groups < 1:
                        errors.append(f"{what}.regex needs one capture group around the number")
                except re.error as exc:
                    errors.append(f"{what}.regex does not compile: {exc}")
            method = parse_method(spec)
            if method not in ("regex", "json", "column", "last_number"):
                errors.append(f"{what}.parse must be regex, json, column or last_number")
            needed = {"regex": "regex", "json": "key", "column": "column"}.get(method)
            if needed and needed not in spec:
                errors.append(f"{what}: parse {method} needs {needed!r}")
            if "column" in spec and (isinstance(spec["column"], bool) or
                                     not isinstance(_num(spec["column"]), int) or
                                     _num(spec["column"]) < 1):
                errors.append(f"{what}.column must be a column number, counted from 1")
        if "converged_if_regex" in failure and not isinstance(failure["converged_if_regex"], str):
            errors.append("failure.converged_if_regex must be one pattern (a string)")
        for key in ("failed_if_regex", "unconverged_if_regex", "converged_if_regex"):
            pats = failure.get(key)
            for pat in ([pats] if isinstance(pats, str) else pats or []):
                try:
                    re.compile(str(pat))
                except re.error as exc:
                    errors.append(f"failure.{key} {pat!r} does not compile: {exc}")
        rf = d.get("render_files")
        if rf is not None and not (isinstance(rf, list) and all(isinstance(x, str) for x in rf)):
            errors.append("'render_files' must list file names (paths in the run directory)")
        if not isinstance(d.get("env") or {}, dict):
            errors.append("'env' must map variable names to values")
        unknown = set(d) - {"name", "command", "parameters", "target", "observable",
                            "relative", "start", "options", "workdir", "template_dir", "files",
                            "render_files", "env", "timeout", "keep_runs", "cost", "failure",
                            "output"}
        if unknown:
            errors.append(f"unknown field(s): {', '.join(sorted(unknown))}")
        if errors:
            raise JobError("the job file cannot be used as written:\n  - " + "\n  - ".join(errors))

        workdir = d.get("workdir", "accutune_runs")
        workdir = workdir if os.path.isabs(workdir) else os.path.join(base_dir, workdir)
        output = d.get("output", "accutune_result")
        output = output if os.path.isabs(output) else os.path.join(base_dir, output)
        job = cls(parameters=params, target=float(target), observable=obs, command=command,
                  name=str(d.get("name", "AccuTune job")),
                  relative=bool(d.get("relative", False)), start=start, options=options,
                  workdir=workdir, template_dir=tdir, files=files,
                  render_files=d.get("render_files"), env=dict(d.get("env") or {}),
                  timeout=timeout, keep_runs=bool(d.get("keep_runs", True)),
                  cost=cost, failure=failure, output=output, base_dir=base_dir,
                  source_path=source_path)
        try:                       # the engine's own checks on the candidate lists (direction, h)
            job.to_parameters()
        except (ValueError, TypeError, KeyError) as exc:
            raise JobError(f"the job file cannot be used as written:\n  - {exc}") from None
        return job

    # ---------------------------------------------------------------- building
    def to_parameters(self) -> list[Parameter]:
        out = []
        for p in self.parameters:
            h = None
            if p.get("h") == "value":
                h = lambda v: float(v)
            elif p.get("h") == "inverse":
                h = lambda v: 1.0 / float(v)
            elif isinstance(p.get("h"), list):
                table = {v: float(x) for v, x in zip(p["values"], p["h"])}
                h = lambda v, table=table: table[v]
            out.append(Parameter(p["name"], p["values"], kind=p["kind"], h=h, model=p.get("model", "power")))
        return out

    def tune_kwargs(self) -> dict:
        o = self.options
        kw: dict[str, Any] = dict(target=self.target, observable=self.observable["name"],
                                  start=self.start or None, relative=self.relative,
                                  screen=bool(o.get("screen", False)),
                                  accept_unconverged=bool(o.get("accept_unconverged", False)),
                                  floor_probe=o.get("floor_probe"))
        # the complete options of the named configuration (full_configuration), so that
        # v1.2 and v1.1 run as they were, whatever the default configuration of tune
        kw.update(full_configuration(str(o.get("configuration", DEFAULT_CONFIGURATION))))
        for key, val in o.items():
            if key not in TUNE_OPTIONS:
                kw[key] = val           # expert overrides, passed to the engine as given
        return kw

    def describe(self) -> str:
        """A short text description: what runs, the parameters, the target."""
        L = [f"job: {self.name}"]
        L.append(f"runs: {self.command!r}")
        L.append(f"observable: {self.observable['name']} "
                 f"({self.observable.get('parse') or parse_method(self.observable).replace('_', ' ')}"
                 f" from {self.observable.get('source', 'file' if 'path' in self.observable else 'stdout')})")
        L.append(f"target: {self.target:g}{' relative' if self.relative else ' absolute'}")
        L.append("parameters (coarse -> fine):")
        for p in self.parameters:
            vals = ", ".join(format_value(v) for v in p["values"])
            st = self.start.get(p["name"], p["values"][len(p["values"]) // 2])
            L.append(f"  {p['name']:<18} {p['kind']:<15} [{vals}]   start {format_value(st)}")
        L.append(f"configuration: {self.options.get('configuration', DEFAULT_CONFIGURATION)}"
                 f"{'; preliminary screen' if self.options.get('screen') else ''}"
                 f"{'; unconverged runs accepted' if self.options.get('accept_unconverged') else ''}")
        L.append(f"run directories: {self.workdir}")
        return "\n".join(L)


def load_job(path: str) -> JobSpec:
    """Read a YAML (.yaml/.yml), JSON (.json) or TOML (.toml) job file."""
    path = os.path.abspath(path)
    if not os.path.exists(path):
        raise JobError(f"no such job file: {path}")
    ext = os.path.splitext(path)[1].lower()
    with open(path, "rb") as f:
        raw = f.read()
    if ext in (".yaml", ".yml"):
        try:
            import yaml
        except ImportError:
            raise JobError("reading YAML needs PyYAML: pip install pyyaml  (or write the job "
                           "file as JSON or TOML)") from None
        try:
            d = yaml.load(raw, Loader=_unique_key_loader(yaml))
        except yaml.YAMLError as exc:
            raise JobError(f"{os.path.basename(path)} is not valid YAML: {exc}") from None
    elif ext == ".json":
        try:
            d = json.loads(raw, object_pairs_hook=_unique_pairs)
        except json.JSONDecodeError as exc:
            raise JobError(f"{os.path.basename(path)} is not valid JSON: {exc}") from None
    elif ext == ".toml":
        try:
            import tomllib
        except ImportError:                                   # Python < 3.11
            raise JobError("reading TOML needs Python 3.11+ (or write the job file as JSON)") from None
        try:
            d = tomllib.loads(raw.decode())
        except tomllib.TOMLDecodeError as exc:
            raise JobError(f"{os.path.basename(path)} is not valid TOML: {exc}") from None
    else:
        raise JobError(f"unknown job file type {ext!r}: use .yaml, .json or .toml")
    if not isinstance(d, dict):
        raise JobError("the job file must be a mapping of fields")
    return JobSpec.from_dict(d, base_dir=os.path.dirname(path), source_path=path)


def _unique_pairs(pairs):
    """json object hook: a key given twice is an error, not the last value silently."""
    out = {}
    for k, v in pairs:
        if k in out:
            raise JobError(f"the field {k!r} is given twice")
        out[k] = v
    return out


def _unique_key_loader(yaml):
    """A SafeLoader that refuses a mapping with the same key twice."""
    class Loader(yaml.SafeLoader):
        pass

    def construct(loader, node, deep=False):
        keys = [loader.construct_object(k, deep=deep) for k, _ in node.value]
        dup = sorted({str(k) for k in keys if keys.count(k) > 1})
        if dup:
            raise yaml.constructor.ConstructorError(
                None, None, f"the field(s) {', '.join(dup)} are given twice", node.start_mark)
        return yaml.SafeLoader.construct_mapping(loader, node, deep=deep)

    Loader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, construct)
    return Loader


# ------------------------------------------------------------------- running
def run_job(job: JobSpec, log: Callable[[str], None] | None = print, fresh: bool = False,
            write: bool = True) -> TuneResult:
    """Tune the job's solver; write <output>.json and <output>.md unless write=False."""
    solver = CommandSolver(job, log=log, fresh=fresh)
    params = job.to_parameters()
    t0 = time.time()
    result = tune(solver, params, **job.tune_kwargs())
    elapsed = time.time() - t0
    if write:
        os.makedirs(os.path.dirname(os.path.abspath(job.output)), exist_ok=True)
        result.to_json(job.output + ".json")
        with open(job.output + ".md", "w") as f:
            f.write(f"# {job.name}\n\n")
            f.write(f"Job file: `{job.source_path or '-'}`; {solver.n_calls} solver calls, "
                    f"{solver.n_cached} answered from the run log; {elapsed:.0f} s.\n\n")
            f.write(result.markdown())
    return result


def check_job(job: JobSpec, log: Callable[[str], None] = print, run: bool = True) -> bool:
    """Print the job and run the starting setting once.  Returns True if that run gave a number."""
    log(job.describe())
    start = {p["name"]: job.start.get(p["name"], p["values"][len(p["values"]) // 2])
             for p in job.parameters}
    if job.command:
        cmd = dry_render(job, start)           # unknown placeholders in templates show up here
        log(f"command at the starting setting: {cmd}")
    if not run:
        log("(validation only; nothing was run)")
        return True
    log("")
    log("running the starting setting once ...")
    solver = CommandSolver(job, log=log, fresh=False, retry_failed=True)
    try:
        out, cost = solver(**start)
    except Exception as exc:                                   # noqa: BLE001
        log(f"FAILED: {exc}")
        rec = solver.cache.get(solver.key_of(start), {})
        if rec.get("run_dir"):
            log(f"look in {rec['run_dir']} (stdout.txt, stderr.txt, params.json)")
        return False
    name = job.observable["name"]
    log(f"{name} = {out[name]:.10g}   cost = {cost:.6g}"
        f"{'' if out.get('converged', True) else '   (reported as not converged)'}")
    if job.relative:
        log(f"relative target {job.target:g} means an absolute error of {job.target * abs(out[name]):.3g}")
    log("the job file works; next:  accutune run " + (job.source_path or "job.yaml"))
    return True


TEMPLATE_YAML = '''# AccuTune job file -- edit the five numbered parts, then:  accutune check {fname}  and  accutune run {fname}
name: my simulation

# 1. The command that runs ONE simulation.  {{{{name}}}} is replaced by a parameter value.
#    The command runs inside a fresh directory made for that run ({{{{run_dir}}}}), so refer
#    to scripts and inputs next to this file as {{{{job_dir}}}}/...
#    Examples:
#      python3 {{{{job_dir}}}}/solver.py --steps {{{{steps}}}} --tol {{{{tol}}}}
#      lmp -in in.lammps -var cutoff {{{{cutoff}}}} -var order {{{{order}}}} > log.lammps
#      blockMesh > log.mesh && simpleFoam > log.simpleFoam && tail -1 postProcessing/forceCoeffs/0/coefficient.dat
command: python3 {{{{job_dir}}}}/solver.py --steps {{{{steps}}}} --tol {{{{tol}}}} --refresh {{{{refresh}}}}

# Files copied into every run directory with their placeholders filled in.  Use
# template_dir for a whole case (an OpenFOAM case, a LAMMPS input deck); every text file
# in it that contains {{{{...}}}} is rendered.
# template_dir: case
# files: {{"templates/in.lammps": "in.lammps"}}

# 2. The parameters to tune.  Values run COARSE (cheap, inaccurate) to FINE.
#    kind: discretisation  -- refining improves the answer and costs more (mesh, time
#                             step, cutoff, k-points, basis size)
#          nested-solver   -- a tolerance or iteration cap of a solver inside the outer
#                             problem (Newton, linear solver, SCF, constraint tolerance)
#          cost-only       -- changes cost but not the answer (preconditioner fill,
#                             how often a Jacobian or neighbour list is rebuilt)
#    start: the setting you would otherwise have used (where the measurement begins).
parameters:
  - {{name: steps,   kind: discretisation, values: [25, 50, 100, 200, 400, 800], start: 100}}
  - {{name: tol,     kind: nested-solver,  values: [1e-2, 1e-4, 1e-6, 1e-8, 1e-10], start: 1e-10}}
  - {{name: refresh, kind: cost-only,      values: [16, 8, 4, 2, 1], start: 1}}
#   model: exponential   -- add to a parameter whose error decays exponentially (a
#                           plane-wave or spectral cutoff; its values must increase)

# 3. What to read from the output, and from where.
observable:
  name: u_final
  source: stdout              # stdout, or file (then give path: relative to the run directory)
  regex: "u_final\\\\s*=\\\\s*([-+0-9.eE]+)"   # first capture group; the last match is used
  # key: forces.drag          # instead of regex: a JSON output and a key path
  # column: 2                 # instead: the last data line of a table, column 2 (1-based)
  # (with none of these, the last number in the text is used)

# 4. The accuracy you need in that observable: absolute, or relative to its value.
target: 1e-4
relative: false

# How the cost of a run is measured: wall-clock time (default), or a number read from
# the output like the observable (e.g. OpenFOAM's "ExecutionTime = 12.3 s").
# cost: {{regex: "ExecutionTime\\\\s*=\\\\s*([0-9.]+)"}}
# cost: {{regex: "work\\\\s*=\\\\s*([0-9.eE+-]+)"}}

# When is a run a failure?  A non-zero exit code is (unless allow_nonzero_exit: true).
# Add patterns that mark a crash (failed_if_regex) or a run whose inner solver did not
# converge (unconverged_if_regex, or converged_if_regex for a line that must appear).
# Patterns are searched in stdout, stderr, the files the observable and the cost are read
# from, and any file named in path.
failure:
  failed_if_regex: ["FOAM FATAL", "Traceback"]
  # unconverged_if_regex: "did not converge"
  # converged_if_regex: "SIMPLE solution converged"
  # path: log.simpleFoam

# 5. Options.  configuration v1.2.2 is the default; v1.2.1 is the article's program.
#    screen runs a cheap preliminary sweep (fewer runs, more expensive recommendations).
options:
  configuration: v1.2.2
  screen: false
  accept_unconverged: false
  # floor_probe:               # two settings refined beyond every value: measures the
  #   - {{steps: 1600, tol: 1e-12, refresh: 1}}    # round-off floor; targets near it are
  #   - {{steps: 3200, tol: 1e-12, refresh: 1}}    # declined instead of searched for

workdir: accutune_runs        # one directory per run, plus runs.jsonl (the log; a stopped
                               # tuning resumes from it)
output: accutune_result       # writes accutune_result.json and accutune_result.md
timeout: 3600                  # seconds per run
keep_runs: true
'''


def init_job(path: str = "accutune.yaml", overwrite: bool = False) -> str:
    """Write an annotated job file; returns the path."""
    if os.path.exists(path) and not overwrite:
        raise JobError(f"{path} exists; choose another name or pass --force")
    with open(path, "w") as f:
        f.write(TEMPLATE_YAML.format(fname=os.path.basename(path)))
    return path
