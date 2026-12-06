"""Proposition 2 tested on synthetic problems (Sections 3.12 and 5.1, S-1.7).

    python exp87_greedy_optimal.py          # about 15 seconds

300 problems that satisfy (B1)-(B3): the error is sum_k c_k h_k^p_k with positive c_k and the
cost is prod_k h_k^(-q_k).  Each has two to four parameters with five to seven values, a ratio
of 1.5 or 2 between successive sizes, orders from 1 to 3, cost exponents 1, 2 or 3 and a
target between the errors of the finest and of the coarsest setting.  With "tolerance" the
last parameter is a solver tolerance: values by decades, first order, 10% to 50% more cost
per decade.  The released program (errbudget.V121) searches from the coarsest setting or from
a random one, and the cheapest settings are found by enumeration.

The estimate of an exact power law is 1.25 times the error, so a setting is called acceptable
if its error is at most eta = 0.8 eps.  Counted for each variant: statement (i) at every
setting of the refinement (Step 6); statement (ii) at this eta; the searches whose refinement
stops at its first acceptable setting; and the searches that return, after Step 8, the
cheapest acceptable setting of the whole grid.  Writes data/greedy_optimal.json.
"""
import itertools
import json
import os

import numpy as np

from errbudget import Parameter, tune
from paths import OUT

ORDERS = np.linspace(0.25, 6.0, 121)        # the orders that the fit of Step 3 tries
PROBLEMS, SEED = 300, 20261206
VARIANTS = {"coarsest": dict(tolerance=False, random_start=False),
            "coarsest, tolerance": dict(tolerance=True, random_start=False),
            "random": dict(tolerance=False, random_start=True),
            "random, tolerance": dict(tolerance=True, random_start=True)}


def problem(rng, tolerance):
    ks = []
    d = int(rng.integers(2, 5))
    for k in range(d):
        m = int(rng.integers(5, 8))
        ratio = float(rng.choice([1.5, 2.0]))
        p = float(ORDERS[rng.integers(15, 60)])     # 0.97 to 3.1, on the grid: the fit is exact
        c = float(10 ** rng.uniform(-3, 0))
        q = float(rng.choice([1.0, 2.0, 3.0]))
        kind = "discretisation"
        if tolerance and k == d - 1:
            ratio, p, kind = 10.0, float(ORDERS[16]), "nested-solver"
            q = float(np.log(rng.uniform(1.1, 1.5)) / np.log(10.0))
        ks.append(dict(p=p, c=c, q=q, kind=kind, h=[ratio ** (-j) for j in range(m)]))
    return ks


def search(rng, tolerance, random_start):
    ks = problem(rng, tolerance)
    idx = list(itertools.product(*[range(len(k["h"])) for k in ks]))
    coarsest, finest = idx[0], idx[-1]
    E = {i: sum(k["c"] * k["h"][j] ** k["p"] for k, j in zip(ks, i)) for i in idx}
    C = {i: float(np.prod([k["h"][j] ** (-k["q"]) for k, j in zip(ks, i)])) for i in idx}
    # the estimate at the finest setting is within the target by a factor of 1.5, and the
    # coarsest setting misses by a factor of two
    lo, hi = 1.25 * E[finest] * 1.5, 0.5 * E[coarsest]
    if lo >= hi:
        return None
    eps = float(10 ** rng.uniform(np.log10(lo), np.log10(hi)))
    eta = 0.8 * eps
    names = [f"x{k}" for k in range(len(ks))]
    params = [Parameter(n, k["h"], k["kind"]) for n, k in zip(names, ks)]
    pos = [{v: j for j, v in enumerate(k["h"])} for k in ks]
    at = lambda setting: tuple(pos[k][setting[n]] for k, n in enumerate(names))

    def solver(**setting):
        i = at(setting)
        return 1.0 + E[i], C[i]

    start = tuple(int(rng.integers(0, len(k["h"]))) for k in ks) if random_start else coarsest
    r = tune(solver, params, eps, start={n: k["h"][j] for n, k, j in zip(names, ks, start)})
    trace = [at(t) for t in r.trace]
    refinement = [trace[0]]                 # Step 6: the moves before the first coarsening
    for t in trace[1:]:
        if t == refinement[-1] or any(a < b for a, b in zip(t, refinement[-1])):
            break
        refinement.append(t)
    # both statements compare with the settings that are nowhere coarser than the start
    above = [i for i in idx if all(a >= b for a, b in zip(i, start))]
    stmt_i = all(E[t] <= min(E[i] for i in above if C[i] <= C[t] * (1 + 1e-12)) * (1 + 1e-9)
                 for t in refinement)
    first = next((n for n, t in enumerate(refinement) if E[t] <= eta), None)
    stmt_ii = None
    if first is not None:
        # C(first) < kappa C(cheapest) with kappa = C(first) / C(previous setting)
        cheapest = min(C[i] for i in above if E[i] <= eta)
        stmt_ii = bool(first == 0 or C[refinement[first - 1]] <= cheapest * (1 + 1e-9))
    returned = at(r.settings)
    return dict(accepted=bool(r.certified), missed=bool(E[returned] > eps),
                statement_i=bool(stmt_i), statement_ii=stmt_ii,
                stops_at_first=first == len(refinement) - 1,
                to_acceptable=C[returned] / min(C[i] for i in idx if E[i] <= eta),
                to_optimal=C[returned] / min(C[i] for i in idx if E[i] <= eps))


def summary(rows):
    acc = [o for o in rows if o["accepted"]]
    a = np.array([o["to_acceptable"] for o in acc])
    tested = [o for o in rows if o["statement_ii"] is not None]
    return dict(problems=len(rows), accepted=len(acc), missed=sum(o["missed"] for o in acc),
                statement_i=sum(o["statement_i"] for o in rows),
                statement_ii=sum(o["statement_ii"] for o in tested),
                statement_ii_tested=len(tested),
                stops_at_first=sum(o["stops_at_first"] for o in rows),
                cheapest_acceptable=int(np.sum(np.abs(a - 1) < 1e-9)),
                to_acceptable=dict(median=float(np.median(a)), p90=float(np.quantile(a, 0.9)),
                                   max=float(a.max())),
                to_optimal_median=float(np.median([o["to_optimal"] for o in acc])))


def main():
    out = {}
    for name, variant in VARIANTS.items():
        rng = np.random.default_rng(SEED)
        rows = []
        while len(rows) < PROBLEMS:
            o = search(rng, **variant)
            if o is not None:
                rows.append(o)
        s = out[name] = summary(rows)
        t = s["to_acceptable"]
        print(f"start: {name}\n"
              f"  accepted {s['accepted']} of {s['problems']}, missed {s['missed']}\n"
              f"  statement (i) holds in {s['statement_i']}; statement (ii) in "
              f"{s['statement_ii']} of {s['statement_ii_tested']}; the refinement stops at its "
              f"first acceptable setting in {s['stops_at_first']}\n"
              f"  returns the cheapest acceptable setting in {s['cheapest_acceptable']}; cost "
              f"over the cheapest acceptable: median {t['median']:.2f}, 90% within "
              f"{t['p90']:.2f}, largest {t['max']:.0f}; over the optimal: median "
              f"{s['to_optimal_median']:.2f}", flush=True)
    json.dump(out, open(os.path.join(OUT, "greedy_optimal.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
