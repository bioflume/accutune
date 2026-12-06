"""The cost ratio of an accepted setting split into two factors, and the cost of assessing a
setting without a search (Sections 5.1 and 5.4, S-1.7, Table S-1.1).

    python exp86_cost_split.py [CASE ...]     # about 15 minutes; every graded test case

To assess a setting, the released program (errbudget.V121) runs every step but the
refinement and the coarsening (Steps 6 and 8) there: run_protocol with max_iter=0.  A setting
is acceptable if the assessment accepts it.  Every converged setting is assessed, and every
search of pooled.py v1.2.1 is repeated.  The cost ratio of an accepted search,
cost(returned) / cost(optimal), is the product of

    estimate = cost(cheapest acceptable) / cost(optimal)      the reference is not known
    search   = cost(returned) / cost(cheapest acceptable)     the search stops elsewhere

K and K_a are the summed cost of the runs of a search and of an assessment, over the cost of
one run at the setting that each returns.  K_a is taken at the settings that the searches
return; "K_a (acceptable)" is its median over every acceptable setting.  Writes
data/cost_split.json, one row per test case with an accepted search (a run on selected cases
replaces only their rows), and the rows of Table S-1.1 to figures/tab_sup_split.tex; prints
the table and the totals quoted in the text.
"""
import json
import os
import sys

import numpy as np

import pooled as P
from errbudget import run_protocol
from exp70_tables import tex_int
from exp72_baselines_pooled import counting, load_cases
from paths import HERE, OUT

CFG = P.CONFIGS["v1.2.1"]
GROUPS = [("Burgers and Gray--Scott problems", ["L2", "L3", "L4"]),
          ("Boundary-layer cavity", ["L5"]),
          ("Steady cylinder flow (OpenFOAM)", ["2D-1"]),
          ("Periodic cylinder flow (OpenFOAM)", ["2D-2h"]),
          ("Ionic crystal (LAMMPS)", ["LMP-20", "LMP-40", "LMP-64"]),
          ("Water box, double precision (GROMACS)", ["GMX-d"]),
          ("Water box, mixed precision (GROMACS)", ["GMX-s"]),
          ("Silicon (ABINIT)", ["ABINIT"]),
          ("Silicon (Quantum ESPRESSO)", ["QE"])]
KEYS = [k for _, ks in GROUPS for k in ks]      # without the coarser 2D-2 study, as Table 4
SAME = 1 + 1e-9                                 # two costs are equal up to round-off


def median(xs):
    xs = [x for x in xs if x is not None and np.isfinite(x)]
    return float(np.median(xs)) if xs else float("nan")


def cell(case, ob, tg):
    eps = tg * abs(case.exact[ob])
    T = case.tensor

    def look(i):
        # as pooled.replay: a failed run costs nothing, an unconverged run is paid for
        i = tuple(i)
        v = T[i]
        if not np.isfinite(v[1]):
            return np.nan, np.inf
        if not case.converged(i):
            return np.nan, v[1]
        return v[0][ob], v[1]

    def spent(lk):
        return sum(v[1] for v in lk.seen.values() if np.isfinite(v[1]))

    kw = dict(CFG["kw"])
    if case.floor is not None:
        kw["noise_floor"] = case.floor
    kw.update(hs=case.HS, kinds=case.KINDS, models=case.models)
    G = case.grid()
    good = [i for i in G if case.usable(i) and case.converged(i)]
    err = {i: abs(T[i][0][ob] - case.exact[ob]) for i in G if case.usable(i)}
    feas = [i for i in good if err[i] <= eps]
    if not feas:
        return None
    c_opt = min(T[i][1] for i in feas)

    assessed = {}
    for i in good:
        lk = counting(look)
        r = run_protocol(lk, case.LAD, i, eps, max_iter=0, **kw)
        if r["certified"]:
            # Step 9 still runs, so the accepted setting is i with its cost-only parameters
            # at their cheapest values
            q = tuple(r["proposal"])
            assessed[i] = dict(cost=T[q][1], K=spent(lk) / T[q][1], missed=bool(err[q] > eps))
    if not assessed:
        return None
    c_acc = min(v["cost"] for v in assessed.values())

    coarsest = tuple(0 for _ in case.LAD)
    middle = tuple(len(l) // 2 for l in case.LAD)
    rows, by_start = [], {}
    for a in [i for i in G if case.usable(i)]:
        lk = counting(look)
        r = run_protocol(lk, case.LAD, a, eps, **kw)
        if not r["certified"]:
            continue
        q = tuple(r["proposal"])
        row = dict(ratio=T[q][1] / c_opt, search=T[q][1] / c_acc, K=spent(lk) / T[q][1],
                   # a search can accept a setting that the assessment alone declines
                   K_a=assessed[q]["K"] if q in assessed else None)
        rows.append(row)
        if a in (coarsest, middle):
            by_start[a] = row["search"]
    if not rows:
        return None
    return dict(case=case.key, ob=ob, target=tg, settings=len(good), acceptable=len(assessed),
                acceptable_missed=sum(v["missed"] for v in assessed.values()),
                estimate=c_acc / c_opt, accepted=len(rows),
                ratio=median([r["ratio"] for r in rows]),
                search=median([r["search"] for r in rows]),
                cheapest=sum(r["search"] < SAME for r in rows),
                K=median([r["K"] for r in rows]),
                K_a=median([r["K_a"] for r in rows]),
                K_a_acceptable=median([v["K"] for v in assessed.values()]),
                search_from_coarsest=by_start.get(coarsest),
                search_from_middle=by_start.get(middle))


def group_row(R):
    return dict(cases=len(R), acceptable=sum(r["acceptable"] for r in R),
                missed=sum(r["acceptable_missed"] for r in R),
                ratio=median([r["ratio"] for r in R]), estimate=median([r["estimate"] for r in R]),
                search=median([r["search"] for r in R]),
                cheapest=sum(r["cheapest"] for r in R) / sum(r["accepted"] for r in R),
                K=median([r["K"] for r in R]), K_a=median([r["K_a"] for r in R]),
                K_a_acceptable=median([r["K_a_acceptable"] for r in R]))


def summary(rows):
    groups = [(g, [r for r in rows if r["case"] in ks]) for g, ks in GROUPS]
    groups = [(g, R) for g, R in groups if R] + [("All groups", rows)]
    tex = []
    print(f"{'group':<38} {'cases':>5} {'accept.':>7} {'missed':>6} {'ratio':>6} {'estim.':>6} "
          f"{'search':>6} {'cheapest':>8} {'K':>6} {'K_a':>6} {'K_a (acceptable)':>16}")
    for g, R in groups:
        s = group_row(R)
        print(f"{g:<38} {s['cases']:>5} {s['acceptable']:>7} {s['missed']:>6} {s['ratio']:>6.2f} "
              f"{s['estimate']:>6.2f} {s['search']:>6.2f} {s['cheapest']:>8.0%} {s['K']:>6.0f} "
              f"{s['K_a']:>6.0f} {s['K_a_acceptable']:>16.0f}")
        if g == "All groups":
            tex.append("\\midrule")
        tex.append(f"{g} & {s['cases']} & {tex_int(s['acceptable'])} & {s['estimate']:.1f} & "
                   f"{s['search']:.1f} & {100 * s['cheapest']:.0f}\\% & {tex_int(round(s['K']))} & "
                   f"{tex_int(round(s['K_a']))} \\\\")
    n = sum(r["accepted"] for r in rows)
    print(f"\n{len(rows)} test cases with an accepted search; {n} accepted searches, "
          f"{sum(r['cheapest'] for r in rows)} of which return the cheapest acceptable setting")
    for name, key in [("coarsest setting", "search_from_coarsest"),
                      ("middle of every list", "search_from_middle")]:
        v = [r[key] for r in rows if r[key] is not None]
        print(f"search from the {name}: accepted in {len(v)} test cases, returns the cheapest "
              f"acceptable setting in {sum(x < SAME for x in v)}")
    return "\n".join(tex) + "\n"


def main():
    keys = sys.argv[1:] or KEYS
    rows = []
    for case in load_cases(keys):
        for ob, tgs in case.targets.items():
            for tg in tgs:
                if not case.admitted(ob, tg):
                    continue
                o = cell(case, ob, tg)
                if o is None:
                    continue
                rows.append(o)
                print(f"{case.key:<7} {ob:<16} {tg:<7.0e} acceptable {o['acceptable']:>4} "
                      f"accepted {o['accepted']:>4} ratio {o['ratio']:.2f} = estimate "
                      f"{o['estimate']:.2f} x search {o['search']:.2f} (medians)", flush=True)
    path = os.path.join(OUT, "cost_split.json")
    if sys.argv[1:] and os.path.exists(path):
        rows = [r for r in json.load(open(path)) if r["case"] not in keys] + rows
    order = lambda r: (KEYS.index(r["case"]), r["ob"], -r["target"])
    rows = sorted(rows, key=order)
    json.dump(rows, open(path, "w"), indent=1)
    open(os.path.join(HERE, "figures", "tab_sup_split.tex"), "w").write(summary(rows))


if __name__ == "__main__":
    main()
