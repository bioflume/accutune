"""Assessment of a setting that is reused at another member of a parameter study (Section
5.4, S-6.2, Table S-6.1).

    python exp88_reuse_assess.py      # reruns the solvers: 1.5 CPU-hours, nearly all for the
                                      # cavity, on ERRBUDGET_JOBS processes (default 2)

Two studies with exact solutions and the candidate values of the article: the
one-dimensional Burgers problem (L2) at 22 viscosities, and the boundary-layer cavity (L5)
at nine widths of the layer.  At every member the released program (errbudget.V121) searches
from the middle of every list, for two observables at relative targets of 1e-2 and 3e-3.
Each accepted setting is then assessed at every other member: tune with start=setting and
max_iter=0 runs every step but the refinement and the coarsening (Steps 6 and 8).  The answer
is compared with the true error of the setting there.  K and K_a are the summed cost of the
runs of a search and of an assessment, over the cost of one run at the setting.

Writes data/reuse_assess.json and the rows of Table S-6.1 to
figures/tab_sup_reuse_check.tex; prints the table and the totals quoted in the text.
"""
import json
import os
from multiprocessing import Pool

import numpy as np

import grids
from errbudget import Parameter, tune
from errbudget.problems import Burgers1D, DrivenCavity
from exp70_tables import tex_int, tex_tg
from paths import HERE, OUT

# members from the hardest (thinnest layer) to the easiest
STUDIES = {
    "burgers": dict(label="Burgers, viscosity", grid=grids.L2,
                    make=lambda mu: Burgers1D(nu=mu, T=1.0),
                    members=[0.02, 0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.07, 0.08, 0.09,
                             0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.24, 0.28, 0.32, 0.40, 0.50],
                    observables={"energy": "energy", "dissipation": "dissipation rate"}),
    "cavity": dict(label="Cavity, width of the layer", grid=grids.L5,
                   make=lambda mu: DrivenCavity(nu=1e-2, delta=mu),
                   members=[0.02, 0.025, 0.03, 0.04, 0.05, 0.07, 0.10, 0.14, 0.20],
                   observables={"psi_min": "streamfunction minimum",
                                "omega_lid": "vorticity at the lid"}),
}
TARGETS = [1e-2, 3e-3]


class Member:
    """One member of a study: its solver and the runs made at it so far."""

    def __init__(self, study, mu, runs=None):
        G = STUDIES[study]["grid"]
        self.names = G["names"]
        self.params = [Parameter(n, v, k, h=dict(zip(v, s)).__getitem__)
                       for n, v, k, s in zip(G["names"], G["lad"], G["kinds"], grids.hs(G))]
        self.problem = STUDIES[study]["make"](mu)
        self.exact = self.problem.exact_observables()
        self.runs = runs or {}
        self.used = set()

    def run(self, setting):
        key = tuple(setting[n] for n in self.names)
        if key not in self.runs:
            obs, cost, _, info = self.problem.run(setting)
            self.runs[key] = (obs, cost, bool(info["converged"]))
        self.used.add(key)
        return self.runs[key]

    def tune(self, ob, tg, **kw):
        """A search or an assessment, with its number of runs and its cost in runs at the
        setting given (the returned one by default)."""
        def solver(**setting):
            obs, cost, converged = self.run(setting)
            return {ob: obs[ob], "converged": converged}, cost
        self.used = set()
        r = tune(solver, self.params, tg * abs(self.exact[ob]), observable=ob, **kw)
        spent = sum(self.runs[k][1] for k in self.used)
        return r, len(self.used), spent / self.run(kw.get("start") or r.settings)[1]

    def meets(self, setting, ob, tg):
        obs, _, converged = self.run(setting)
        return bool(converged and abs(obs[ob] - self.exact[ob]) <= tg * abs(self.exact[ob]))


def search(arg):
    study, mu = arg
    m = Member(study, mu)
    out = {}
    for ob in STUDIES[study]["observables"]:
        for tg in TARGETS:
            r, runs, K = m.tune(ob, tg)
            out[ob, tg] = dict(accepted=bool(r.certified), setting=r.settings, runs=runs, K=K,
                               meets=m.meets(r.settings, ob, tg))
    return out, m.runs


def assess(arg):
    study, mu, runs, settings = arg
    m = Member(study, mu, runs)
    out = {}
    for (ob, tg, mu_s), setting in settings.items():
        if mu_s == mu:
            continue
        r, n, K = m.tune(ob, tg, start=setting, max_iter=0)
        out[ob, tg, mu_s] = dict(accepted=bool(r.certified), meets=m.meets(setting, ob, tg),
                                 runs=n, K=K)
    return out


def case_row(study, ob, tg, members, searches, assessed):
    """One row of Table S-6.1, with the members at which each setting is accepted and at
    which it meets the target."""
    row = dict(study=study, ob=ob, target=tg, searches=0, accepted_meets=0, accepted_misses=0,
               declined_meets=0, declined_misses=0, declined_meets_harder=0,
               declined_meets_easier_gmres=0, one_interval=0, intervals=0, intervals_with_miss=0,
               settings=[])
    K, K_a, runs, runs_a = [], [], [], []
    for a, mu_s in enumerate(members):
        s = searches[mu_s][ob, tg]
        if not s["accepted"]:
            continue
        row["searches"] += 1
        K.append(s["K"]); runs.append(s["runs"])
        acc, meets = [], []
        for b, mu in enumerate(members):
            c = dict(accepted=True, meets=s["meets"]) if b == a else assessed[mu][ob, tg, mu_s]
            acc.append(c["accepted"]); meets.append(c["meets"])
            if b == a:
                continue
            K_a.append(c["K"]); runs_a.append(c["runs"])
            row[("accepted" if c["accepted"] else "declined")
                + ("_meets" if c["meets"] else "_misses")] += 1
            if c["meets"] and not c["accepted"]:
                # members are ordered from the hardest: b < a is harder than the search's
                row["declined_meets_harder"] += b < a
                row["declined_meets_easier_gmres"] += b > a and s["setting"]["gmres_tol"] == 1e-2
        at = [b for b, x in enumerate(acc) if x]
        row["one_interval"] += at == list(range(at[0], at[-1] + 1))
        for i, b0 in enumerate(at):
            for b1 in at[i + 1:]:
                if b1 > b0 + 1:
                    # the rule of Section 5.4: accepted at both ends, reused in between
                    row["intervals"] += 1
                    row["intervals_with_miss"] += not all(meets[b0:b1 + 1])
        row["settings"].append(dict(member=mu_s, setting=s["setting"],
                                    accepted_at=[members[b] for b in at],
                                    meets_at=[mu for mu, x in zip(members, meets) if x]))
    med = lambda v: float(np.median(v))
    row.update(K=med(K), K_a=med(K_a), runs=[min(runs), med(runs), max(runs)],
               runs_a=[min(runs_a), med(runs_a), max(runs_a)])
    return row, K, K_a


def main():
    rows, tex = [], []
    with Pool(int(os.environ.get("ERRBUDGET_JOBS", 2))) as pool:
        for study, S in STUDIES.items():
            members = S["members"]
            found = pool.map(search, [(study, mu) for mu in members], chunksize=1)
            searches = {mu: f[0] for mu, f in zip(members, found)}
            settings = {(ob, tg, mu): s["setting"] for mu in members
                        for (ob, tg), s in searches[mu].items() if s["accepted"]}
            got = pool.map(assess, [(study, mu, f[1], settings) for mu, f in zip(members, found)],
                           chunksize=1)
            assessed = dict(zip(members, got))
            K_all, Ka_all = [], []
            label = S["label"]
            for ob, name in S["observables"].items():
                for tg in TARGETS:
                    row, K, K_a = case_row(study, ob, tg, members, searches, assessed)
                    rows.append(row)
                    K_all += K; Ka_all += K_a
                    tex.append(f"{label} & {name} & {tex_tg(tg)} & {row['searches']} & "
                               f"{tex_int(row['accepted_meets'])} & {row['accepted_misses']} & "
                               f"{row['declined_meets']} & {row['declined_misses']} & "
                               f"{row['K_a']:.0f} & {row['K']:.0f} \\\\")
                    label = ""
                    print(f"{study:<8} {ob:<12} {tg:<6g} searches {row['searches']:>2}  accepted: "
                          f"meets {row['accepted_meets']:>4}, misses {row['accepted_misses']}  "
                          f"declined: meets {row['declined_meets']:>3}, misses "
                          f"{row['declined_misses']:>3}  K_a {row['K_a']:.1f}  K {row['K']:.0f}  "
                          f"runs: assessment {row['runs_a']}, search {row['runs']}", flush=True)
            print(f"{study}: median K_a {np.median(Ka_all):.1f} over the pairs, median K "
                  f"{np.median(K_all):.0f} over the accepted searches", flush=True)
    tot = lambda k: sum(r[k] for r in rows)
    pairs = sum(tot(k) for k in ("accepted_meets", "accepted_misses", "declined_meets",
                                 "declined_misses"))
    print(f"\nboth studies: {tot('searches')} accepted searches, {pairs} pairs: accepted "
          f"{tot('accepted_meets')} that meet and {tot('accepted_misses')} that miss; declined "
          f"{tot('declined_misses')} that miss and {tot('declined_meets')} that meet "
          f"({tot('declined_meets') / (tot('declined_meets') + tot('accepted_meets')):.1%} of "
          f"the pairs that meet)")
    print(f"declined though it meets: {tot('declined_meets_harder')} at a member harder than "
          f"that of the search; {tot('declined_meets_easier_gmres')} at an easier member for a "
          f"setting with a GMRES tolerance of 1e-2")
    print(f"settings whose accepted members form one interval: {tot('one_interval')} of "
          f"{tot('searches')}; pairs of accepted members with a member in between: "
          f"{tot('intervals')}, with a miss in between: {tot('intervals_with_miss')}")
    tex += ["\\midrule",
            f"Both studies & & & {tot('searches')} & {tex_int(tot('accepted_meets'))} & "
            f"{tot('accepted_misses')} & {tot('declined_meets')} & {tot('declined_misses')} "
            f"& & \\\\"]
    json.dump(rows, open(os.path.join(OUT, "reuse_assess.json"), "w"), indent=1)
    path = os.path.join(HERE, "figures", "tab_sup_reuse_check.tex")
    open(path, "w").write("\n".join(tex) + "\n")


if __name__ == "__main__":
    main()
