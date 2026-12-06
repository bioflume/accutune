#!/usr/bin/env python3
"""Assessment of a reused setting on the reuse study (Sections 5.4 and S-6 of the revised
article), on the Mac:

    python3 analysis/assess.py --runs results/<pack>/runs --out results/<pack>/res
                               [--starts-every K] [--engine DIR]

Not part of PROTOCOL.md: this analysis was designed after the results of the study were
known.  It uses the stored runs, references and targets of reuse.py.

To assess a setting at a member, errbudget runs every step but the refinement and the
coarsening there: tune with start=setting and max_iter=0.  The answer is compared with the
error of the setting against the reference of that member (reuse.py, 4).

  1. the default-start search at every member (reuse.py, 7), each accepted setting assessed
     at every member;
  2. the searches from every converged start at every member (--starts-every K: every K-th
     start only, for tests): whether the accepted settings meet the target at the member of
     the search, and every distinct setting assessed at every member;
  3. the error of c_D along the mesh at the solver tolerances of the tutorial, and the runs
     that failed: they show which meshes enter the fit of a search and of an assessment.
K and K_a are the CPU time of a search and of an assessment over that of one run at the
setting.  Writes assess_summary.json.
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import os

import numpy as np

from reuse import engine, load_runs, md_table, params_of, references, reuse, study, tensor

VERDICTS = ("accepted, meets", "accepted, misses", "declined, meets", "declined, misses",
            "accepted, no reference", "declined, no reference")


def tune(eb, T, start_idx, target, **kw):
    """errbudget as a user calls it, on the stored runs of one member (as reuse.search, with
    the keyword arguments of tune): a search, or with max_iter=0 an assessment of the start."""
    used = []

    def solver(**setting):
        i = study.index_of(setting)
        v, cost, info = T[i]
        if not math.isfinite(cost["cpu"]):
            raise eb.RunFailed(f"no stored run for {setting}")
        if i not in used:
            used.append(i)
        return {"cd": v if math.isfinite(v) else 0.0, "converged": bool(info["converged"])}, cost["cpu"]

    res = eb.tune(solver, params_of(eb), target=target, observable="cd", start=study.setting_of(start_idx),
                  relative=True, **kw)
    idx = tuple(study.index_of(res.settings))
    spent = sum(T[i][1]["cpu"] for i in used if math.isfinite(T[i][1]["cpu"]))
    shares = res.budget_shares
    # K of a search is in runs at the setting that it returns, K_a of an assessment in runs at
    # the setting that it is given
    at = tuple(start_idx) if kw.get("max_iter") == 0 else idx
    return dict(accepted=bool(res.certified), index=idx, runs=len(used), K=spent / T[at][1]["cpu"],
                estimate=abs(float(res.error_estimate)) / res.target,
                largest=max(shares, key=shares.get) if shares else None,
                finest=study.LADDERS[0][max(i[0] for i in used)],
                last_study=res.trace[-1] if res.trace else None)


def pairs(eb, Ts, refs, settings, tg):
    """Every (setting found at one member, other member): the answer of the assessment and
    whether the setting meets the target there.  settings: {member: [index, ...]}."""
    with_ref = [m for m in study.MEMBERS if refs[m]["has_ref"]]
    first, last = study.MEMBERS[0], study.MEMBERS[-1]
    count, largest = collections.Counter(), collections.Counter()
    K_a, runs, over, rows, misses, own = [], [], [], [], [], {}
    for re_s, found in settings.items():
        for idx in found:
            ru = reuse(Ts, refs, idx, tg)
            met = {m: v["met"] for m, v in ru.items()}
            # the search accepted the setting at its own member, whatever the assessment says
            acc = {re_s: True}
            count["misses at the member of the search"] += re_s in met and not met[re_s]
            for re_ in study.MEMBERS:
                a = tune(eb, Ts[re_], idx, tg, max_iter=0)
                if re_ == re_s:
                    own[re_s, idx] = a
                    count["declined at the member of the search"] += not a["accepted"]
                    continue
                acc[re_] = a["accepted"]
                K_a.append(a["K"])
                runs.append(a["runs"])
                truth = ("meets" if met[re_] else "misses") if re_ in met else "no reference"
                verdict = ("accepted, " if a["accepted"] else "declined, ") + truth
                count[verdict] += 1
                if verdict == "accepted, misses":
                    misses.append(dict(searched_at=re_s, setting=study.setting_of(idx), member=re_,
                                       error_over_eps=ru[re_]["ratio"], estimate_over_eps=a["estimate"]))
                if verdict == "declined, meets":
                    over.append(a["estimate"] / ru[re_]["ratio"])
                    largest[a["largest"]] += 1
            # the rule of Section 5.4: accepted at two members, reused at the members between
            # them; tested among the members with a reference
            at = [k for k, m in enumerate(with_ref) if acc[m]]
            count["one interval"] += bool(at) and at == list(range(at[0], at[-1] + 1))
            for i, k0 in enumerate(at):
                for k1 in at[i + 1:]:
                    if k1 > k0 + 1:
                        count["in between"] += 1
                        count["in between, miss"] += not all(met[m] for m in with_ref[k0:k1 + 1])
            if acc[first] and acc[last]:
                count["both ends"] += 1
                count["both ends, meets everywhere"] += all(met.values())
            rows.append([re_s, f"{study.setting_of(idx)}",
                         ", ".join(f"{m:g}" for m in study.MEMBERS if acc[m]),
                         ", ".join(f"{m:g}" for m in with_ref if met[m])])
    out = dict(settings=sum(len(v) for v in settings.values()), **{k: count[k] for k in VERDICTS},
               misses_at_own_member=count["misses at the member of the search"],
               declined_at_own_member=count["declined at the member of the search"],
               runs=[min(runs), float(np.median(runs)), max(runs)], K_a_median=float(np.median(K_a)),
               declined_meets_estimate_over_error=float(np.median(over)) if over else None,
               declined_meets_largest_share=dict(largest),
               one_interval=count["one interval"], intervals=count["in between"],
               intervals_with_miss=count["in between, miss"], both_ends=count["both ends"],
               both_ends_meet_everywhere=count["both ends, meets everywhere"], accepted_misses=misses)
    return out, rows, own


def report(name, s):
    print(f"{name}: {s['settings']} settings; " + "; ".join(f"{k} {s[k]}" for k in VERDICTS))
    print(f"   at the member of its search: {s['misses_at_own_member']} settings miss, the assessment "
          f"declines {s['declined_at_own_member']}")
    print(f"   an assessment: {s['runs']} runs (least, median, most), K_a median {s['K_a_median']:.3g}")
    if s["declined, meets"]:
        print(f"   declined although it meets: median estimate / error "
              f"{s['declined_meets_estimate_over_error']:.3g}; parameter with the largest share of the "
              f"estimate {s['declined_meets_largest_share']}")
    print(f"   settings whose accepted members form one interval {s['one_interval']}; pairs of accepted "
          f"members with a member in between {s['intervals']}, with a miss in between "
          f"{s['intervals_with_miss']}; settings accepted at Re {study.MEMBERS[0]:g} and "
          f"{study.MEMBERS[-1]:g}: {s['both_ends']}, of which {s['both_ends_meet_everywhere']} meet at "
          f"every member with a reference")
    for m in s["accepted_misses"]:
        print(f"   accepted but misses: {m['setting']} found at Re {m['searched_at']:g}, at Re "
              f"{m['member']:g}: error {m['error_over_eps']:.3g} eps, estimate "
              f"{m['estimate_over_eps']:.3g} eps")


def every_start(eb, Ts, refs, tg, every):
    """The searches from every converged start at every member: the distinct accepted settings
    and whether they meet the target at the member of the search."""
    settings, rows, total, K = {}, [], collections.Counter(), []
    arcs = lambda indices: ", ".join(str(n) for n in sorted({study.LADDERS[0][i[0]] for i in indices}))
    for re_ in study.MEMBERS:
        starts = [i for i in study.GRID if Ts[re_][i][2]["converged"]][::every]
        found = collections.defaultdict(list)
        searches = {}
        for s in starts:
            r = searches[s] = tune(eb, Ts[re_], s, tg)
            if r["accepted"]:
                found[r["index"]].append(s)
                K.append(r["K"])
        settings[re_] = sorted(found)
        row = [re_, len(starts), sum(len(v) for v in found.values()), len(found)]
        if refs[re_]["has_ref"]:
            own = {idx: reuse(Ts, refs, idx, tg)[re_] for idx in found}
            missed = [idx for idx in found if not own[idx]["met"]]
            from_ = [s for idx in missed for s in found[idx]]
            est = [searches[s]["estimate"] for s in from_]
            row += [len(from_), len(missed), max((v["ratio"] for v in own.values()), default=math.nan),
                    arcs(missed), arcs(from_), max((searches[s]["finest"] for s in from_), default="-"),
                    f"{min(est):.3g} to {max(est):.3g}" if est else "-"]
            total.update(accepted=row[2], distinct=row[3], missed=row[4], missed_distinct=row[5])
        else:
            row += ["-"] * 7
        rows.append(row)
    return settings, rows, dict(total, K_median=float(np.median(K)) if K else math.nan)


def along_the_mesh(Ts, refs, tg):
    """Signed error of c_D over the target along the mesh, at the tolerances of the tutorial."""
    rows = []
    for re_ in study.MEMBERS:
        if refs[re_]["has_ref"]:
            q = refs[re_]["q_ref"]
            cd = [Ts[re_][study.index_of(dict(study.TUTORIAL, n_arc=n))][0] for n in study.LADDERS[0]]
            rows.append([re_] + [round((v - q) / (tg * abs(q)), 3) for v in cd])
    return rows


def failed_runs(Ts):
    """The runs that failed, by mesh and by the cells on the coarsest multigrid level: a
    failed run does not enter the fit along the mesh."""
    count = collections.Counter()
    for T in Ts.values():
        for idx, (_, _, info) in T.items():
            if info.get("status") == "failed":
                s = study.setting_of(idx)
                count[s["n_arc"], s["n_coarsest"]] += 1
    return [[n, c, count[n, c]] for n, c in sorted(count)]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out")
    ap.add_argument("--engine")
    ap.add_argument("--starts-every", type=int, default=1)
    a = ap.parse_args(argv)
    eb = engine(a.engine)
    runs = load_runs(a.runs)
    out_dir = a.out or os.path.join(os.path.dirname(os.path.abspath(a.runs)), "res")
    os.makedirs(out_dir, exist_ok=True)
    refs = references(runs)
    Ts = {re_: tensor(runs, re_) for re_ in study.MEMBERS}
    failed = failed_runs(Ts)
    summary = dict(engine=getattr(eb, "__version__", "?"), failed_runs=failed, targets={})
    print(f"errbudget {summary['engine']}")
    print(f"members with a reference: {sum(r['has_ref'] for r in refs.values())} of {len(study.MEMBERS)}")
    print("failed runs over the 13 members:")
    print(md_table(["n_arc", "n_coarsest", "failed runs"], failed))
    for tg in study.TARGETS:
        print(f"\n== Target {tg:.1%}")
        searches = {re_: tune(eb, Ts[re_], study.START_IDX, tg) for re_ in study.MEMBERS}
        default = {re_: [r["index"]] for re_, r in searches.items() if r["accepted"]}
        s1, rows, own = pairs(eb, Ts, refs, default, tg)
        s1["K_median"] = float(np.median([searches[re_]["K"] for re_ in default]))
        # the last study of a search is at its last setting before Step 9
        for row in rows:
            r = searches[row[0]]
            row += [r["last_study"]["n_coarsest"], own[row[0], r["index"]]["accepted"]]
        s1["declined_at_own_member_last_study_1000"] = sum(
            r[4] == 1000 and not r[5] for r in rows)
        print("-- 1. the default-start search at each member, assessed at every member")
        print(md_table(["searched at Re", "setting", "accepted at Re", "meets at Re",
                        "n_coarsest of the last study of the search",
                        "assessment accepts at the member of the search"], rows))
        report("default start", s1)
        print(f"   declined at the member of its search after a last study at n_coarsest 1000: "
              f"{s1['declined_at_own_member_last_study_1000']}")
        print(f"   a search: K median {s1['K_median']:.3g}")

        settings, rows, total = every_start(eb, Ts, refs, tg, a.starts_every)
        print("-- 2. the searches from every converged start at each member")
        print(md_table(["searched at Re", "starts", "accepted", "distinct settings", "accepted that miss",
                        "distinct settings that miss", "largest error / eps", "n_arc of the misses",
                        "n_arc of their starts", "finest n_arc that they ran", "their estimate / eps"],
                       rows))
        print(f"members with a reference: {total['accepted']} accepted searches, {total['missed']} miss "
              f"at the member of the search; {total['distinct']} distinct settings, "
              f"{total['missed_distinct']} miss; K median over every accepted search "
              f"{total['K_median']:.3g}")
        s2, _, _ = pairs(eb, Ts, refs, settings, tg)
        report("every start", s2)

        mesh = along_the_mesh(Ts, refs, tg)
        print("-- 3. (c_D - reference) / eps along the mesh, at the solver tolerances of the tutorial")
        print(md_table(["Re"] + [f"n_arc {n}" for n in study.LADDERS[0]], mesh))
        summary["targets"][str(tg)] = dict(default_start=s1, every_start=dict(s2, searches=total),
                                           error_along_the_mesh={f"{r[0]:g}": r[1:] for r in mesh})

    path = os.path.join(out_dir, "assess_summary.json")
    with open(path, "w") as f:
        json.dump(summary, f, indent=1)
    print(f"\nsummary written to {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
