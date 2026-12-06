"""analysis/assess.py end to end on the synthetic study of test_analysis.py (written by an
agent; not acceptance evidence until the author reviews it)."""
import json
import os

from test_analysis import ARTICLE, pytestmark, study, write_store  # noqa: F401

VERDICTS = ("accepted, meets", "accepted, misses", "declined, meets", "declined, misses",
            "accepted, no reference", "declined, no reference")


def test_assessment_on_a_synthetic_study(tmp_path, capsys):
    import assess
    runs = tmp_path / "runs"
    write_store(str(runs))
    assert assess.main(["--runs", str(runs), "--out", str(tmp_path / "res"), "--starts-every", "150",
                        "--engine", os.path.join(ARTICLE, "src")]) == 0
    s = json.load(open(tmp_path / "res" / "assess_summary.json"))
    others = len(study.MEMBERS) - 1
    for tg in ("0.01", "0.003"):
        for part in ("default_start", "every_start"):
            p = s["targets"][tg][part]
            # every setting is assessed once at every other member
            assert sum(p[v] for v in VERDICTS) == p["settings"] * others
            assert len(p["accepted_misses"]) == p["accepted, misses"]
            assert p["intervals_with_miss"] <= p["intervals"]
            assert p["both_ends_meet_everywhere"] <= p["both_ends"] <= p["settings"]
            assert p["runs"][0] >= 1 and p["K_a_median"] > 0
        d = s["targets"][tg]["default_start"]
        assert 0 < d["settings"] <= len(study.MEMBERS) and d["K_median"] > d["K_a_median"]
        e = s["targets"][tg]["every_start"]["searches"]
        assert e["missed"] <= e["accepted"] and e["missed_distinct"] <= e["distinct"]
    out = capsys.readouterr().out
    assert "the default-start search at each member, assessed at every member" in out
