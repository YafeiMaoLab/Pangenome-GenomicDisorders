import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

p = argparse.ArgumentParser()
for k in ["old", "new", "iterations", "report"]:
    p.add_argument("--" + k, type=Path, required=True)
a = p.parse_args()
old = {}
counts = Counter()
seen = set()
with a.old.open() as h:
    for r in csv.DictReader(h, delimiter="\t"):
        old[r["locus_id"]] = r
limits = json.load(a.iterations.open())
with a.new.open() as h:
    for r in csv.DictReader(h, delimiter="\t"):
        uid = r["locus_id"]
        assert uid not in seen, uid
        seen.add(uid)
        counts["rows"] += 1
        counts["status:" + r["status"]] += 1
        cn = r["CN"]
        if r["status"] == "called":
            assert math.isfinite(float(cn)) and float(cn) > 0
            assert (
                r["sample_contig"]
                and int(r["legacy_called_start"]) >= 1
                and int(r["legacy_called_end"]) >= int(r["legacy_called_start"])
            )
            if uid in limits:
                info = limits[uid]
                assert info.get("invalidates_CN") is False
                assert info.get("converged_CN") == float(cn)
                if info.get("retained_from") == "previous_valid_called":
                    assert r == old[uid]
                else:
                    assert all(
                        float(z.get("best_candidate_CN", 0)) == 0 for z in info["limit_phases"]
                    )
        elif r["status"] == "confirmed_absent":
            assert float(cn) == float(r["forward_CN"]) == float(r["reverse_CN"]) == 0
            assert r["sample_contig"] and 0 <= int(r["window_start"]) < int(r["window_end"])
            assert not r["legacy_called_start"] and not r["legacy_called_end"]
            assert not limits.get(uid, {}).get("invalidates_CN")
        elif r["status"].startswith("iteration_limit_"):
            limit = limits[uid]["limit"]
            assert r["status"] == f"iteration_limit_{limit}"
            assert (
                cn == "."
                and uid in limits
                and limits[uid]["hit_limit"]
                and limits[uid].get("invalidates_CN") is True
            )
            assert all(z["rounds"] == limit for z in limits[uid]["limit_phases"])
        else:
            assert cn == "."
        if uid in old:
            previous = old[uid]
            if previous["status"] == "called":
                counts["old_called"] += 1
                counts["old_called_changed"] += r != previous
                counts["old_called_now_missing"] += r["status"] != "called"
            elif r["status"] == "called":
                counts["newly_called"] += 1
assert set(old) <= seen, "Old loci disappeared from regenerated output"
assert set(limits) <= seen
result = {"status": "validated", "old": str(a.old), "new": str(a.new), "counts": dict(counts)}
a.report.write_text(json.dumps(result, indent=2) + "\n")
