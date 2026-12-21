import argparse
import csv
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

B = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(B))
from ins_region_masks import sample_overlap
from iteration_limit_policy import iteration_limit_info, limit_status

p = argparse.ArgumentParser()
for k in ["input", "old", "output", "kind", "sample"]:
    p.add_argument("--" + k, required=True)
p.add_argument("--preserve-old-called", action="store_true")
a = p.parse_args()
source = Path(a.input)
out = Path(a.output)
if source.resolve() == out.resolve():
    raise ValueError("Use a distinct output path; original result is preserved")
out.parent.mkdir(parents=True, exist_ok=True)
audits = json.load(source.with_suffix(".iterations.json").open())
newaudit = {}
counts = Counter()
oldrows = {r["locus_id"]: r for r in csv.DictReader(open(a.old), delimiter="\t")}


def reusable(r):
    if r.get("status") != "called":
        return False
    try:
        if float(r["CN"]) <= 0:
            return False
        lo = int(r.get("legacy_called_start", r.get("sample_start", ""))) - 1
        hi = int(r.get("legacy_called_end", r.get("sample_end", "")))
    except (ValueError, TypeError):
        return False
    return lo >= 0 and hi > lo and not sample_overlap(a.sample, r["sample_contig"], lo, hi)


with source.open() as h, out.open("w") as oh:
    reader = csv.DictReader(h, delimiter="\t")
    w = csv.DictWriter(oh, fieldnames=reader.fieldnames, delimiter="\t")
    w.writeheader()
    for r in reader:
        uid = r["locus_id"]
        original = (r["status"], r["CN"])
        counts["rows"] += 1
        if uid in audits:

            def value(s):
                try:
                    return float(s)
                except (ValueError, TypeError):
                    return 0.0

            options = [r.get("forward_CN", "0"), r.get("reverse_CN", "0")]
            best = max(options, key=value)
            stable = r.get("raw_CN", best)
            info = iteration_limit_info(audits[uid], stable)
            newaudit[uid] = info
            if r["status"].startswith("iteration_limit_"):
                matched = value(stable) > 0
                accept = False
                if matched:
                    lo, hi = int(r["window_start"]), int(r["window_end"])
                    cs, ce = int(r["legacy_called_start"]), int(r["legacy_called_end"])
                    accept = cs <= hi and ce > lo
                    r["status"] = (
                        "called"
                        if accept
                        else (
                            "outside_initial_window_review"
                            if a.kind == "INS"
                            else "match_outside_window"
                        )
                    )
                    masked = sample_overlap(a.sample, r["sample_contig"], max(0, cs - 1), ce)
                    if masked:
                        r["status"] = "masked_target_match_" + masked
                        accept = False
                else:
                    r["status"] = "no_call_legacy"
                if info["invalidates_CN"] and not r["status"].startswith("masked_"):
                    r["status"] = limit_status(info)
                    accept = False
                r["CN"] = stable if accept else "."
            if (r["status"], r["CN"]) != original:
                counts[original[0] + " -> " + r["status"]] += 1
        previous = oldrows.get(uid, {})
        if (
            a.preserve_old_called
            and r["status"] != "called"
            and not r["status"].startswith("masked_")
            and reusable(previous)
        ):
            r = previous.copy()
            counts["restored_previous_valid_called"] += 1
            if uid in newaudit:
                newaudit[uid]["retained_from"] = "previous_valid_called"
                newaudit[uid]["invalidates_CN"] = False
                newaudit[uid]["converged_CN"] = float(r["CN"])
        counts["status:" + r["status"]] += 1
        w.writerow(r)
out.with_suffix(".iterations.json").write_text(json.dumps(newaudit))
if a.kind == "INS":
    import shutil

    for suffix in [".paths.jsonl"]:
        original = source.with_suffix(suffix)
        if original.exists():
            shutil.copyfile(original, out.with_suffix(suffix))
    summary_path = source.with_suffix(".summary.json")
    if summary_path.exists():
        summary = json.load(summary_path.open())
        summary["status_counts"] = {
            k[7:]: v for k, v in counts.items() if k.startswith("status:")
        }
        summary["iteration_policy"] = "converged_CN_preserved_for_unmatched_phases_v1"
        out.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2))
subprocess.run(
    [
        sys.executable,
        str(B / "cn_recount/validate_calls.py"),
        "--old",
        a.old,
        "--new",
        str(out),
        "--iterations",
        str(out.with_suffix(".iterations.json")),
        "--report",
        str(out.with_suffix(".validation.json")),
    ],
    check=True,
)
out.with_suffix(".repair.json").write_text(
    json.dumps(dict(status="validated", source=str(source), counts=dict(counts)), indent=2)
)
print(json.dumps(dict(counts), indent=2))
