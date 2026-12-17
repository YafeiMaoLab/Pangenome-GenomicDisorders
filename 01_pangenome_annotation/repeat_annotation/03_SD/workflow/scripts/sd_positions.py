"""Export SD anchor mappings without changing calls or AF."""
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

from sd_status_classifier import coordinate, normalize
from tasks import roots
from finalize import LABELS
from pipeline import parse_anchor

TE = Path(__file__).resolve().parents[3] / "01_TE/scripts"
sys.path.insert(0, str(TE))
from reference_positions import Placement, scan

DOT = (".", ".", ".", ".")


def table(path):
    with open(path, newline="") as f:
        yield from csv.DictReader(f)


def pairs(root):
    return {(r["A"], r["B"]): r for r in table(root / "matrix/SD.with_AF.matrix")}


def mapping_files(run, sample):
    for branch, directory in roots({"datasets": {"sd": {"run": run}}}, "sd", sample):
        for name in ("AL_sim.txt", "AL_sim_delnosam.txt", "processnosam.txt"):
            path = directory / name
            if path.is_file():
                yield branch, path
                if name == "AL_sim.txt":
                    break


def endpoint(v):
    chrom, sim, start, end = v
    if chrom == "nosam" or (start == "-1" and end == "-1"):
        return (".", ".", ".", "0")
    return chrom, coordinate(start), coordinate(end), sim


def anchor_mappings(run, sample, wanted):
    evidence = defaultdict(set)
    for branch, path in mapping_files(run, sample):
        with path.open() as f:
            for v in csv.reader(f, delimiter="\t"):
                if not v or v[:2] == ["B", "A"]:
                    continue
                if len(v) != 10:
                    raise ValueError(f"Invalid mapping in {path}: {v}")
                # AL_sim orders the IDs B,A but the coordinate groups A,B.
                b, a = v[:2]
                key = tuple(sorted((a, b)))
                if key not in wanted:
                    continue
                x, y = endpoint(v[2:6]), endpoint(v[6:])
                if a > b:
                    x, y = y, x
                evidence[key].add((branch, x, y))
    return evidence


def missing_rows(run, sample, missing):
    """Keep paired mapping scores together when alignment evidence is missing."""
    if not missing:
        return
    mappings = anchor_mappings(run, sample, missing)
    for a, b in sorted(missing):
        scores = {(x[3], y[3]) for _, x, y in mappings.get((a, b), ())}
        for pa, pb in sorted(scores or {(".", ".")}):
            yield {"A": a, "B": b, "A_sim": pa, "B_sim": pb}


def sample_table(root, run, sample, output):
    directory = root / "final_results" / "samples"
    status = {(r["A"], r["B"]): LABELS[r["status"]] for r in table(root / "samples" / sample / "completed.csv")}
    evidence = anchor_mappings(run, sample, status)
    with gzip.open(output, "wt") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write("A B sample status source A_chr A_start A_end A_sim B_chr B_start B_end B_sim".split())
        with (directory / f"{sample}_SD.init").open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                k = tuple(sorted((row["A"], row["B"])))
                if row["identity"] == ".":  # Matrix placeholder, no alignment
                    continue
                n = normalize(row)
                write([*k, sample, status.get(k, "."), "SD" if k in status else "SD_EXTRA", *n["a"], n["pa"], *n["b"], n["pb"]])
        for k, call in status.items():
            for branch, x, y in sorted(evidence.get(k) or [("NO_RECORD", DOT, DOT)]):
                write([*k, sample, call, branch, *x, *y])


def project(items, manifest, reference):
    beds = defaultdict(dict)
    for entry in json.loads(Path(manifest).read_text())["sample_beds"]:
        beds[entry["chrom"]][entry["sample"]] = entry["bed"]
    if not beds:
        raise ValueError("No sample_beds for SD projection")
    for chrom, paths in beds.items():
        signs = {}
        with open(paths[reference]) as f:
            for line in f:
                v = line.rstrip().split("\t")
                if len(v) >= 9 and v[8] in (">", "<"):
                    if signs.setdefault(v[7], v[8]) != v[8]:
                        signs[v[7]] = None
        for sample, queries in items.items():
            scan(paths[sample], queries, signs)


def locations(item, gaps):
    # Keep query bounds with each collinear chain to distinguish gaps from breaks.
    groups = defaultdict(list)
    for x, y, chrom, a, b, sign in sorted(item.segments):
        groups[chrom, sign].append((x, y, a, b))
    chains = []
    for (chrom, sign), pieces in sorted(groups.items()):
        last = None
        for x, y, a, b in pieces:
            if last:
                gap = a - last[3] if sign == "+" else last[2] - b
                if 0 <= gap < 50 and 0 <= x - last[1] < 50:
                    chain[1] = y
                    chain[2] = min(chain[2], a)
                    chain[3] = max(chain[3], b)
                    chain[4] += y - x
                    last = x, y, a, b
                    continue
            chain = [x, y, a, b, y-x, chrom, sign]
            chains.append(chain)
            last = x, y, a, b
    cursor = item.start
    for x, y, a, b, bp, chrom, sign in sorted(chains):
        if cursor < x:
            yield from breakpoint_rows(gaps[cursor, x])
        yield x, y, "PROJECTED_BLOCK", chrom, a, b, sign, bp, ".", "."
        cursor = max(cursor, y)
    if cursor < item.end:
        yield from breakpoint_rows(gaps[cursor, item.end])


def breakpoint_rows(gap):
    start, end = gap.start, gap.end
    _, _, kind, *cols = gap.fields()
    for chrom, a, b, sign, _, side, dist in zip(*(col.split(";") for col in cols)):
        yield start, end, kind, chrom, a, b, sign, 0, side, dist


def reference_table(root, manifest, ref, output, aliases=None, *, coords):
    pairs_by_id = pairs(root)
    entries = json.loads(Path(manifest).read_text())["sample_beds"]
    names = {e["sample_key"]: e["sample"] for e in entries}
    native = next(k for k, v in names.items() if v == ref)
    queries = defaultdict(lambda: defaultdict(list))
    anchors = {}
    for pair, row in pairs_by_id.items():
        if row[ref] == "present":
            continue
        for anchor in pair:
            if anchor in anchors:
                continue
            key, chrom, start, end = parse_anchor(anchor, native)
            sample = names[(aliases or {}).get(key, key)]
            item = Placement(start, end)
            anchors[anchor] = sample, chrom, item
            if sample != ref:
                queries[sample][chrom].append(item)
    if queries:
        project(queries, manifest, ref)
    # Rescan uncovered ends: the nearest node may lie outside the original anchor.
    pending = defaultdict(lambda: defaultdict(list))
    gaps = defaultdict(dict)
    for anchor, (sample, chrom, item) in anchors.items():
        if sample == ref:
            continue
        if not item.segments:
            gaps[anchor][item.start, item.end] = item
            continue
        cursor = item.start
        for x, y, *_ in sorted(item.segments) + [(item.end, item.end)]:
            if x > cursor:
                gap = Placement(cursor, x)
                gaps[anchor][cursor, x] = gap
                pending[sample][chrom].append(gap)
            cursor = max(cursor, y)
    if pending:
        project(pending, manifest, ref)
    passed = defaultdict(list)
    for r in table(coords):
        for side in ("A", "B"):
            passed[r["A"], r["B"], side].append(
                (r[side+"_chr"], int(r[side+"_start"]), int(r[side+"_end"])))
    def joined(values):
        return ";".join(map(str, values)) or "."

    def region(chrom, start, end):
        return f"{chrom.split('#')[-1]}:{start}-{end}"

    def covered(intervals):
        total = cursor = 0
        for start, end in sorted(intervals):
            total += max(0, end - max(start, cursor))
            cursor = max(cursor, end)
        return total

    with gzip.open(output, "wt") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write("A B side reference reference_status AF ref_mapping ref_region projected_bp anchor_distance".split())
        for pair, r in pairs_by_id.items():
            for side in ("A", "B"):
                prefix = [*pair, side, ref, r[ref], r["AF"]]
                if r[ref] == "present":
                    blocks = list(dict.fromkeys(passed[pair[0], pair[1], side]))
                    if not blocks:
                        raise ValueError(f"No reference PASS coordinates for {pair}")
                    intervals = defaultdict(list)
                    for chrom, start, end in blocks:
                        intervals[chrom].append((start, end))
                    write([*prefix, "ORIGINAL", joined(region(*b) for b in blocks),
                           sum(map(covered, intervals.values())), "."])
                    continue

                sample, chrom, item = anchors[r[side]]
                if sample == ref:
                    a, b = item.start, item.end
                    write([*prefix, "ORIGINAL", region(chrom, a, b), b-a, "."])
                    continue

                positions = list(locations(item, gaps[r[side]]))
                projected = [p for p in positions if p[2] == "PROJECTED_BLOCK"]
                nearest = [p for p in positions if p[2].startswith("NEAREST_ANCHOR")]
                bp = covered((x, y) for x, y, *_ in item.segments)
                mapping = ("FULL" if bp == item.end - item.start else "PARTIAL") if projected else (
                    "NEAREST" if nearest else "UNMAPPED")
                placed = projected + nearest
                signs = {"left": "-", "right": "+", "both": "±"}
                distances = ["."] * len(projected) + [signs[p[8]] + str(p[9]) for p in nearest]
                write([*prefix, mapping, joined(region(*p[3:6]) for p in placed),
                       bp, joined(distances) if nearest else "."])
