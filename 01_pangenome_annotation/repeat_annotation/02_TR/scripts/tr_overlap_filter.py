"""Select longer TRs across all discovery classes after quality filtering."""
import argparse
import csv
import gzip
import math
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import median

KINDS = ("REF", "Other", "INS")


def records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")


def overlapping(hits):
    active = {}
    for uid in sorted(hits, key=hits.get):
        chrom, start, end = hits[uid]
        active = {v: p for v, p in active.items() if p[0] == chrom and p[2] > start}
        for v, p in active.items():
            yield tuple(sorted((uid, v))), min(end, p[2]) - start
        active[uid] = hits[uid]


def collect(raw, work):
    sources, valid, absent, manifests, counts = {}, {}, {}, {}, {}
    for kind in KINDS:
        manifests[kind] = {r["sample"]: r["calls"] for r in records(work / kind / "samples.tsv")}
        names = sorted(manifests[kind])
        if names != sorted(manifests[KINDS[0]]):
            raise ValueError("Inconsistent sample panels")
        for row in records(raw / f"{kind}.CN.tsv.gz"):
            uid = row["TR_id"]
            # A non-TR (CN <2 throughout) cannot suppress a retained TR.
            if not has_repeat(row[n] for n in names):
                continue
            if uid in sources:
                raise ValueError(f"Duplicate TR ID {uid}")
            sources[uid] = kind
            valid[uid] = absent[uid] = 0
            counts[uid] = {}
            for i, n in enumerate(names):
                if row[n] != ".":
                    value = float(row[n])
                    if not math.isfinite(value) or value < 0:
                        raise ValueError(f"Invalid CN for {uid} in {n}")
                    counts[uid][i] = value
                    masks = valid if value > 0 else absent
                    masks[uid] |= 1 << i
    for i, name in enumerate(names):
        hits = {}
        for kind in KINDS:
            for r in records(work / kind / manifests[kind][name]):
                u = r["TR_id"]
                if not valid.get(u, 0) & (1 << i) or sources[u] != kind:
                    continue
                if "." in (r["contig"], r["match_start"], r["match_end"]):
                    continue
                hits[u] = (r["contig"].rsplit("#", 1)[-1], int(r["match_start"]), int(r["match_end"]))
        present_ids = {u for u, mask in valid.items() if mask & (1 << i)}
        absent_ids = {u for u, mask in absent.items() if mask & (1 << i)}
        yield name, hits, present_ids, absent_ids, {u: values[i] for u, values in counts.items() if i in values}


def cn_order(values_a, values_b):
    """Compare sample ranks; ties in either profile are neutral, not reversals."""
    common = sorted(values_a.keys() & values_b.keys())
    pairs = [(values_a[i], values_b[i]) for i in common]
    if not pairs:
        return False, 0, 0, 0
    flat_a = len({a for a, b in pairs}) == 1
    flat_b = len({b for a, b in pairs}) == 1
    if flat_a != flat_b:
        return False, len(common), 0, 0
    reversals = concordant = 0
    for i, (a, b) in enumerate(pairs):
        for c, d in pairs[i + 1:]:
            product = (a - c) * (b - d)
            reversals += product < 0
            concordant += product > 0
    consistent = reversals == 0 and (concordant > 0 or (flat_a and flat_b))
    return consistent, len(common), reversals, concordant


@dataclass
class Pair:
    minimum_sample: str
    minimum_bp: int
    overlaps: int = 0
    passing: int = 0
    shared: int = 0
    discordant: int = 0
    cn_consistent: bool = True
    cn_samples: int = 0
    cn_order_reversals: int = 0
    cn_order_concordant: int = 0

    def exclusion(self):
        if not self.cn_consistent:
            return "cn_order_mismatch"
        if self.overlaps < self.shared:
            return "not_unanimous"
        if self.passing < self.shared:
            return "overlap_below_threshold"
        return None


def resolve(samples, min_fraction=0.5):
    if not 0 <= min_fraction <= 1:
        raise ValueError("Overlap fraction must be between 0 and 1")
    valid = defaultdict(int)
    absent = defaultdict(int)
    lengths = defaultdict(list)
    pairs = {}
    cn_profiles = defaultdict(dict)
    for i, sample in enumerate(samples):
        name, hits, called, negatives = sample[:4]
        # Four-field callers predate CN-profile comparisons.
        counts = sample[4] if len(sample) == 5 else {**dict.fromkeys(called, 1), **dict.fromkeys(negatives, 0)}
        for uid, value in counts.items():
            if not math.isfinite(float(value)) or float(value) < 0:
                raise ValueError(f"Invalid CN for {uid} in {name}")
            cn_profiles[uid][i] = float(value)
        for u in negatives:
            absent[u] |= 1 << i
        for u in called:
            valid[u] |= 1 << i
        for u, (_, start, end) in hits.items():
            lengths[u].append(end - start)
        for pair, bp in overlapping(hits):
            entry = pairs.setdefault(pair, Pair(name, bp))
            entry.overlaps += 1
            shorter = min(hits[u][2] - hits[u][1] for u in pair)
            if bp > min_fraction * shorter:
                entry.passing += 1
            if bp < entry.minimum_bp:
                entry.minimum_sample, entry.minimum_bp = name, bp
    spans = {u: median(values) for u, values in lengths.items()}
    conflicts = defaultdict(set)
    for (a, b), entry in pairs.items():
        entry.shared = (valid[a] & valid[b]).bit_count()
        entry.discordant = ((valid[a] & absent[b]) | (valid[b] & absent[a])).bit_count()
        entry.cn_consistent, entry.cn_samples, entry.cn_order_reversals, entry.cn_order_concordant = cn_order(cn_profiles[a], cn_profiles[b])
        # Require spatial overlap and consistent sample ranks, not a CN>=2 presence cutoff.
        if entry.shared and not entry.exclusion():
            conflicts[a].add(b)
            conflicts[b].add(a)
    removed = {}
    for winner in sorted(conflicts, key=lambda u: (-spans[u], u)):
        if winner not in removed:
            for loser in conflicts[winner]:
                removed.setdefault(loser, winner)
    return removed, spans, pairs


def has_repeat(values):
    return any(v != "." and float(v) >= 2 for v in values)


def export(raw, out, kind, removed, spans, pairs):
    work = raw.parent
    ids = set()
    retained = set()
    samples = {r["sample"] for r in records(work / kind / "samples.tsv")}
    for suffix in ("CN", "anchors"):
        file = f"{kind}.{suffix}.tsv.gz"
        destination = work / "retained" if suffix == "CN" else out
        destination.mkdir(parents=True, exist_ok=True)
        with gzip.open(raw / file, "rt") as src, gzip.open(destination / file, "wt", compresslevel=1) as dst:
            header = next(src)
            dst.write(header)
            if suffix == "CN":
                fields = header.rstrip().split("\t")
                indices = [fields.index(n) for n in samples]
            for line in src:
                uid = line.split("\t", 1)[0]
                if suffix == "CN":
                    ids.add(uid)
                    if uid not in removed:
                        row = line.rstrip().split("\t")
                        if has_repeat(row[i] for i in indices):
                            retained.add(uid)
                if uid in retained:
                    dst.write(line)
    with gzip.open(out / f"{kind}.dedup.tsv.gz", "wt") as f, open(out / f"{kind}.removed.tsv", "w") as g:
        audit = csv.writer(f, delimiter="\t", lineterminator="\n")
        log = csv.writer(g, delimiter="\t", lineterminator="\n")
        audit.writerow("TR_A TR_B median_bp_A median_bp_B comparable_samples overlap_samples min_overlap_sample min_overlap_bp decision removed_TR kept_TR passing_samples discordant_samples cn_compared_samples cn_order_reversals cn_order_concordant".split())
        log.writerow(["frame", "removed_TR", "kept_TR", "overlap_bp"])
        for (a, b), entry in sorted(pairs.items()):
            if a not in ids and b not in ids:
                continue
            loser = a if removed.get(a) == b else b if removed.get(b) == a else None
            decision = "remove" if loser else (entry.exclusion() or "already_removed")
            audit.writerow([a, b, spans[a], spans[b], entry.shared, entry.overlaps,
                            entry.minimum_sample, entry.minimum_bp, decision,
                            loser or ".", removed.get(loser, "."), entry.passing, entry.discordant, entry.cn_samples,
                            entry.cn_order_reversals, entry.cn_order_concordant])
            if loser in ids:
                log.writerow([entry.minimum_sample, loser, removed[loser], entry.minimum_bp])


if __name__ == "__main__":
    csv.field_size_limit(sys.maxsize)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--overlap-fraction", type=float, default=0.5)
    parser.add_argument("--skip", action="store_true")
    args = parser.parse_args()
    work = args.work
    raw = work / "before_dedup"
    result = resolve([] if args.skip else collect(raw, work), args.overlap_fraction)
    for kind in KINDS:
        export(raw, args.output, kind, *result)
