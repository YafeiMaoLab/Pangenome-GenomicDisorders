#!/usr/bin/env python3
import argparse
import csv
import gzip
import hashlib
import json
import multiprocessing as mp
import re
import sys
from collections import Counter, deque
from decimal import Decimal, ROUND_CEILING
from pathlib import Path

import edlib
import pysam

RC = str.maketrans("ACGTRYMKBDHVN", "TGCAYRKMVHDBN")
RECORDS = {}
CONFIG = None


def trim(ref, alt):
    offset = 0
    while offset < min(len(ref), len(alt)) and ref[offset] == alt[offset]:
        offset += 1
    ref, alt = ref[offset:], alt[offset:]
    right = 0
    while right < min(len(ref), len(alt)) and ref[-right - 1] == alt[-right - 1]:
        right += 1
    if right:
        ref, alt = ref[:-right], alt[:-right]
    return offset, ref, alt


def sequence_score(a, b):
    if a == b:
        return 1.0
    total = len(a) + len(b)
    allowed = (Decimal(1) - CONFIG.pctseq) * total
    limit = int(allowed.to_integral_value(rounding=ROUND_CEILING)) - 1
    if abs(len(a) - len(b)) > limit:
        return None
    _, ca, cb = trim(a, b)
    if not ca or not cb:
        distance = max(len(ca), len(cb))
    else:
        distance = edlib.align(ca, cb, mode="NW", task="distance", k=limit)["editDistance"]
    if distance < 0 or distance > limit:
        return None
    return 1 - distance / total


def size_pass(a, b):
    large = max(a, b)
    return large == 0 or Decimal(min(a, b)) > CONFIG.pctsize * large


def side_match(a, b, allow_rc=False):
    if max(len(a), len(b)) <= CONFIG.small_side_tolerance:
        return {"score": None, "size": None, "orientation": "SHORT_SIDE_TOLERATED"}
    if not size_pass(len(a), len(b)):
        return None
    scores = []
    forward = sequence_score(a, b)
    if forward is not None:
        scores.append((forward, "FORWARD"))
    if allow_rc:
        reverse = sequence_score(a, b.translate(RC)[::-1])
        if reverse is not None:
            scores.append((reverse, "REVERSE_COMPLEMENT"))
    if not scores:
        return None
    score, orientation = max(scores, key=lambda x: (x[0], x[1] == "FORWARD"))
    return {"score": score, "size": min(len(a), len(b)) / max(len(a), len(b)),
            "orientation": orientation}


def distance_radius(size):
    fraction = Decimal(str(getattr(CONFIG, "distance_fraction", 0)))
    return max(CONFIG.refdist, int(fraction * size))


def pair_distance_radius(a, b):
    return distance_radius(min(a["size"], b["size"]))


def reference_end(allele):
    return allele["start"] + len(allele["r"])


def reference_interval_distance(a, b):
    return max(0, max(a["start"], b["start"]) - min(reference_end(a), reference_end(b)))


def position_pass(a, b):
    if a.get("chrom") is not None and b.get("chrom") is not None and a["chrom"] != b["chrom"]:
        return False
    return reference_interval_distance(a, b) <= pair_distance_radius(a, b)


class IntervalCandidateIndex:
    def __init__(self, items):
        import bisect
        self.bisect = bisect
        self.rows = sorted(items, key=lambda p:(p[1]["start"], reference_end(p[1])))
        self.starts = [a["start"] for _, a in self.rows]
        self.prefix_ends = []
        end = -1
        for _, a in self.rows:
            end = max(end, reference_end(a))
            self.prefix_ends.append(end)

    def query(self, allele):
        radius = distance_radius(allele["size"])
        left_edge = allele["start"] - radius
        right_edge = reference_end(allele) + radius
        left = self.bisect.bisect_left(self.prefix_ends, left_edge)
        right = self.bisect.bisect_right(self.starts, right_edge)
        return [payload for payload, a in self.rows[left:right]
                if reference_end(a) >= left_edge]


def compare(a, b):
    if not position_pass(a, b):
        return None
    if not size_pass(a["size"], b["size"]):
        return None
    if max(a["size"], b["size"]) <= CONFIG.small_side_tolerance:
        if (a["r"], a["a"]) != (b["r"], b["a"]):
            return None
        return {"ref_score": 1.0, "alt_score": 1.0, "score": 1.0,
                "size": min(a["size"], b["size"]) / max(a["size"], b["size"]),
                "orientation": "EXACT_SHORT_CHANGE"}
    ref = side_match(a["r"], b["r"])
    if ref is None:
        return None
    alt = side_match(a["a"], b["a"], allow_rc=not CONFIG.no_rc)
    if alt is None:
        return None
    informative = [s["score"] for s in (ref, alt) if s["score"] is not None]
    return {"ref_score": ref["score"], "alt_score": alt["score"],
            "score": min(informative),
            "size": min(a["size"], b["size"]) / max(a["size"], b["size"]),
            "orientation": alt["orientation"]}


def cluster_chromosome(chrom):
    records = sorted(RECORDS[chrom], key=lambda v: (v["start"], -v["ac"], -v["size"], v["index"]))
    queue = deque()
    search_radius = max((distance_radius(v["size"]) for v in records), default=CONFIG.refdist)
    clusters = []
    for variant in records:
        queue = deque(c for c in queue
                      if reference_end(c["representative"]) + search_radius >= variant["start"])
        candidates = []
        for cluster in queue:
            if cluster["carriers"] & variant["carriers"]:
                continue
            rep = cluster["representative"]
            metrics = compare(rep, variant)
            if metrics is not None:
                rank = (metrics["score"], metrics["size"], -abs(rep["start"] - variant["start"]),
                        rep["ac"], -rep["index"])
                candidates.append((rank, cluster, metrics))
        if candidates:
            _, cluster, metrics = max(candidates, key=lambda entry: entry[0])
            cluster["members"].append((variant["index"], metrics))
            cluster["carriers"] |= variant["carriers"]
            cluster["called"] |= variant["called"]
        else:
            cluster = {"representative": variant, "carriers": variant["carriers"],
                       "called": variant["called"], "members": [(variant["index"], None)]}
            queue.append(cluster)
            clusters.append(cluster)
    return clusters


def main():
    global CONFIG
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", required=True, type=Path)
    parser.add_argument("-r", "--reference", required=True, type=Path)
    parser.add_argument("-o", "--out", required=True, type=Path)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--refdist", type=int, default=1000)
    parser.add_argument("--distance-fraction", type=Decimal, default=Decimal("0.1"),
                        help="Pair distance=max(refdist, fraction*shorter core size); 0 restores fixed distance")
    parser.add_argument("--pctsize", type=Decimal, default=Decimal("0.5"))
    parser.add_argument("--pctseq", type=Decimal, default=Decimal("0.75"))
    parser.add_argument("--small-side-tolerance", type=int, default=50)
    parser.add_argument("--min-af", type=Decimal, default=Decimal("0.05"))
    parser.add_argument("--no-rc", action="store_true")
    parser.add_argument("--threads", type=int, default=1)
    CONFIG = parser.parse_args()
    args = CONFIG
    if not args.distance_fraction.is_finite() or args.distance_fraction < 0:
        parser.error("distance-fraction must be finite and nonnegative")
    if args.refdist < 0 or args.small_side_tolerance < 0 or args.threads < 1:
        parser.error("Nonnegative distance/tolerance and positive threads required")
    if not 0 <= args.pctseq < 1 or not 0 <= args.pctsize < 1 or not 0 <= args.min_af <= 1:
        parser.error("Invalid similarity or frequency threshold")
    if args.threads > 1 and "fork" not in mp.get_all_start_methods():
        parser.error("Parallel processing requires Linux/fork; otherwise use --threads 1")
    args.input = args.input.expanduser().resolve(strict=True)
    args.reference = args.reference.expanduser().resolve(strict=True)
    if not Path(str(args.reference) + ".fai").is_file():
        parser.error("An existing reference .fai is required")
    args.out = args.out.expanduser().resolve()
    if args.out.exists() and any(args.out.iterdir()):
        parser.error("Output must be a new or empty directory")
    args.out.mkdir(parents=True, exist_ok=True)
    provenance = {"reference_distance_rule": "core REF interval gap; empty REF is a point; radius=max(refdist,fraction*shorter core size)", "within_cluster_sample_policy": "disjoint carrying haplotypes across all member records", "argv": sys.argv, "parameters": {k: str(v) for k, v in vars(args).items()},
                  "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  "input_size": args.input.stat().st_size, "input_mtime_ns": args.input.stat().st_mtime_ns,
                  "reference_size": args.reference.stat().st_size,
                  "reference_mtime_ns": args.reference.stat().st_mtime_ns,
                  "pysam_version": pysam.__version__}
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    stats = Counter()
    by_index = {}
    with pysam.VariantFile(str(args.input)) as source, pysam.FastaFile(str(args.reference)) as fasta, gzip.open(
        args.out / "input_records.tsv.gz", "wt"
    ) as meta:
        samples = list(source.header.samples)
        if not samples:
            raise ValueError("Input has no samples")
        if len(samples) != len(set(samples)):
            raise ValueError("Duplicated sample columns")
        contigs = list(zip(fasta.references, fasta.lengths))
        writer = csv.writer(meta, delimiter="\t")
        writer.writerow(["uid", "input_row", "original_id", "chrom", "original_pos", "change_start_0based",
                         "ref_core_len", "alt_core_len", "AC", "AN", "status", "original_INFO"])
        for index, rec in enumerate(source, 1):
            stats["input_records"] += 1
            if len(rec.alts or ()) != 1 or not all(re.fullmatch("[ACGTRYMKBDHVNacgtrymkbdhvn]+", seq)
                                                  for seq in (rec.ref, rec.alts[0])):
                raise ValueError(f"Unsupported allele at input row {index}; require biallelic explicit DNA")
            carriers = called = 0
            for sid, name in enumerate(samples):
                gt = rec.samples[name].get("GT")
                if gt not in ((0,), (1,), (None,)):
                    raise ValueError(f"Expected haploid GT 0, 1 or .: row {index}, sample {name}, {gt}")
                if gt != (None,):
                    called |= 1 << sid
                if gt == (1,):
                    carriers |= 1 << sid
            ref, alt = rec.ref.upper(), rec.alts[0].upper()
            offset, core_ref, core_alt = trim(ref, alt)
            status = "retained" if carriers and ref != alt else "AC_zero" if not carriers else "REF_equals_ALT"
            uid = f"{args.cohort}_{index:09d}"
            writer.writerow([uid, index, rec.id or ".", rec.chrom, rec.pos, rec.start + offset,
                             len(core_ref), len(core_alt), carriers.bit_count(), called.bit_count(),
                             status, str(rec).rstrip("\n").split("\t")[7]])
            stats[status] += 1
            if status != "retained":
                continue
            if fasta.fetch(rec.chrom, rec.start, rec.start + len(ref)).upper() != ref:
                raise ValueError(f"REF does not match reference: input row {index} {rec.chrom}:{rec.pos}")
            variant = {"index": index, "uid": uid, "chrom": rec.chrom, "pos": rec.pos,
                       "original_id": rec.id or ".", "ref": ref, "alt": alt,
                       "start": rec.start + offset, "r": core_ref, "a": core_alt,
                       "size": max(len(core_ref), len(core_alt)), "carriers": carriers,
                       "called": called, "ac": carriers.bit_count()}
            by_index[index] = variant
            RECORDS.setdefault(rec.chrom, []).append(variant)
    stats.setdefault("input_records", 0)
    stats.setdefault("retained", 0)
    chrom_rank = {chrom: idx for idx, (chrom, _) in enumerate(contigs)}
    tasks = sorted(RECORDS, key=lambda chrom: -len(RECORDS[chrom]))
    clusters = []
    if args.threads == 1 or not tasks:
        for chrom in tasks:
            clusters.extend(cluster_chromosome(chrom))
    else:
        with mp.get_context("fork").Pool(min(args.threads, len(tasks))) as pool:
            for result in pool.imap_unordered(cluster_chromosome, tasks):
                clusters.extend(result)
    clusters.sort(key=lambda c: (chrom_rank[c["representative"]["chrom"]],
                                 c["representative"]["pos"], c["representative"]["index"]))
    header = pysam.VariantHeader()
    for chrom, length in contigs:
        header.contigs.add(chrom, length=length)
    for name in samples:
        header.add_sample(name)
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Carrier of one or more cluster members; not exact representative genotyping">')
    for name, number, typ, description in [
        ("AC", "A", "Integer", "Distinct ALT carrier haplotypes"),
        ("AN", "1", "Integer", "Haplotypes with a called GT in at least one member"),
        ("AF", "A", "Float", "AC/AN among called haplotypes"),
        ("AF_TOTAL", "1", "Float", "AC divided by all cohort sample columns; detected carrier proportion"),
        ("NSAMPLES", "1", "Integer", "Cohort sample columns"),
        ("NMEMBERS", "1", "Integer", "Original input records in cluster"),
    ]:
        header.add_line(f'##INFO=<ID={name},Number={number},Type={typ},Description="{description}">')
    seen = set()
    with pysam.VariantFile(str(args.out / "merged.vcf.gz"), "wz", header=header) as out, pysam.VariantFile(
        str(args.out / "merged.frequency_pass.vcf.gz"), "wz", header=header
    ) as filtered, gzip.open(args.out / "members.tsv.gz", "wt") as member_file, (args.out / "clusters.tsv").open("w") as cluster_file:
        members = csv.writer(member_file, delimiter="\t")
        members.writerow(["cluster_id", "representative_uid", "member_uid", "original_id", "role",
                          "normalized_start_distance", "ref_core_score", "alt_core_score", "ranking_score",
                          "core_size_ratio", "ALT_orientation"])
        table = csv.writer(cluster_file, delimiter="\t")
        table.writerow(["cluster_id", "representative_uid", "chrom", "pos", "members", "AC", "AN", "AF_CALLED", "AF_TOTAL", "passes_frequency"])
        for idx, cluster in enumerate(clusters, 1):
            rep = cluster["representative"]
            cid = f"{args.cohort}_cluster_{idx:09d}"
            union_carriers = union_called = 0
            for index, metrics in cluster["members"]:
                if index in seen:
                    raise ValueError("Input assigned more than once")
                seen.add(index)
                variant = by_index[index]
                if union_carriers & variant["carriers"]:
                    raise ValueError("Cluster contains distinct input records carried by the same haplotype")
                union_carriers |= variant["carriers"]
                union_called |= variant["called"]
                fields = [".", ".", ".", ".", "SELF"] if metrics is None else [
                    metrics["ref_score"] if metrics["ref_score"] is not None else ".",
                    metrics["alt_score"] if metrics["alt_score"] is not None else ".",
                    metrics["score"], metrics["size"], metrics["orientation"]]
                members.writerow([cid, rep["uid"], variant["uid"], variant["original_id"],
                                  "representative" if metrics is None else "member",
                                  variant["start"] - rep["start"]] + fields)
            if (union_carriers, union_called) != (cluster["carriers"], cluster["called"]):
                raise ValueError("Carrier/called union QC failed")
            ac, an = union_carriers.bit_count(), union_called.bit_count()
            af_total = Decimal(ac) / len(samples)
            passes = af_total >= args.min_af
            record = out.new_record(contig=rep["chrom"], start=rep["pos"] - 1,
                                    alleles=(rep["ref"], rep["alt"]), id=cid)
            for sid, name in enumerate(samples):
                flag = 1 << sid
                record.samples[name]["GT"] = (1,) if union_carriers & flag else (0,) if union_called & flag else (None,)
            actual_ac = sum(record.samples[name]["GT"] == (1,) for name in samples)
            actual_an = sum(record.samples[name]["GT"] != (None,) for name in samples)
            if (actual_ac, actual_an) != (ac, an):
                raise ValueError("Output GT count QC failed")
            for key, value in {"AC": (ac,), "AN": an, "AF": (ac / an,), "AF_TOTAL": float(af_total),
                               "NSAMPLES": len(samples), "NMEMBERS": len(cluster["members"])}.items():
                record.info[key] = value
            out.write(record)
            if passes:
                filtered.write(record)
            table.writerow([cid, rep["uid"], rep["chrom"], rep["pos"], len(cluster["members"]),
                            ac, an, ac / an, str(af_total), int(passes)])
            stats["frequency_pass_clusters"] += passes
            stats["singleton_clusters"] += len(cluster["members"]) == 1
    if seen != by_index.keys():
        raise ValueError("Not all retained inputs assigned")
    stats["one_variant_per_haplotype_per_cluster"] = True
    stats["samples"] = len(samples)
    stats["output_clusters"] = len(clusters)
    stats["collapsed_records"] = len(by_index) - len(clusters)
    (args.out / "summary.json").write_text(json.dumps(dict(stats), indent=2) + "\n")
    (args.out / "COMPLETE").write_text("Merge and internal count checks completed.\n")


if __name__ == "__main__":
    main()
