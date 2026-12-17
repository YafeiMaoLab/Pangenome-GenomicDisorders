"""Append recounted TR intervals and reference placements to retained CN matrices."""
import argparse
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

from tr_overlap_filter import KINDS, records
from anchor_union_region import ANCHOR_FIELDS

PROJECTION_FIELDS = ("ref_mapping", "ref_region", "projected_bp", "anchor_distance")
FIELDS = ("TR_sample", "TR_region", "representative_region", *PROJECTION_FIELDS)


def region(hit):
    chrom, start, end = hit
    return f"{chrom}:{start}-{end}"



def reference_coordinates(value):
    """Expose all reference placements without spanning gaps or dropping ties."""
    fields = ("ref_chrom", "ref_start", "ref_end")
    if value == ".":
        return dict.fromkeys(fields, ".")
    placements = []
    for part in value.split(";"):
        chrom, interval = part.rsplit(":", 1)
        start, end = interval.split("-", 1)
        if not chrom or not 0 <= int(start) < int(end):
            raise ValueError(f"Invalid reference placement: {part}")
        placements.append((chrom, start, end))
    return dict(zip(fields, (";".join(values) for values in zip(*placements))))


def choose(row, ref, hits, preferred):
    if row["TR_type"] == "REF":
        return ref if ref in hits else None
    eligible = [s for s in hits if s != ref and float(row[s]) >= 2]
    if preferred in eligible:
        return preferred
    return min(eligible, key=lambda s: (hits[s][1] - hits[s][2], s), default=None)


def positions(row, ref, hits, preferred, aliases=None, contigs=None):
    sample = choose(row, ref, hits, preferred)
    result = dict.fromkeys(FIELDS, ".")
    if sample:
        chrom, start, end = hits[sample]
        if contigs:
            chrom = contigs[sample].get(chrom, chrom)
        representative = (chrom, start, end)
        label = aliases.get(sample, sample) if aliases else sample
        result.update(TR_sample=sample, TR_region=region(hits[sample]),
                      representative_region=f"{label}|{region(representative)}")
    if ref in hits:
        result.update(ref_mapping="MATCH", ref_region=region(hits[ref]))
    elif not sample:
        result["ref_mapping"] = "UNMAPPED"
    result.update(reference_coordinates(result["ref_region"]))
    return result


def build(args):
    sys.path.insert(0, str(args.te_scripts))
    from reference_positions import annotate
    from export_annotations import public_row

    work = args.work
    args.output.mkdir(parents=True, exist_ok=True)
    panel = list(records(args.panel))
    ref, = [p["sample"] for p in panel if p["role"] == "reference"]
    aliases = {}
    for p in json.loads(args.graph.read_text())["sample_beds"]:
        key = p.get("sample_key", p["sample"])
        if aliases.setdefault(key, p["sample"]) != p["sample"]:
            raise ValueError(f"Conflicting graph paths for {key}")
    contigs = {}
    for item in panel:
        names = {}
        with open(item["fasta"] + ".fai") as stream:
            for line in stream:
                name = line.split("\t")[0]
                short = name.rsplit("#", 1)[-1]
                if names.setdefault(short, name) != name:
                    raise ValueError(f"Ambiguous contig {short} in {item['sample']}")
        contigs[item["sample"]] = names
    matrices = {}
    pending = {}
    for kind in KINDS:
        path = work / "retained" / f"{kind}.CN.tsv.gz"
        with gzip.open(path, "rt") as f:
            header = next(csv.reader(f, delimiter="\t"))
        rows = {r["TR_id"]: r for r in records(path)}
        matrices[kind] = (header, rows)
        preferred = {}
        if kind == "Other":
            for path in args.members:
                for member in records(path):
                    u = member["locus_id"]
                    if u not in rows or member["canonical_motif"] != rows[u]["motif"]:
                        continue
                    score = member.get("trf_score") or "."
                    key = (-float(score) if score != "." else 0, member["sample"])
                    preferred[u] = min(preferred.get(u, key), key)
        hits = defaultdict(dict)
        for entry in records(work / kind / "samples.tsv"):
            sample = entry["sample"]
            for call in records(work / kind / entry["calls"]):
                u = call["TR_id"]
                if u not in rows or call["status"] != "called":
                    continue
                cn = rows[u][sample]
                if cn == "." or float(cn) <= 0 or (sample != ref and float(cn) < 2):
                    continue
                if sample != ref and rows[u]["TR_type"] == "REF":
                    continue
                chrom = call["contig"].rsplit("#", 1)[-1]
                start, end = int(call["match_start"]), int(call["match_end"])
                if not 0 <= start < end or float(cn) != float(call["CN"]):
                    raise ValueError(f"Inconsistent interval for {u} in {sample}")
                hits[u][sample] = chrom, start, end
        for u, row in rows.items():
            seed = preferred[u][1] if u in preferred else row["anchor_source_sample"]
            row.update(positions(row, ref, hits[u], seed, aliases, contigs))
            if row["TR_sample"] == ".":
                raise ValueError(f"No matched interval for retained TR {u}")
            if row["ref_mapping"] == ".":
                sample = row["TR_sample"]
                contig, start, end = hits[u][sample]
            else:
                continue
            placement = dict(annotation_type="SAMPLE", source_sample=aliases[sample],
                             contig=contig, start=start, end=end)
            pending[u] = (row, placement)
    if pending:
        annotate({u: [p] for u, (_, p) in pending.items()}, aliases[ref], args.graph)
        for row, placement in pending.values():
            projected = public_row(placement)
            for field in PROJECTION_FIELDS:
                row[field] = projected[field]
    header = matrices[KINDS[0]][0]
    rows = {}
    for kind, (fields, loci) in matrices.items():
        if fields != header or rows.keys() & loci.keys():
            raise ValueError(f"Inconsistent header or duplicate TR ID in {kind}")
        rows.update(loci)
    # Keep a single reference-region field; seed/provenance columns stay in work/.
    index = header.index("source_end") + 1
    samples = header[index:]
    if set(samples) != {p["sample"] for p in panel}:
        raise ValueError("Matrix and panel samples differ")
    omitted = {"TR_source", "INS_ids", "motif_source_samples", "anchor_source_sample",
               "source_start", "source_end", "ref_chrom", "ref_start", "ref_end"}
    metadata = [field for field in header[:index] if field not in omitted]
    metadata.insert(metadata.index("TR_type") + 1, "ref_region")
    output_fields = metadata + [field for field in FIELDS
                                if field not in {"ref_region", "TR_sample", "TR_region"}] + samples
    for row in rows.values():
        reference_coordinates(row["ref_region"])  # Validate all reference segments.
        for field in omitted:
            row.pop(field, None)
    order = sorted(rows, key=lambda u: reference_key(rows[u]))
    groups, overlap_counts = export_samples(args.output, work, rows, order, panel, aliases,
                                            args.overlap_fraction)
    output_fields.extend(["overlap_flag", "overlap_group"])
    for uid, row in rows.items():
        row["overlap_flag"] = f"{int(bool(groups.get(uid)))};{overlap_counts.get(uid, 0)}/{len(panel)}"
        row["overlap_group"] = ";".join(sorted(groups.get(uid, ()))) or "."
    unified_ids(args.output, work, output_fields, [rows[u] for u in order])


def unified_ids(output, work, fields, rows):
    """Export one public ID namespace and retain original IDs in work/."""
    original_ids = [row["TR_id"] for row in rows]
    if len(set(original_ids)) != len(original_ids):
        raise ValueError("Duplicate original TR IDs")
    mapping = {uid: f"TR{i:06d}" for i, uid in enumerate(original_ids, 1)}
    with (work / "TR_ID_mapping.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["TR_id", "original_TR_id"])
        writer.writerows((mapping[uid], uid) for uid in original_ids)
    for path, public in [(work / "all_TR.original_ID.CN.tsv.gz", False),
                         (output / "all_TR.CN.tsv.gz", True)]:
        with gzip.open(path, "wt", compresslevel=1) as stream:
            writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in rows:
                record = {field: row[field] for field in fields}
                if public:
                    record["TR_id"] = mapping[row["TR_id"]]
                writer.writerow(record)
    by_id = {row["TR_id"]: row for row in rows}
    for path in sorted((output / "sample_annotations").glob("*.bed")):
        beds = list(records_bed(path))
        with path.open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            for bed in beds:
                uid = bed[-1]
                bed[6] = by_id[uid]["TR_type"]
                bed[-1] = mapping[uid]
                writer.writerow(bed)
    path = work / "all_TR.anchors.tsv.gz"
    with gzip.open(path, "rt") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        anchor_fields, anchors = reader.fieldnames, list(reader)
    if "original_TR_id" not in anchor_fields:
        anchor_fields.append("original_TR_id")
    with gzip.open(path, "wt", compresslevel=1) as stream:
        writer = csv.DictWriter(stream, anchor_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in anchors:
            uid = row["TR_id"]
            row["original_TR_id"] = uid
            row["TR_type"] = by_id[uid]["TR_type"]
            row["TR_id"] = mapping[uid]
            writer.writerow(row)


def reference_key(row):
    first = row["ref_region"].split(";")[0]
    if first == ".":
        return (True, "", 0, row["TR_id"])
    chrom, interval = first.rsplit(":", 1)
    return (False, chrom, int(interval.split("-")[0]), row["TR_id"])


def sample_record(row, sample, call, contigs):
    uid, cn = row["TR_id"], row[sample]
    status = call.get("status", "no_record")
    contig = call.get("contig") or "."
    contig = contigs.get(contig, contig)
    start = end = "."
    bed = None
    if cn == ".":
        if status in ("called", "confirmed_absent"):
            status = "filtered"
    else:
        value = float(cn)
        if float(call["CN"]) != value:
            raise ValueError(f"CN mismatch for {uid} in {sample}")
        if value > 0:
            start, end = int(call["match_start"]), int(call["match_end"])
            if status != "called" or contig == "." or not 0 <= start < end:
                raise ValueError(f"Invalid match for {uid} in {sample}")
            if value >= 2:
                bed = (contig, start, end, row["motif"], end - start, cn, row["TR_type"], uid)
    anchor = (uid, sample, row["TR_type"], cn, status, contig, start, end,
              call.get("window_start") or ".", call.get("window_end") or ".",
              *(call.get(k) or "." for k in ANCHOR_FIELDS),
              row["ref_mapping"], row["ref_region"], row["anchor_distance"])
    return anchor, bed



def overlap_groups(beds, sample, min_fraction=0.5):
    """Connected components exceeding the configured shorter-interval fraction."""
    if not 0 <= min_fraction <= 1:
        raise ValueError("Overlap fraction must be between 0 and 1")
    ordered = sorted(beds)
    if len({bed[-1] for bed in ordered}) != len(ordered):
        raise ValueError("Expected one matched interval per sample and TR_id")
    parent = list(range(len(ordered)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    active = []
    for i, bed in enumerate(ordered):
        chrom, start, end = bed[:3]
        if not 0 <= start < end:
            raise ValueError(f"Invalid sample TR interval: {chrom}:{start}-{end}")
        active = [j for j in active if ordered[j][0] == chrom and ordered[j][2] > start]
        for j in active:
            other = ordered[j]
            overlap = min(end, other[2]) - start
            if overlap > min_fraction * min(end - start, other[2] - other[1]):
                a, b = find(i), find(j)
                parent[max(a, b)] = min(a, b)
        active.append(i)
    components = defaultdict(list)
    for i, bed in enumerate(ordered):
        components[find(i)].append(bed[-1])
    result = {}
    serial = 0
    for members in components.values():
        if len(members) > 1:
            serial += 1
            group = f"{sample}::OG{serial:06d}"
            result.update((uid, group) for uid in members)
    return result


def merge_overlap_groups(groups):
    """Group TR IDs connected by overlap in any sample, including transitive links."""
    parent = {uid: uid for uid in groups}
    def find(uid):
        while parent[uid] != uid:
            parent[uid] = parent[parent[uid]]
            uid = parent[uid]
        return uid
    first = {}
    for uid, labels in groups.items():
        for label in labels:
            other = first.setdefault(label, uid)
            a, b = find(uid), find(other)
            parent[max(a, b)] = min(a, b)
    components = defaultdict(list)
    for uid in parent:
        components[find(uid)].append(uid)
    result = {}
    for serial, members in enumerate(sorted(components.values(), key=lambda xs: min(xs)), 1):
        group = f"OG{serial:06d}"
        result.update((uid, {group}) for uid in members)
    return result


def relabel_overlap_outputs(output, work, groups):
    """Keep sample-local overlap flags while using the unified TR-ID group IDs."""
    merged = merge_overlap_groups(groups)
    path = work / "all_TR.anchors.tsv.gz"
    with gzip.open(path, "rt") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields, rows = reader.fieldnames, list(reader)
    for row in rows:
        if row["overlap_group"] != ".":
            row["overlap_group"] = next(iter(merged[row["TR_id"]]))
    with gzip.open(path, "wt", compresslevel=1) as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for path in sorted((output / "sample_annotations").glob("*.bed")):
        beds = list(records_bed(path))
        with path.open("w") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            for bed in beds:
                if bed[-2] != ".":
                    bed[-2] = next(iter(merged[bed[-1]]))
                writer.writerow(bed)
    return merged


def records_bed(path):
    with path.open() as stream:
        yield from csv.reader(stream, delimiter="\t")


def export_samples(output, work, rows, order, panel, aliases, overlap_fraction=0.5):
    directory = output / "sample_annotations"
    directory.mkdir(exist_ok=True)
    paths = {kind: {t["sample"]: work / kind / t["calls"]
                    for t in records(work / kind / "samples.tsv")} for kind in KINDS}
    used = set()
    all_groups = defaultdict(set)
    overlap_counts = defaultdict(int)
    group_serial = 0
    with gzip.open(work / "all_TR.anchors.tsv.gz", "wt", compresslevel=1) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["TR_id", "sample", "TR_type", "CN", "status", "contig", "match_start",
                         "match_end", "window_start", "window_end", *ANCHOR_FIELDS,
                         "ref_mapping", "ref_region", "anchor_distance", "overlap_group"])
        for item in panel:
            sample = item["sample"]
            label = aliases.get(sample, sample)
            if label in used or Path(label).name != label or label in ("", ".", ".."):
                raise ValueError(f"Invalid or duplicate sample filename: {label}")
            used.add(label)
            contigs = {}
            with open(item["fasta"] + ".fai") as index:
                for line in index:
                    name = line.split("\t")[0]
                    short = name.rsplit("#", 1)[-1]
                    if contigs.setdefault(short, name) != name:
                        raise ValueError(f"Ambiguous contig {short} in {sample}")
            calls = {}
            for kind in KINDS:
                for call in records(paths[kind][sample]):
                    uid = call["TR_id"]
                    if uid in rows:
                        calls[uid] = call
            beds = []
            anchors = []
            for uid in order:
                anchor, bed = sample_record(rows[uid], sample, calls.get(uid, {}), contigs)
                anchors.append(anchor)
                if bed:
                    beds.append(bed)
            groups = overlap_groups(beds, label, overlap_fraction)
            global_ids = {}
            for group in sorted(set(groups.values())):
                group_serial += 1
                global_ids[group] = f"OG{group_serial:06d}"
            groups = {uid: global_ids[group] for uid, group in groups.items()}
            for uid, group in groups.items():
                all_groups[uid].add(group)
                overlap_counts[uid] += 1
            writer.writerows((*anchor, groups.get(anchor[0], ".")) for anchor in anchors)
            with (directory / f"{label}.bed").open("w") as stream_bed:
                csv.writer(stream_bed, delimiter="\t", lineterminator="\n").writerows(
                    (*bed[:-1], groups.get(bed[-1], "."), bed[-1]) for bed in sorted(beds))
    return relabel_overlap_outputs(output, work, all_groups), overlap_counts


if __name__ == "__main__":
    csv.field_size_limit(sys.maxsize)
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("output", "work", "panel", "graph", "te-scripts"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--overlap-fraction", type=float, default=0.5)
    parser.add_argument("--members", nargs="+", type=Path, required=True)
    build(parser.parse_args())
