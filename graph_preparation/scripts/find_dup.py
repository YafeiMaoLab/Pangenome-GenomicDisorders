#!/usr/bin/env python3
import os
import sys
import re
import glob
import matplotlib.pyplot as plt
from collections import Counter

MAX_GAP = 100000

if len(sys.argv) != 3:
    sys.exit(f"Usage: {sys.argv[0]} SAMPLE INPUT_DIR")

sample = sys.argv[1]
input_dir = os.path.abspath(sys.argv[2])
OUTPUT = f"{sample}.all_dup_regions.tsv"

CHROM_PATTERN = re.compile(r"(chr(?:[1-9]|1[0-9]|2[0-2]|X|Y))\.bed$", re.IGNORECASE)

def chromosome_order(chrom):
    chrom_lower = chrom.lower()
    if chrom_lower.startswith("chr") and chrom_lower[3:].isdigit():
        return (0, int(chrom_lower[3:]))
    if chrom_lower == "chrx":
        return (0, 23)
    if chrom_lower == "chry":
        return (0, 24)
    return (1, chrom_lower)

def discover_bed_files(directory):
    bed_files = {}
    for path in glob.glob(os.path.join(directory, "*.bed")):
        basename = os.path.basename(path)
        match = CHROM_PATTERN.search(basename)
        if not match:
            print(f"Skip BED with unrecognized chromosome suffix: {basename}", flush=True)
            continue
        chrom = match.group(1)
        chrom_key = chrom.lower()
        if chrom_key in bed_files:
            print(f"WARNING: multiple BED files found for {chrom}: {bed_files[chrom_key]} and {path}; using {path}", flush=True)
        bed_files[chrom_key] = path
    return {key: bed_files[key] for key in sorted(bed_files, key=lambda k: chromosome_order(k))}

def read_data(path):
    records = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            x = line.split()
            try:
                if len(x) >= 9:
                    records.append({"ref_chr": x[0], "rs": int(float(x[1])), "re": int(float(x[2])), "qchr": x[3], "qs": int(float(x[4])), "qe": int(float(x[5])), "sample": x[6], "node": x[7], "strand": x[8]})
                elif len(x) == 7:
                    records.append({"ref_chr": x[0], "rs": None, "re": None, "qchr": x[1], "qs": int(float(x[2])), "qe": int(float(x[3])), "sample": x[4], "node": x[5], "strand": x[6]})
            except ValueError:
                continue
    return records

def merge_intervals(intervals, max_gap):
    if not intervals:
        return []
    intervals = sorted(intervals, key=lambda x: (x[0], x[1], x[2]))
    merged = []
    chrom, start, end, nodes = intervals[0][0], intervals[0][1], intervals[0][2], {intervals[0][3]}
    for chrom2, start2, end2, node in intervals[1:]:
        if chrom2 == chrom and start2 - end <= max_gap:
            end = max(end, end2)
            nodes.add(node)
        else:
            merged.append((chrom, start, end, nodes))
            chrom, start, end, nodes = chrom2, start2, end2, {node}
    merged.append((chrom, start, end, nodes))
    return merged

def get_query_blocks(ref_nodes, records):
    intervals = []
    for x in records:
        if x["node"] in ref_nodes:
            intervals.append((x["qchr"], x["qs"], x["qe"], x["node"]))
    return merge_intervals(intervals, MAX_GAP)

def get_block_sample(qc, qs, qe, qnodes, records):
    samples = set()
    for x in records:
        if x["qchr"] == qc and x["node"] in qnodes and x["qe"] >= qs and x["qs"] <= qe:
            samples.add(x["sample"])
    return ",".join(sorted(samples))

def process_chr(chrom, input_file, dup_index):
    print(f"\n===== {sample} {chrom} =====", flush=True)
    if not os.path.exists(input_file) or os.path.getsize(input_file) == 0:
        print(f"Empty or missing BED: {input_file}", flush=True)
        return [], dup_index
    records = read_data(input_file)
    if not records:
        print(f"No parseable records: {input_file}", flush=True)
        return [], dup_index
    node_count = Counter(x["node"] for x in records)
    dup_nodes = {node for node, n in node_count.items() if n >= 2}
    dup_records = [x for x in records if x["node"] in dup_nodes]
    if not dup_records:
        print("No duplicated nodes", flush=True)
        return [], dup_index
    qstart = min(x["qs"] for x in dup_records)
    qend = max(x["qe"] for x in dup_records)
    print(f"Input: {input_file}", flush=True)
    print(f"Records: {len(records)}", flush=True)
    print(f"Duplicated nodes: {len(dup_nodes)}", flush=True)
    print(f"Query plot range: {qstart:,}-{qend:,} ({qend-qstart:,} bp)", flush=True)
    ref_intervals = []
    ref_seen = set()
    query_intervals = []
    for x in dup_records:
        if x["rs"] is not None:
            key = (x["ref_chr"], x["rs"], x["re"], x["node"])
            if key not in ref_seen:
                ref_intervals.append((x["ref_chr"], x["rs"], x["re"], x["node"]))
                ref_seen.add(key)
        query_intervals.append((x["qchr"], x["qs"], x["qe"], x["node"]))
    ref_blocks = merge_intervals(ref_intervals, MAX_GAP)
    query_blocks = merge_intervals(query_intervals, MAX_GAP)
    print(f"REF DUP blocks: {len(ref_blocks)}", flush=True)
    print(f"QUERY DUP blocks: {len(query_blocks)}", flush=True)
    results = []
    for rc, rs, re_, rnodes in ref_blocks:
        qblocks = get_query_blocks(rnodes, records)
        dup_id = f"{sample}_DUP{dup_index}"
        dup_index += 1
        for copy_id, (qc, qs, qe, qnodes) in enumerate(qblocks, 1):
            block_sample = get_block_sample(qc, qs, qe, qnodes, records)
            ratio = len(qnodes) / len(rnodes) if rnodes else 0
            results.append([dup_id, copy_id, block_sample, rc, rs, re_, re_ - rs, qc, qs, qe, qe - qs, len(rnodes), len(qnodes), ratio])
    # print("\nREF DUP blocks")
    # for c,start,end,nodes in ref_blocks:
    #     print(c,start,end,end-start,len(nodes))
    # print("\nQUERY DUP blocks")
    # for c,start,end,nodes in query_blocks:
    #     print(c,start,end,end-start,len(nodes))
    # plot_records=[x for x in records if x["rs"] is not None and x["qe"]>=qstart and x["qs"]<=qend]
    # plot_records.sort(key=lambda x:(x["rs"],x["re"]))
    # node_id={}
    # node_order=[]
    # for x in plot_records:
    #     if x["node"] not in node_id:
    #         node_id[x["node"]]=len(node_order)+1
    #         node_order.append(x["node"])
    # normal_x=[]
    # normal_y=[]
    # dup_x=[]
    # dup_y=[]
    # for x in plot_records:
    #     q=(x["qs"]+x["qe"])/2
    #     y=node_id[x["node"]]
    #     if x["node"] in dup_nodes:
    #         dup_x.append(q)
    #         dup_y.append(y)
    #     else:
    #         normal_x.append(q)
    #         normal_y.append(y)
    # fig,ax=plt.subplots(figsize=(16,8))
    # ax.scatter(normal_x,normal_y,s=1,label="Single",rasterized=True)
    # ax.scatter(dup_x,dup_y,s=2,label="Duplicated",rasterized=True)
    # block_y=-0.04*len(node_order)
    # for c,start,end,nodes in query_blocks:
    #     if end<qstart or start>qend:
    #         continue
    #     ax.plot([max(start,qstart),min(end,qend)],[block_y,block_y],linewidth=5,color="#F28E2B")
    # ax.axhline(0,linewidth=0.8)
    # ax.set_xlim(qstart,qend)
    # ax.set_xlabel("Query position")
    # ax.set_ylabel("REF node order")
    # ax.set_title(f"{sample} {chrom}  DUP range: {qstart:,}-{qend:,}  gap <= {MAX_GAP:,} bp")
    # ax.legend()
    # plt.tight_layout()
    # plt.show()
    # plt.close(fig)
    return results, dup_index

if not os.path.isdir(input_dir):
    sys.exit(f"ERROR: input directory does not exist: {input_dir}")

bed_files = discover_bed_files(input_dir)
if not bed_files:
    sys.exit(f"ERROR: no recognizable chromosome BED files found in {input_dir}")

print(f"Sample: {sample}", flush=True)
print(f"Input directory: {input_dir}", flush=True)
print(f"Discovered BED files: {len(bed_files)}", flush=True)
for path in bed_files.values():
    print(f"  {os.path.basename(path)}", flush=True)

all_results = []
dup_index = 1
for chrom_key, input_file in bed_files.items():
    basename = os.path.basename(input_file)
    match = CHROM_PATTERN.search(basename)
    chrom = match.group(1) if match else chrom_key
    results, dup_index = process_chr(chrom, input_file, dup_index)
    all_results.extend(results)

output_file = os.path.join(input_dir, OUTPUT)
with open(output_file, "w") as f:
    f.write("dup_id\tcopy_id\tsample\tref_chr\tref_start\tref_end\tref_len\tquery_chr\tquery_start\tquery_end\tquery_len\tref_node_n\tquery_node_n\tnode_ratio\n")
    for x in all_results:
        row = x[:-1] + [f"{x[-1]:.4f}"]
        f.write("\t".join(map(str, row)) + "\n")

print(f"\nTotal DUP regions: {dup_index-1}")
print(f"Total REF-query pairs: {len(all_results)}")
print(f"Output: {output_file}")
