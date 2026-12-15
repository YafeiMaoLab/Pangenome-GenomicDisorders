"""Original candidate/orientation aggregation extracted from preprocessing.smk."""
import argparse
from types import SimpleNamespace
p=argparse.ArgumentParser()
p.add_argument('--base',required=True)
p.add_argument('--threads',type=int,default=30)
args=p.parse_args()
base_dir=args.base.rstrip('/')+'/'
output=SimpleNamespace(allsampos=base_dir+'01_preproc/conti_path/allsampos.tes',
                       canpos=base_dir+'01_preproc/conti_path/al.can.pos',
                       canori=base_dir+'01_preproc/conti_path/al.can.pos.ori')
import os
import glob
import re
import time
import pandas as pd
from datetime import datetime
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
start_time = time.time()
def log(message):
    elapsed = time.time() - start_time
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{now}] [{elapsed:.1f}s] {message}", flush=True)
conti_dir = os.path.join(base_dir, "01_preproc", "conti_path")
wpath_dir = os.path.join(base_dir, "01_preproc", "Wpath")
name_file = os.path.join(base_dir, "01_preproc", "cor_name.bed")
log("=" * 70)
log("START gene_inte_cor_reg_ori")
log(f"Base directory: {base_dir}")
log("=" * 70)
log("[STEP 1/5] Generating allsampos.tes")
cor_files = sorted(glob.glob(os.path.join(conti_dir, "*cor.pos")))
log(f"Found {len(cor_files)} *cor.pos files")
allsampos_count = 0
with open(output.allsampos, "w") as fout:
    for i, file in enumerate(cor_files, 1):
        with open(file) as fin:
            for line in fin:
                fields = line.strip().split()
                if len(fields) < 12:
                    continue
                if "SAM" in line:
                    continue
                info = fields[11].split("@")
                if len(info) < 2:
                    continue
                fout.write("\t".join([fields[1], fields[8], fields[9], info[0] + "_" + info[1]]) + "\n")
                allsampos_count += 1
        if i % 100 == 0 or i == len(cor_files):
            log(f"  *cor.pos: {i}/{len(cor_files)} files, {allsampos_count:,} records")
log(f"[STEP 1/5] DONE: {allsampos_count:,} records")
log("[STEP 2/5] Generating al.can.pos")
ref_files = sorted(glob.glob(os.path.join(conti_dir, "*REFcor.pos")))
log(f"Found {len(ref_files)} *REFcor.pos files")
canpos_count = 0
with open(output.canpos, "w") as fout:
    for i, file in enumerate(ref_files, 1):
        with open(file) as fin:
            for line in fin:
                if "REFSAM" in line:
                    continue
                fields = line.strip().split()
                if len(fields) < 12:
                    continue
                fout.write("\t".join([fields[1], fields[8], fields[9], fields[11]]) + "\n")
                canpos_count += 1
        if i % 100 == 0 or i == len(ref_files):
            log(f"  *REFcor.pos: {i}/{len(ref_files)} files, {canpos_count:,} records")
log(f"[STEP 2/5] DONE: {canpos_count:,} records")
log("[STEP 3/5] Reading candidate positions")
columns = ["chr", "start", "end", "sam_info"]
if os.path.getsize(output.canpos) == 0:
    open(output.canori, "w").close()
    log("No candidate positions found")
else:
    df = pd.read_csv(output.canpos, sep=r"\s+", header=None, names=columns, dtype={"chr": str, "sam_info": str})
    log(f"Loaded {len(df):,} candidate positions")
    split_df = df["sam_info"].str.split("@", expand=True)
    if split_df.shape[1] < 2:
        raise ValueError("Invalid sam_info format: expected at least two @-separated fields")
    df["B"] = split_df[0] + "_" + split_df[1]
    log(f"Reading name map: {name_file}")
    name_map = pd.read_csv(name_file, sep=r"\s+", header=None, index_col=1)[0].to_dict()
    df["A"] = df["B"].map(name_map)
    mapped_count = df["A"].notna().sum()
    unmapped_count = df["A"].isna().sum()
    log(f"Mapped records: {mapped_count:,}")
    log(f"Unmapped records: {unmapped_count:,}")
    df = df.dropna(subset=["A", "B"]).copy()
    ab_chr = df[["A", "B", "chr"]].drop_duplicates()
    log(f"Unique Wpath tasks: {len(ab_chr):,}")
    log("[STEP 4/5] Processing Wpath orientation")
    def process_row(row):
        a, b, chrom = row
        w_path = os.path.join(wpath_dir, str(a), f"{b}_{chrom}.W")
        if not os.path.isfile(w_path):
            return [], w_path, False
        records = []
        with open(w_path) as f:
            for line in f:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 7:
                    continue
                name = "@".join(fields[1:6])
                counts = Counter(re.findall(r"[<>]", fields[6]))
                records.append((name, counts[">"], counts["<"]))
        return records, w_path, True
    tasks = list(ab_chr.itertuples(index=False, name=None))
    total_tasks = len(tasks)
    completed = 0
    missing_files = 0
    orientation_records = []
    step4_start = time.time()
    log("Starting ThreadPoolExecutor with 30 workers")
    log(f"Total Wpath tasks: {total_tasks:,}")
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        futures = [pool.submit(process_row, task) for task in tasks]
        for future in as_completed(futures):
            records, w_path, exists = future.result()
            completed += 1
            if not exists:
                missing_files += 1
                if missing_files <= 10:
                    log(f"WARNING: missing Wpath: {w_path}")
            orientation_records.extend(records)
            if completed % 100 == 0 or completed == total_tasks:
                elapsed = time.time() - step4_start
                speed = completed / elapsed if elapsed > 0 else 0
                log(f"  Wpath progress: {completed:,}/{total_tasks:,} ({completed / total_tasks * 100:.1f}%), records={len(orientation_records):,}, missing={missing_files:,}, speed={speed:.2f} tasks/s")
    log("[STEP 4/5] DONE")
    log(f"Processed Wpath tasks: {completed:,}")
    log(f"Missing Wpath files: {missing_files:,}")
    log(f"Orientation records: {len(orientation_records):,}")
    log("[STEP 5/5] Calculating REV/SYN and writing al.can.pos.ori")
    if orientation_records:
        ori_df = pd.DataFrame(orientation_records, columns=["sam_info", "z", "f"])
        log(f"Created orientation DataFrame: {len(ori_df):,} records")
        ori_df = ori_df.groupby("sam_info", as_index=False)[["z", "f"]].sum()
        log(f"Unique sam_info: {len(ori_df):,}")
        ori_df["contig"] = ori_df["sam_info"].str.split("@").str[:3].str.join("@")
        contig_counts = ori_df.groupby("contig")[["z", "f"]].sum()
        rev_contig = set(contig_counts.index[contig_counts["f"] > contig_counts["z"]])
        rev_path = set(ori_df.loc[ori_df["f"] > ori_df["z"], "sam_info"])
        log(f"REV contigs: {len(rev_contig):,}")
        log(f"REV paths: {len(rev_path):,}")
        df["contig"] = df["sam_info"].str.split("@").str[:3].str.join("@")
        df["contig_rev"] = df["contig"].isin(rev_contig).map({True: "REV", False: "SYN"})
        df["path_rev"] = df["sam_info"].isin(rev_path).map({True: "REV", False: "SYN"})
        df = df.merge(ori_df[["sam_info", "z", "f"]], on="sam_info", how="left", sort=False, validate="many_to_one")
        missing = df["z"].isna().sum()
        if missing:
            log(f"WARNING: {missing:,} rows have no matching Wpath orientation record")
        df["z"] = df["z"].fillna(0).astype(int)
        df["f"] = df["f"].fillna(0).astype(int)
    else:
        df["contig"] = df["sam_info"].str.split("@").str[:3].str.join("@")
        df["contig_rev"] = "SYN"
        df["path_rev"] = "SYN"
        df["z"] = 0
        df["f"] = 0
        log("WARNING: no Wpath orientation records found")
    log(f"Contig orientation: {df['contig_rev'].value_counts().to_dict()}")
    log(f"Path orientation: {df['path_rev'].value_counts().to_dict()}")
    df = df.drop(columns=["A", "B"])
    df = df[["chr", "start", "end", "sam_info", "contig", "contig_rev", "path_rev", "z", "f"]]
    log(f"Writing output: {output.canori}")
    df.to_csv(output.canori, sep="\t", index=False, header=False)
    log(f"[STEP 5/5] DONE: {len(df):,} records")
log("=" * 70)
log("ALL TASKS COMPLETED")
log(f"Output: {output.allsampos}")
log(f"Output: {output.canpos}")
log(f"Output: {output.canori}")
log(f"Total elapsed time: {time.time() - start_time:.1f} seconds")
log("=" * 70)

