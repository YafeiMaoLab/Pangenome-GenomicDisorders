#!/usr/bin/env python3
"""
Filter flanking MSAs (removing reference gaps and TE/TR masked positions),
concatenate flanking alignments, polarize SNVs against chimpanzee, and perform
Euclidean average-linkage hierarchical clustering (SI 2.5.2; Supp. Fig. 13).
"""

import os
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import average, to_tree
from scipy.spatial.distance import pdist

# ---- Inputs ----
MSA_DIR = "results/2-evolutionary_analysis/1-msa"
REF_DIR = "results/2-evolutionary_analysis/0-sequences/references"
SEGMENTS = ["flank1", "flank2"]
OUTGROUP_PREFIX = "outgroup.chimpanzee"

# ---- Outputs ----
OUTDIR = "results/2-evolutionary_analysis/2-snv_clustering"
OUT_SNV_MATRIX = os.path.join(OUTDIR, "APOBEC3_flanks.SNV_matrix.tsv")
OUT_TREE_NWK = os.path.join(OUTDIR, "APOBEC3_flanks.hclust.nwk")


def read_fasta(path: str) -> dict:
    """Read FASTA into an ordered {record_id: sequence} dict."""
    records = {}
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks)
    return records


def write_fasta(records: dict, path: str):
    """Write {record_id: sequence} dict as FASTA."""
    with open(path, "w") as f:
        for rec_id, seq in records.items():
            f.write(f">{rec_id}\n{seq}\n")


def filter_msa(msa: dict, ref_id: str, masked_ref_seq: str) -> dict:
    """Drop reference gap columns, TE/TR masked bases (N/n), and edge gaps."""
    ref_seq = msa[ref_id]
    nongap_idx = [i for i, b in enumerate(ref_seq) if b != "-"]
    keep_idx = [nongap_idx[pos] for pos, b in enumerate(masked_ref_seq) if b not in {"N", "n"}]

    filtered = {k: "".join(seq[i] for i in keep_idx) for k, seq in msa.items()}

    # Trim edge columns containing gaps in any sequence
    seqs = list(filtered.values())
    length = len(seqs[0])
    start = 0
    while start < length and any(s[start] == "-" for s in seqs):
        start += 1
    end = length - 1
    while end >= 0 and any(s[end] == "-" for s in seqs):
        end -= 1
    if start > end:
        raise ValueError("No ungapped columns remaining after filtering.")

    return {k: seq[start:end + 1] for k, seq in filtered.items()}


def to_newick(node, labels, parent_dist=0.0):
    """Serialize a SciPy ClusterNode tree to Newick format."""
    if node.is_leaf():
        return f"{labels[node.id]}:{parent_dist - node.dist:.6f}"
    left = to_newick(node.get_left(), labels, node.dist)
    right = to_newick(node.get_right(), labels, node.dist)
    if parent_dist == 0.0:
        return f"({left},{right});"
    return f"({left},{right}):{parent_dist - node.dist:.6f}"


def main():
    os.makedirs(OUTDIR, exist_ok=True)

    # 1. Filter each flanking MSA and concatenate per haplotype
    concat_seqs = {}
    for seg in SEGMENTS:
        msa = read_fasta(os.path.join(MSA_DIR, f"APOBEC3.{seg}.MSA.fasta"))
        masked_ref = next(iter(read_fasta(os.path.join(REF_DIR, f"T2T-CHM13.{seg}.hardmasked.fasta")).values()))
        ref_id = f"REF.T2T-CHM13.{seg}"

        filt = filter_msa(msa, ref_id, masked_ref)
        write_fasta(filt, os.path.join(OUTDIR, f"APOBEC3.{seg}.MSA.filtered.fasta"))

        for rec_id, seq in filt.items():
            sample_key = rec_id.removesuffix(f".{seg}")
            concat_seqs[sample_key] = concat_seqs.get(sample_key, "") + seq.upper()

    # 2. Polarize biallelic non-gap sites against chimpanzee (0 = ancestral, 1 = derived)
    if OUTGROUP_PREFIX not in concat_seqs:
        raise ValueError(f"Outgroup '{OUTGROUP_PREFIX}' not found in alignments.")
    outgroup_seq = concat_seqs[OUTGROUP_PREFIX]

    matrix = {}
    for sample_id, seq in concat_seqs.items():
        if sample_id == OUTGROUP_PREFIX:
            continue
        row = []
        for anc, base in zip(outgroup_seq, seq):
            if anc == "-" or base == "-":
                row.append(-1)
            else:
                row.append(0 if base == anc else 1)
        matrix[sample_id] = row

    df = pd.DataFrame.from_dict(matrix, orient="index")
    df = df.loc[:, ~(df == -1).any()]
    # Keep polymorphic SNV columns
    df = df.loc[:, df.nunique() > 1]
    df.columns = [f"pos{i + 1}" for i in range(df.shape[1])]
    df.to_csv(OUT_SNV_MATRIX, sep="\t")

    # 3. Euclidean average-linkage hierarchical clustering
    dist_vec = pdist(df.to_numpy(dtype=float), metric="euclidean")
    linkage = average(dist_vec)
    tree = to_tree(linkage)
    with open(OUT_TREE_NWK, "w") as f:
        f.write(to_newick(tree, df.index.tolist()) + "\n")

    print(f"Done. {df.shape[0]} haplotypes x {df.shape[1]} SNVs -> {OUT_SNV_MATRIX}, {OUT_TREE_NWK}")


if __name__ == "__main__":
    main()
