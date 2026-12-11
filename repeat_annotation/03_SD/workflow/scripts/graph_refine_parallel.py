"""Reconstruct graph windows for either legacy similarity refinement round."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
from pathlib import Path
import pickle
import re

from Bio.Seq import Seq
import lmdb
import msgpack
import numpy as np
import pandas as pd


def initialize(database, node_starts, start_nodes, windows, span_limit):
    global db, ref_starts, ref_nodes, sample_windows, max_span
    db = lmdb.open(str(database), readonly=True, lock=False, readahead=True)
    ref_starts = node_starts
    ref_nodes = start_nodes
    sample_windows = windows
    max_span = span_limit


def reconstruct_file(path):
    walks = {}
    with path.open() as stream:
        for line in stream:
            _, sample, hap, contig, start, end, walk = line.rstrip("\n").split("\t")
            windows = sample_windows.get(f"{sample}_{hap}")
            if windows:
                walks["@".join((sample, hap, contig, start, end))] = (walk, windows)

    results = {}
    with db.begin() as txn:
        for name, (walk, windows) in walks.items():
            nodes = re.findall(r"\d+", walk)
            shared = set(nodes).intersection(ref_starts)
            positions = np.sort(np.fromiter((ref_starts[node] for node in shared), dtype=int))
            anchors = {}
            for window in windows:
                chrom, interval = window.split(":")
                start, end = map(int, interval.split("-"))
                left, right = np.searchsorted(positions, (start, end))
                if left == 0 or right == 0 or left == len(positions) or right == len(positions):
                    continue
                first, last = positions[left - 1], positions[right]
                if last - first <= 1000000:
                    anchors[f"{chrom}_{start}_{end}"] = (ref_nodes[first], ref_nodes[last])
            if not anchors:
                continue

            node_index = {node: idx for idx, node in enumerate(nodes)}
            orientations = re.findall(r"[<>]", walk)
            # Overlapping windows reuse the decoded nodes on this walk.
            bases = {}
            windows_out = {}
            for window, (first, last) in anchors.items():
                left, right = sorted((node_index[first], node_index[last]))
                segments = []
                coordinates = []
                shared_bases = 0
                for index in range(left, right + 1):
                    node = nodes[index]
                    if node not in bases:
                        seq = msgpack.unpackb(txn.get(node.encode()))
                        bases[node] = "NA" if seq is None else seq
                    seq = bases[node]
                    segments.append(str(Seq(seq).reverse_complement()) if orientations[index] == "<" else seq)
                    if node in ref_starts:
                        start = ref_starts[node]
                        coordinates.append((start, start + len(seq) - 1))
                        shared_bases += len(seq)
                if not coordinates:
                    continue
                ref_start = min(start for start, _ in coordinates)
                ref_end = max(end for _, end in coordinates)
                if ref_end - ref_start > max_span:
                    continue
                sequence = "".join(segments)
                query_length = len(sequence)
                ref_length = ref_end - ref_start + 1
                windows_out[window] = [
                    ref_start, ref_end, ref_length - shared_bases,
                    query_length - shared_bases, query_length, sequence,
                ]
            results[name] = windows_out
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preproc", type=Path, required=True)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--round", type=int, choices=(1, 2), required=True)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    regions = pd.read_csv("refine.in" if args.round == 1 else "other.reg", sep="\t")
    regions["sam"] = regions["sam"].replace("GRCh38", "GRCh38_0")
    windows = regions.groupby("sam")["win"].apply(list).to_dict()
    ref = pd.read_csv(args.preproc / "spli_reg" / f"{args.chrom}.posCHM.txt",
                      sep="\t", header=None, dtype={3: str})
    node_starts = dict(zip(ref[3], ref[1]))
    start_nodes = dict(zip(ref[1], ref[3]))
    names = pd.read_csv(args.preproc / "cor_name.bed", header=None, sep="\t")
    paths = [args.preproc / "Wpath" / sample / f"{graph}_{args.chrom}.W"
             for sample, graph in zip(names[0], names[1])]
    batch_size, remainder = divmod(len(paths), 20)
    with ProcessPoolExecutor(
        max_workers=args.threads, mp_context=multiprocessing.get_context("fork"),
        initializer=initialize,
        initargs=(args.preproc / "seg_db", node_starts, start_nodes, windows,
                  100000 if args.round == 1 else 500000),
    ) as pool:
        for batch in range(20):
            output = Path(f"{batch}.res{args.round}.pkl")
            if output.exists():
                continue
            start = batch * batch_size + min(batch, remainder)
            end = start + batch_size + (batch < remainder)
            results = {}
            for sample_result in pool.map(reconstruct_file, paths[start:end]):
                results.update(sample_result)
            temp = output.with_suffix(".pkl.tmp")
            with temp.open("wb") as stream:
                pickle.dump(results, stream)
            os.replace(temp, output)
            print(f"Wrote {output} ({len(results)} walks)", flush=True)


if __name__ == "__main__":
    main()
