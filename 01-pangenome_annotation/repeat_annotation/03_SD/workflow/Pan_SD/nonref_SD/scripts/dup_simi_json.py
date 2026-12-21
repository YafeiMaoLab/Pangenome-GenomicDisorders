import argparse
import csv
import json
import os
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from datasketch import MinHash, MinHashLSH
from sklearn.metrics import pairwise_distances
from anchor_clusters import representatives, read_pairs


def fast_calc_diff_ratio(df, col_a='Key_A', col_b='Key_B'):
    a_coords = df[col_a].str.rsplit('@', n=2, expand=True).iloc[:, -2:].astype(float)
    b_coords = df[col_b].str.rsplit('@', n=2, expand=True).iloc[:, -2:].astype(float)
    len_a = (a_coords.iloc[:, 1] - a_coords.iloc[:, 0]).abs().values
    len_b = (b_coords.iloc[:, 1] - b_coords.iloc[:, 0]).abs().values
    max_vals = np.maximum(len_a, len_b)
    min_vals = np.minimum(len_a, len_b)
    ratio = np.divide(max_vals - min_vals, max_vals, 
                      out=np.zeros_like(max_vals), 
                      where=max_vals != 0)
    return ratio



def cluster_f(sub_dict_n):
    lsh = MinHashLSH(threshold=0.7, num_perm=128)
    minhashes = {}
    for uid, segs in sub_dict_n.items():
        m = MinHash(num_perm=128)
        for s in set(segs):
            m.update(str(s).encode('utf8')) 
        lsh.insert(uid, m)
        minhashes[uid] = m
    clusters = []
    visited = set()
    for uid in sub_dict_n.keys():
        if uid in visited: continue
        neighbors = sorted(lsh.query(minhashes[uid]))
        clusters.append(neighbors)
        visited.update(neighbors)
    return clusters


def process_chromosome(chrom_data):
    chrom, data_subset = chrom_data
    print(f"Processing {chrom}")
    
    edges = []
    sub_dicts = cluster_f(data_subset)
    
    for sub_dict in sub_dicts:
        sub_dict_n = {k: data_subset[k] for k in sub_dict}
        freq_dict = {key: Counter(segments) for key, segments in sub_dict_n.items()}
        df_freq = pd.DataFrame.from_dict(freq_dict, orient='index').fillna(0)
        dist_matrix = pairwise_distances(df_freq.values, metric='braycurtis', n_jobs=-1)
        sim_matrix = 1 - dist_matrix
        df_sim = pd.DataFrame(sim_matrix, index=df_freq.index, columns=df_freq.index)
        upper_tri = df_sim.where(np.triu(np.ones(df_sim.shape), k=1).astype(bool))
        high_sim_pairs = upper_tri.stack().reset_index()
        high_sim_pairs.columns = ['Key_A', 'Key_B', 'Similarity']
        simpairpair = high_sim_pairs[high_sim_pairs['Similarity'] > 0.95]
        if len(simpairpair) == 0:
            continue
        simpairpair['ra'] = fast_calc_diff_ratio(simpairpair)
        simpairpair = simpairpair[simpairpair['ra'] < 0.05]
        if len(simpairpair) == 0:
            continue
        edges.extend((r.Similarity, r.Key_A, r.Key_B)
                     for r in simpairpair.itertuples(index=False))
    return edges


def process_single_sample(args):
    samefile, key_list, base_dir = args
    cols = ['ctg1', 's1', 'e1', 'id', 'ctg2', 's2', 'e2', 'sample', 'pos', 'strand']
    path_file = f"{base_dir}/{samefile}/processend/{samefile}.path"
    df = pd.read_csv(path_file, sep=r'\s+', header=None, names=cols)
    key_df = pd.DataFrame([
        {
            'chrom': k.split('@')[2],
            'start': int(k.split('@')[3]),
            'end': int(k.split('@')[4]),
            'fromchr': k.split('@')[1]
        }
        for k in key_list if len(k.split('@')) >= 5
    ])
    if key_df.empty:
        return []
    results = []
    for fromchr, sub_key_df in key_df.groupby('fromchr'):
        output_file = f"{base_dir}/{samefile}/processend/{samefile}.{fromchr}.filtered.path"
        sub_key_df=sub_key_df.drop_duplicates()
        merged = df.merge(sub_key_df, left_on=['ctg1', 's1', 'e1'], 
                         right_on=['chrom', 'start', 'end'], 
                         how='inner')
        if merged.empty:
            continue
        result = merged[cols + ['fromchr']]
        result.to_csv(output_file, sep='\t', index=False, header=False)
        print(f"Processed {samefile} {fromchr}: {len(result)} rows written to {output_file}")
        results.append((samefile, fromchr, len(result)))
    return results


def main():
    parser = argparse.ArgumentParser(description='Select representative SD graph paths across samples for ITER and DUP.')
    parser.add_argument('--input_pattern', required=True, type=Path)
    parser.add_argument('--num_workers', type=int, default=25)
    args = parser.parse_args()
    root = args.input_pattern
    pairs = read_pairs(sorted(root.glob('*/processend/other.end.filt')))
    by_chrom = defaultdict(dict)
    for path in sorted(root.glob('*/processend/*.json')):
        for suffix, segments in sorted(json.loads(path.read_text()).items()):
            chrom = suffix.split('@', 1)[0]
            by_chrom[chrom][f'{path.stem}@{suffix}'] = segments

    keys = [key for group in by_chrom.values() for key in group]
    if keys and not pairs:
        raise ValueError(f'No original pairs in {root}/*/processend/other.end.filt')
    with ProcessPoolExecutor(max_workers=args.num_workers) as pool:
        batches = pool.map(process_chromosome, sorted(by_chrom.items()))
        edges = (edge for batch in batches for edge in batch)
        keep, replacements = representatives(keys, edges, pairs)
    with open('high_sim_pairs.csv', 'w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        if replacements:
            writer.writerow(['Representative', 'Redundant_Node'])
            writer.writerows(replacements)
    with open('no_sim_keys.txt', 'w') as out:
        for key in keep:
            print(key, file=out)

    by_sample = defaultdict(list)
    for key in keep:
        by_sample[key.split('@', 1)[0]].append(key)
    for path in root.glob('*/processend/*.filtered.path'):
        if path.name.startswith(path.parent.parent.name + '.'):
            path.write_text('')
    jobs = [(sample, keys, root) for sample, keys in by_sample.items()]
    with ProcessPoolExecutor(max_workers=args.num_workers) as pool:
        for _ in pool.map(process_single_sample, jobs):
            pass


if __name__ == '__main__':
    main()
