from collections import defaultdict
import os
import glob
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import argparse

def parse_a(line):
    parts = line.strip().split()
    return parts[0] if parts else None

def parse_b(line):
    cols = line.strip().split('\t')
    if len(cols) < 12:
        return None
    return {
        'col1': cols[1],
        'col8': int(cols[8]),
        'col9': int(cols[9]),
        'last_col': cols[11]
    }

def intervals_overlap(s1, e1, s2, e2):
    return s1 < e2 and s2 < e1

def find_pairs(file_a, file_b, chromosome):
    a_ids = set()
    with open(file_a, 'r') as f:
        for line in f:
            cols = line.strip().split('\t')
            if len(cols) >= 8:
                a_ids.add(cols[3])
    data_list = []
    with open(file_b, 'r') as f:
        for line in f:
            data = parse_b(line)
            if data:
                data_list.append(data)
    b_df = pd.DataFrame(data_list)
    if b_df.empty:
        return []
    b_df_sorted = b_df.sort_values(['col1', 'col8', 'col9']).reset_index(drop=True)
    al_res = []
    for a_id in a_ids:
        b_matched = b_df[b_df['last_col'] == a_id]
        if b_matched.empty:
            continue
        all_overlaps = set()
        for _, b_row in b_matched.iterrows():
            b_chr, b_start, b_end = b_row['col1'], b_row['col8'], b_row['col9']
            same_chr = b_df_sorted[b_df_sorted['col1'] == b_chr]
            overlaps = same_chr[
                (same_chr['col8'] <= b_end) & (same_chr['col9'] >= b_start)
            ]
            all_overlaps.update(overlaps['last_col'].tolist())
        for cor_id in all_overlaps:
            al_res.append((a_id, cor_id, chromosome))
    
    return al_res

def process_all_chromosomes(path_a_dir, file_b):
    path_files = glob.glob(os.path.join(path_a_dir, "*.filtered.path"))
    all_results = []
    with ProcessPoolExecutor(max_workers=25)  as executor:
        futures = []
        for path_file in path_files:
            basename = os.path.basename(path_file)
            chromosome = basename.replace('.filtered.path', '')
            future = executor.submit(find_pairs, path_file, file_b, chromosome)
            futures.append((future, chromosome))
        for future, chromosome in futures:
            try:
                result = future.result()
                all_results.extend(result)
                print(f"Finished processing {chromosome}: found {len(result)} pairs")
            except Exception as e:
                print(f"Error processing {chromosome}: {e}")
    
    if all_results:
        result_df = pd.DataFrame(all_results, columns=['a_id', 'cor_id', 'chromosome'])
        result_df['new_column'] = result_df['cor_id'].str.split('@').str[:2].str.join('_')
        return result_df
    else:
        return pd.DataFrame(columns=['a_id', 'cor_id', 'chromosome'])

parser = argparse.ArgumentParser(description='Find chromosome pairs')
parser.add_argument('--path_a_dir', required=True, help='Directory containing file A')
parser.add_argument('--file_b', required=True, help='Path to file B')
args = parser.parse_args()



path_a_dir = args.path_a_dir
file_b = args.file_b

result_df = process_all_chromosomes(path_a_dir, file_b)
print(f"\nTotal pairs found: {len(result_df)}")
print(result_df.head())

data_list = []
for file in glob.glob(os.path.join(path_a_dir, "*.filtered.path")):
    if os.path.getsize(file) == 0:
        print(f"Skipping empty file: {file}")
        continue
    print(file)
    chromosome = os.path.basename(file).split('.')[0]
    df = pd.read_csv(file, sep='\t', header=None)
    df = df.iloc[:,:4].drop_duplicates()
    data_list.append(df)

END=pd.concat(data_list, ignore_index=True)
END_renamed = END.rename(columns={3: 'a_id'})



g = result_df.groupby('a_id', sort=False)
END_renamed['cor_id']      = END_renamed['a_id'].map(g['cor_id'].agg(list))
END_renamed['chromosome']  = END_renamed['a_id'].map(g['chromosome'].agg(list))
END_renamed['new_column']  = END_renamed['a_id'].map(g['new_column'].agg(list))


def worker_task(task_args):
    chunk, part_id = task_args
    print(f"Worker {part_id} started...")
    exploded_chunk = chunk.explode(['cor_id', 'chromosome', 'new_column'])
    for group_name, group in exploded_chunk.groupby(['chromosome', 'new_column']):
        chrom, new_col = group_name
        filename = f"./tem/{new_col}_{chrom}@part_{part_id}.csv"
        group.to_csv(
            filename, 
            index=False, 
            sep="\t", 
            header=False
        )
    print("YES!")
    return f"Done: {part_id}"



from multiprocessing import Pool
import numpy as np
import os
num_splits=100
chunks = np.array_split(END_renamed, num_splits)
task_params = [(chunks[i], i) for i in range(num_splits)]
print(f"Data split complete. Starting worker pool (CPU cores: {os.cpu_count()})...")
with Pool(processes=50) as pool:
    results = pool.map(worker_task, task_params)




import os
import shutil
from collections import defaultdict

def merge_parts(target_dir="./tem/", output_dir="./final_results/"):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    all_files = [f for f in os.listdir(target_dir) if "@part_" in f]
    groups = defaultdict(list)
    for f in all_files:
        prefix = f.split("@")[0]
        groups[prefix].append(f)
    print(f"Found {len(groups)} target files. Preparing to merge...")
    for prefix, parts in groups.items():
        output_file = os.path.join(output_dir, f"{prefix}.csv")
        parts.sort()
        with open(output_file, 'wb') as outfile:
            for part in parts:
                part_path = os.path.join(target_dir, part)
                with open(part_path, 'rb') as infile:
                    shutil.copyfileobj(infile, outfile)
        print(f"Created {output_file} by merging {len(parts)} parts")
    print("\n[✔] All files merged.")

merge_parts()



