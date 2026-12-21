import pandas as pd
from collections import defaultdict
import pickle
import os
import glob
from multiprocessing import Pool, cpu_count
import argparse


def process_single_file(inputpos):
    index_file = inputpos + ".idx"
    pos_to_offsets = defaultdict(list)
    print(f"Processing {inputpos} and building a byte offset index...")
    with open(inputpos, 'r') as f:
        offset = 0
        while True:
            line = f.readline()
            if not line: break
            parts = line.split('\t', 3) 
            if len(parts) >= 3:
                current_pos = f"{parts[0]}:{parts[1]}-{parts[2]}"
                pos_to_offsets[current_pos].append(offset)
            offset = f.tell() 
    print(f"Saving index to {index_file}...")
    with open(index_file, 'wb') as idx_f:
        pickle.dump(dict(pos_to_offsets), idx_f)
    print(f"{inputpos} index saved.")
    return inputpos

path_files = glob.glob("*.path")
print(f"Found {len(path_files)} .path files: {path_files}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Build a byte offset index for path files')
    parser.add_argument('--num_workers', type=int, default=25, help='Number of worker processes')
    args = parser.parse_args()
    num_workers = args.num_workers
    print(f"Using {num_workers} parallel workers...")
    
    with Pool(processes=num_workers) as pool:
        pool.map(process_single_file, path_files)
    
    print("All file indexes saved.")
