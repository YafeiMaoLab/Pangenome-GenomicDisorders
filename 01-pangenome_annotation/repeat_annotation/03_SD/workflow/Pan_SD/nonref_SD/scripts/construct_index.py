import pandas as pd
from collections import defaultdict
import pickle
import os
import glob
from multiprocessing import Pool, cpu_count
import argparse


def process_single_file(inputpos):
    """处理单个文件，建立字节索引"""
    index_file = inputpos + ".idx"  # 索引文件名
    pos_to_offsets = defaultdict(list)
    print(f"正在处理 {inputpos}，建立字节索引...")
    with open(inputpos, 'r') as f:
        # 没有 header，所以直接从位置 0 开始
        offset = 0
        while True:
            line = f.readline()
            if not line: break
            parts = line.split('\t', 3) 
            if len(parts) >= 3:
                current_pos = f"{parts[0]}:{parts[1]}-{parts[2]}"
                pos_to_offsets[current_pos].append(offset)
            offset = f.tell() 
            # print(offset) # 建议大数据量时关掉 print，否则会拖慢速度
    # 将索引字典保存为文件
    print(f"正在将索引保存至 {index_file}...")
    with open(index_file, 'wb') as idx_f:
        pickle.dump(dict(pos_to_offsets), idx_f) # 转回普通 dict 减小体积
    print(f"{inputpos} 索引保存完成。")
    return inputpos

# 获取当前文件夹下所有 *.path 文件
path_files = glob.glob("*.path")
print(f"找到 {len(path_files)} 个 .path 文件: {path_files}")

if __name__ == "__main__":
    # 使用多进程并行处理
    parser = argparse.ArgumentParser(description='为path文件建立字节索引')
    parser.add_argument('--num_workers', type=int, default=25, help='并行处理的进程数')
    args = parser.parse_args()
    num_workers = args.num_workers
    print(f"使用 {num_workers} 个进程并行处理...")
    
    with Pool(processes=num_workers) as pool:
        pool.map(process_single_file, path_files)
    
    print("所有文件索引保存完成。")
