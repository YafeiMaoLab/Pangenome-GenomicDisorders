from collections import defaultdict
import os
import glob
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import argparse

def parse_a(line):
    """解析A文件行，返回ID"""
    parts = line.strip().split()
    return parts[0] if parts else None

def parse_b(line):
    """解析B文件行，返回各列数据"""
    cols = line.strip().split('\t')
    if len(cols) < 12:
        return None
    return {
        'col1': cols[1],      # 第1列
        'col8': int(cols[8]), # 第8列 (0-indexed: 7)
        'col9': int(cols[9]), # 第9列 (0-indexed: 8)
        'last_col': cols[11]   # 第12列 (最后一列)
    }

def intervals_overlap(s1, e1, s2, e2):
    """判断两个区间是否相交"""
    return s1 < e2 and s2 < e1

def find_pairs(file_a, file_b, chromosome):
    """处理单个染色体的配对查找"""
    # 读取A文件（提取第4列和第8列，去重）
    a_ids = set()
    with open(file_a, 'r') as f:
        for line in f:
            cols = line.strip().split('\t')
            if len(cols) >= 8:
                a_ids.add(cols[3])  # 第4列 (0-indexed: 3)
    # 读取B文件
    data_list = []
    with open(file_b, 'r') as f:
        for line in f:
            data = parse_b(line)
            if data:
                data_list.append(data)
    b_df = pd.DataFrame(data_list)
    if b_df.empty:
        return []
    # 为b_df创建区间索引，按col1分组后按col8, col9排序
    b_df_sorted = b_df.sort_values(['col1', 'col8', 'col9']).reset_index(drop=True)
    al_res = []
    for a_id in a_ids:
        # 获取B中last_col等于a_id的所有行
        b_matched = b_df[b_df['last_col'] == a_id]
        if b_matched.empty:
            continue
        # 收集所有重叠的last_col
        all_overlaps = set()
        for _, b_row in b_matched.iterrows():
            b_chr, b_start, b_end = b_row['col1'], b_row['col8'], b_row['col9']
            # 使用排序后的df进行区间查找
            same_chr = b_df_sorted[b_df_sorted['col1'] == b_chr]
            overlaps = same_chr[
                (same_chr['col8'] <= b_end) & (same_chr['col9'] >= b_start)
            ]
            all_overlaps.update(overlaps['last_col'].tolist())
        # 去重后添加到结果，最后一列标记为染色体
        for cor_id in all_overlaps:
            al_res.append((a_id, cor_id, chromosome))
    
    return al_res

def process_all_chromosomes(path_a_dir, file_b):
    """并行处理所有染色体的*.filtered.path文件"""
    # 查找所有*.filtered.path文件
    path_files = glob.glob(os.path.join(path_a_dir, "*.filtered.path"))
    all_results = []
    # 使用进程池并行处理
    with ProcessPoolExecutor(max_workers=25)  as executor:
        futures = []
        for path_file in path_files:
            # 从文件名提取染色体名
            basename = os.path.basename(path_file)
            # 假设文件名格式为 chrX.filtered.path，提取chrX部分
            chromosome = basename.replace('.filtered.path', '')
            future = executor.submit(find_pairs, path_file, file_b, chromosome)
            futures.append((future, chromosome))
        # 收集结果
        for future, chromosome in futures:
            try:
                result = future.result()
                all_results.extend(result)
                print(f"完成处理 {chromosome}: 找到 {len(result)} 对")
            except Exception as e:
                print(f"处理 {chromosome} 时出错: {e}")
    
    # 保存结果
    if all_results:
        result_df = pd.DataFrame(all_results, columns=['a_id', 'cor_id', 'chromosome'])
        result_df['new_column'] = result_df['cor_id'].str.split('@').str[:2].str.join('_')
        return result_df
    else:
        return pd.DataFrame(columns=['a_id', 'cor_id', 'chromosome'])

# 主程序
parser = argparse.ArgumentParser(description='处理染色体配对查找')
parser.add_argument('--path_a_dir', required=True, help='A文件目录路径')
parser.add_argument('--file_b', required=True, help='B文件路径')
args = parser.parse_args()


# path_a_dir = "/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT"
# file_b = "/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/conti_path/x"

path_a_dir = args.path_a_dir #"/home/jmhan/project/APG/github/06_Pan-TE_RUN/run/HPRC1/run//02_index_construction/TE_div/2_PATH_SPLIT/"
file_b = args.file_b #"al.POS"

result_df = process_all_chromosomes(path_a_dir, file_b)
print(f"\n总共找到 {len(result_df)} 对")
print(result_df.head())

##循环当前文件夹下的*.filtered.path 文件 提取前四列生成一个数据框，需要先去重，再合并到一个数据框中 ，并添加一个列chromosome
data_list = []
for file in glob.glob(os.path.join(path_a_dir, "*.filtered.path")):
    if os.path.getsize(file) == 0:
        print(f"跳过空文件: {file}")
        continue
    print(file)
    chromosome = os.path.basename(file).split('.')[0]
    df = pd.read_csv(file, sep='\t', header=None)
    df = df.iloc[:,:4].drop_duplicates()
    data_list.append(df)

END = pd.concat(data_list, ignore_index=True) if data_list else pd.DataFrame(columns=range(4))
# 将END的第3列（索引为2）与result_df的a_id列进行merge
# 首先重命名END的第3列以便merge
END_renamed = END.rename(columns={3: 'a_id'})
# 执行merge操作，使用inner join
# merged_df = pd.merge(END_renamed, result_df, on='a_id', how='left')



g = result_df.groupby('a_id', sort=False)
END_renamed['cor_id']      = END_renamed['a_id'].map(g['cor_id'].agg(list))
END_renamed['chromosome']  = END_renamed['a_id'].map(g['chromosome'].agg(list))
END_renamed['new_column']  = END_renamed['a_id'].map(g['new_column'].agg(list))


def worker_task(task_args):
    """
    单个进程的任务：处理 1/50 的数据并保存碎片
    """
    chunk, part_id, target_dir = task_args
    print(f"进程 {part_id} 开始处理...")
    # 1. 局部爆炸
    exploded_chunk = chunk.explode(['cor_id', 'chromosome', 'new_column'])
    # 2. 分组保存为独立碎片文件
    for group_name, group in exploded_chunk.groupby(['chromosome', 'new_column']):
        chrom, new_col = group_name
        # 文件名示例: newcol1_chr1_part_1.csv
        filename = os.path.join(target_dir, f"{new_col}_{chrom}@part_{part_id}.csv")
        # 因为每个进程处理的是唯一的数据块，且文件名带 part_id，
        # 所以这里可以直接用默认的 mode='w'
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
from tempfile import TemporaryDirectory

import shutil
from collections import defaultdict

def merge_parts(target_dir="./tem/", output_dir="./final_results/"):
    # 1. 创建输出目录
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    # 2. 扫描目录，按 @ 前的前缀对文件进行分组
    all_files = [f for f in os.listdir(target_dir) if "@part_" in f]
    groups = defaultdict(list)
    for f in all_files:
        prefix = f.split("@")[0]  # 获取 newcol_chrom 部分
        groups[prefix].append(f)
    print(f"检测到 {len(groups)} 个目标文件，准备开始合并...")
    # 3. 逐组进行流式合并
    for prefix, parts in groups.items():
        output_file = os.path.join(output_dir, f"{prefix}.csv")
        # 排序确保 part 顺序（可选）
        parts.sort()
        with open(output_file, 'wb') as outfile:
            for part in parts:
                part_path = os.path.join(target_dir, part)
                with open(part_path, 'rb') as infile:
                    # 使用 shutil 快速拷贝文件流，不占用内存
                    shutil.copyfileobj(infile, outfile)
        print(f"已生成: {output_file} (合并了 {len(parts)} 个碎片)")
    print("\n[✔] 所有文件合并完成！")

# Keep shards from failed runs out of subsequent merges.
with TemporaryDirectory(prefix="corid_parts_", dir=".") as target_dir:
    task_params = [(chunks[i], i, target_dir) for i in range(num_splits)]
    with Pool(processes=50) as pool:
        pool.map(worker_task, task_params)
    merge_parts(target_dir=target_dir)



