from cgitb import reset
from pathlib import Path
from posixpath import samefile
import pandas as pd
import json
## 按照不同key的segment和频率计算相似性,value为对应的segment，频率需要按照value的list进行统计
from collections import Counter
import pandas as pd
import numpy as np
from sklearn.metrics.pairwise import cosine_similarity
import os
from datasketch import MinHash, MinHashLSH
from collections import defaultdict
import warnings
warnings.filterwarnings("ignore")
import pandas as pd
import glob
import networkx as nx
from sklearn.metrics import pairwise_distances
from sklearn.metrics.pairwise import cosine_similarity
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
from collections import defaultdict
import argparse
##导入库collections.defaultdict
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

def fast_calc_diff_ratio(df, col_a='Key_A', col_b='Key_B'):
    """
    极速计算两列路径的长度差异比例: (max-min)/max
    """
    # 1. 向量化切分字符串，只切最后两个 @ 符号 (rsplit n=2)
    # expand=True 会直接生成 DataFrame，取倒数第2列为 start，倒数第1列为 end
    a_coords = df[col_a].str.rsplit('@', n=2, expand=True).iloc[:, -2:].astype(float)
    b_coords = df[col_b].str.rsplit('@', n=2, expand=True).iloc[:, -2:].astype(float)
    # 2. 计算物理长度 (abs(end - start))
    len_a = (a_coords.iloc[:, 1] - a_coords.iloc[:, 0]).abs().values
    len_b = (b_coords.iloc[:, 1] - b_coords.iloc[:, 0]).abs().values
    # 3. 计算 max 和 min
    max_vals = np.maximum(len_a, len_b)
    min_vals = np.minimum(len_a, len_b)
    # 4. 向量化计算比例，where 处理分母为 0 的情况
    ratio = np.divide(max_vals - min_vals, max_vals, 
                      out=np.zeros_like(max_vals), 
                      where=max_vals != 0)
    return ratio



def cluster_f(sub_dict_n):
    # threshold=0.7 表示相似度超过 70% 的倾向于分在一起
    lsh = MinHashLSH(threshold=0.7, num_perm=128)
    minhashes = {}
    # 1. 生成签名并建立索引
    for uid, segs in sub_dict_n.items():
        m = MinHash(num_perm=128)
        for s in set(segs): # 变长列表转集合
            m.update(str(s).encode('utf8')) 
        lsh.insert(uid, m)
        minhashes[uid] = m
    # 2. 快速查询分块
    clusters = []
    visited = set()
    for uid in sub_dict_n.keys():
        if uid in visited: continue
        # 这一步是 O(1) 或 O(log N) 级别的，极快
        neighbors = lsh.query(minhashes[uid])
        clusters.append(neighbors)
        visited.update(neighbors)
    return clusters


def process_chromosome(chrom_data):
    """
    处理单个染色体的函数，用于并行计算
    """
    chrom, data_subset = chrom_data
    print(f"Processing {chrom}")
    
    local_save_lis = []
    local_rep_node_pairs_al = []
    
    sub_dicts = cluster_f(data_subset)
    
    for sub_dict in sub_dicts:
        sub_dict_n = {k: data_subset[k] for k in sub_dict}
        freq_dict = {key: Counter(segments) for key, segments in sub_dict_n.items()}
        # 转换为 DataFrame
        df_freq = pd.DataFrame.from_dict(freq_dict, orient='index').fillna(0)
        # 计算距离和相似度
        dist_matrix = pairwise_distances(df_freq.values, metric='braycurtis', n_jobs=-1)
        sim_matrix = 1 - dist_matrix
        df_sim = pd.DataFrame(sim_matrix, index=df_freq.index, columns=df_freq.index)
        # 找到高相似度对
        upper_tri = df_sim.where(np.triu(np.ones(df_sim.shape), k=1).astype(bool))
        high_sim_pairs = upper_tri.stack().reset_index()
        high_sim_pairs.columns = ['Key_A', 'Key_B', 'Similarity']
        simpairpair = high_sim_pairs[high_sim_pairs['Similarity'] > 0.98]
        if len(simpairpair) == 0:
            local_save_lis.extend(list(sub_dict_n.keys()))
            continue
        simpairpair['ra'] = fast_calc_diff_ratio(simpairpair)
        simpairpair = simpairpair[simpairpair['ra'] < 0.02]
        if len(simpairpair) == 0:
            local_save_lis.extend(list(sub_dict_n.keys()))
            continue
        # 构建图并查找连通分量
        G = nx.from_pandas_edgelist(simpairpair, 'Key_A', 'Key_B')
        components = list(nx.connected_components(G))
        rep_node_pairs = []
        to_delete_nodes = []
        for c in components:
            c_list = list(c)
            rep = c_list[0]
            others = c_list[1:]
            to_delete_nodes.extend(others)
            for node in others:
                rep_node_pairs.append({'Representative': rep, 'Redundant_Node': node})
        df_rep_pairs = pd.DataFrame(rep_node_pairs)
        no_sim_keys = list(set(sub_dict_n.keys()) - set(df_rep_pairs['Redundant_Node']))
        local_rep_node_pairs_al.extend(rep_node_pairs)
        local_save_lis.extend(no_sim_keys)
    return local_save_lis, local_rep_node_pairs_al



def process_single_sample(args):
    """
    处理单个sample的函数，用于并行计算
    """
    samefile, key_list, base_dir = args
    cols = ['ctg1', 's1', 'e1', 'id', 'ctg2', 's2', 'e2', 'sample', 'pos', 'strand']
    path_file = f"{base_dir}/{samefile}/{samefile}.path"
    # 检查文件是否存在
    if not os.path.exists(path_file):
        print(f"Warning: {path_file} not found, skipping...")
        return []
    try:
        df = pd.read_csv(path_file, sep=r'\s+', header=None, names=cols)
    except Exception as e:
        print(f"Error reading {path_file}: {e}")
        return []
    # 构建查询条件，使用向量化操作替代循环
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
    # 按fromchr分组处理，为每个染色体生成单独的文件
    for fromchr, sub_key_df in key_df.groupby('fromchr'):
        output_file = f"{base_dir}/{samefile}/{samefile}.{fromchr}.filtered.path"
        # 使用merge进行向量化匹配
        sub_key_df=sub_key_df.drop_duplicates()
        merged = df.merge(sub_key_df, left_on=['ctg1', 's1', 'e1'], 
                         right_on=['chrom', 'start', 'end'], 
                         how='inner')
        if merged.empty:
            continue
        # 添加fromchr列并选择原始列
        result = merged[cols + ['fromchr']]
        # 追加写入结果（而非覆盖原文件）
        # mode = 'w' if not os.path.exists(output_file) else 'a'
        result.to_csv(output_file, sep='\t', index=False, header=False)
        print(f"Processed {samefile} {fromchr}: {len(result)} rows written to {output_file}")
        results.append((samefile, fromchr, len(result)))
    return results


# base_dir="/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/"
def extract_path_by_id(base_dir):
    """
    根据ID从path文件中提取对应的行，并将结果追加写入新文件
    ID格式: HG02055_mat@chr18@HG02055#2#JAHEPJ020000017.1@49424426@49427117
    """
    # 读取no_sim_keys.txt，这个为ID列表
    with open("no_sim_keys.txt", "r") as f:
        id_list = [line.strip() for line in f if line.strip()]
    # 按照id_list@分割后的第一个元素（sample）分组
    grouped_data = defaultdict(list)
    for key in id_list:
        parts = key.split('@')
        if len(parts) >= 5:
            group_id = parts[0]  # 获取第一个元素作为组名（sample）
            grouped_data[group_id].append(key)
    # 准备并行任务的参数列表
    task_args = [(samefile, key_list, base_dir) for samefile, key_list in grouped_data.items()]
    # 使用ProcessPoolExecutor进行并行处理，按照sample并行
    all_results = []
    with ProcessPoolExecutor(max_workers=args.num_workers) as executor:
        # 提交所有任务
        future_to_sample = {
            executor.submit(process_single_sample, args): args[0] 
            for args in task_args
        }
        # 收集结果
        for future in as_completed(future_to_sample):
            samefile = future_to_sample[future]
            try:
                results = future.result()
                all_results.extend(results)
                print(f"Completed sample: {samefile}")
            except Exception as e:
                print(f"Error processing sample {samefile}: {e}")
    return all_results


parser = argparse.ArgumentParser(description='Process JSON files for similarity analysis')
parser.add_argument('--input_pattern', type=str, required=True,
                    help='Glob pattern for input JSON files (e.g., "/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/")')
parser.add_argument('--num_workers', type=int, default=25,
                    help='Number of parallel workers to use for processing')

args = parser.parse_args()
##/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/*/processend/*.json
file_pattern = args.input_pattern+'/*/*.json'
files = glob.glob(file_pattern)
aldict={}
for file in files:
    print(file)
    base_name = os.path.basename(file)
    NAME=base_name.replace('.json', '')
    with open(file, "r") as f:
        print(file)
        data = json.load(f) ##所有的key前面都加上 NAME_前缀
        data_with_prefix = {f"{NAME}@{k}":v for k,v in data.items()}
        aldict.update(data_with_prefix)

print(len(aldict.keys()))

grouped_data = defaultdict(dict)
for key, value in aldict.items():
    parts = key.split('@')
    group_id = parts[1]  # 获取第二个元素作为组名
    grouped_data[group_id][key] = value
    

# 主程序：并行处理不同染色体
save_lis = []
rep_node_pairs_al = []
# 使用ProcessPoolExecutor进行并行处理
with ProcessPoolExecutor(max_workers=args.num_workers) as executor:
    # 提交所有任务
    future_to_chrom = {
        executor.submit(process_chromosome, (chrom, data_subset)): chrom 
        for chrom, data_subset in grouped_data.items()
    }
    # 收集结果
    for future in as_completed(future_to_chrom):
        chrom = future_to_chrom[future]
        try:
            local_save_lis, local_rep_node_pairs_al = future.result()
            save_lis.extend(local_save_lis)
            rep_node_pairs_al.extend(local_rep_node_pairs_al)
            print(f"Completed {chrom}")
        except Exception as e:
            raise RuntimeError(f"Error processing {chrom}") from e

# 保存高相似度的sequence
pd.DataFrame(rep_node_pairs_al, columns=["Representative", "Redundant_Node"]).to_csv(f"high_sim_pairs.csv", index=False)
with open(f"no_sim_keys.txt", "w") as f:
    for key in save_lis:
        f.write(key + "\n")


##分样本提取对应的过滤后的path文件
extract_path_by_id(args.input_pattern)
##生成每条染色体的filtered.path文件 将不同样本的进行合并




from collections import defaultdict


def group_keys_by_value_intersection(data_dict):
    # 1. 建立倒排索引
    element_to_keys = defaultdict(list)
    for key, val_list in data_dict.items():
        for element in val_list:
            element_to_keys[element].append(key)
    # 2. 初始化并查集
    parent = {key: key for key in data_dict.keys()}
    # --- 修改点：迭代版 find，防止递归溢出 ---
    def find(i):
        root = i
        # 寻找根节点
        while parent[root] != root:
            root = parent[root]
        # 路径压缩（可选，但建议保留以加速后续查找）
        while parent[i] != root:
            next_node = parent[i]
            parent[i] = root
            i = next_node
        return root
    def union(i, j):
        root_i = find(i)
        root_j = find(j)
        if root_i != root_j:
            # 简单合并
            parent[root_i] = root_j
    # 3. 合并
    for element, linked_keys in element_to_keys.items():
        if len(linked_keys) > 1:
            first_key = linked_keys[0]
            for other_key in linked_keys[1:]:
                union(first_key, other_key)
    # 4. 分组
    final_groups = defaultdict(list)
    for key in data_dict.keys():
        root = find(key)
        final_groups[root].append(key)
    return list(final_groups.values())


