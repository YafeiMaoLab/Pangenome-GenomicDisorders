##从这里开始
import pandas as pd
import networkx as nx
import re
import argparse
import csv
import re
import numpy as np
import pandas as pd
import json
import os
from Bio.Seq import Seq
import msgpack
import multiprocessing
import networkx as nx
from itertools import combinations
from scipy.sparse import csr_matrix
import concurrent.futures
from itertools import chain
import sys
from concurrent.futures import ProcessPoolExecutor
parser = argparse.ArgumentParser(description='Filter the paths')
# parser.add_argument('--i', help='seg')
parser.add_argument('--f', help='filter parameter')
parser.add_argument('--t', help='processes')
# parser.add_argument('--S', help='path of tem.S')
parser.add_argument('--chr', help='chromosome')
parser.add_argument('--cen', help='centromere region')
parser.add_argument('--i', help='centromere region')

# parser.add_argument('--db', help='db file')
args = parser.parse_args()
# file_in=args.i  #seg=args.i


# if (os.path.exists("03.filter_path_nondup.OK")):
#     print("文件存在")
#     sys.exit(0)


# from pathlib import Path
# files = ["STA.END", "lar.STA","02.refinegfa.OK"]
# if all(Path(f).exists() for f in files):
#     print("所有必要文件均已就绪！")
# else:
#     print("缺少关键文件，请检查！")
#     sys.exit(0)

cen_df = pd.read_csv(args.cen, sep=r"\s+", header=None, names=range(4), engine="python") ##/home/jmhan/DATA/REF/chm13v2.0.refine.sat.bed
cen_s=list(cen_df[cen_df[0]==args.chr][1])[0]
cen_e=list(cen_df[cen_df[0]==args.chr][2])[0]


sta_end_df = pd.read_csv(args.i, sep=r"\s+", header=None, names=range(4), engine="python")
sta_end_df = sta_end_df.drop_duplicates(subset=[1, 2], keep='first')
# lar_sta_df = pd.read_csv("lar.STA", sep=r"\s+", header=None, names=range(4), engine="python")
# lar_sta_df = lar_sta_df.drop_duplicates(subset=[1, 2], keep='first')

not_in_cen_sta_end = sta_end_df[~((sta_end_df[1] >= cen_s) & (sta_end_df[2] <= cen_e))]
# not_in_cen_lar_sta = lar_sta_df[~((lar_sta_df[1] >= cen_s) & (lar_sta_df[2] <= cen_e))]
in_cen_sta_end = sta_end_df[((sta_end_df[1] >= cen_s) & (sta_end_df[2] <= cen_e))][0].tolist()
# in_cen_lar_sta = lar_sta_df[((lar_sta_df[1] >= cen_s) & (lar_sta_df[2] <= cen_e))][0].tolist()
cen_key=in_cen_sta_end #+in_cen_lar_sta
all_key=list(not_in_cen_sta_end[0])



filter_para=int(args.f)

# with open(args.json, 'rt', encoding='utf-8') as gz_file:  ##/home/jmhan/project/APG/github_final/01_1p36/DATA/graph/reg.json
# 	fasta_dict = json.load(gz_file)

# import lmdb
# env = lmdb.open(dbfile, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)  # 



def cal_diver(matrix, i, j, ID, seq_lengths, aldic_array,aldic_array_index, keys, idex_to_sequence):
    # 1. 快速提取掩码
    if ID == "A":
        only_mask = matrix[i] & (~matrix[j])
        sub_key = keys[i]
    else:
        only_mask = matrix[j] & (~matrix[i])
        sub_key = keys[j]
    # 如果没有匹配的元素，直接返回 0，省去后面所有计算
    if not np.any(only_mask):
        return 0
    # 2. 拿到当前 key 的全部节点和待查的 node_length
    SUB_array = aldic_array[sub_key]
    node_length = seq_lengths[only_mask]
    # # 3. 核心加速点：利用全局 idex_to_sequence 的性质（如果它是和 matrix 对应的）
    # # 这一步我们甚至可以绕过 node_names，直接利用最开始的数字位置！ 
    # # 之前你是用 get_indexer 找 node_names 在 SUB_array 里的位置：
    only_seq_ids = np.where(only_mask)[0]
    node_names = [idex_to_sequence[idx] for idx in only_seq_ids] # 局部优化 map
    indexer = aldic_array_index[sub_key]
    actual_pos = indexer.get_indexer(node_names)
    # 4. 纯 NumPy 排序与对齐
    sort_idx = np.argsort(actual_pos)
    sorted_pos = actual_pos[sort_idx]
    sorted_lengths = node_length[sort_idx]
    # 5. 纯 NumPy 差分找连续区间断点
    condition = np.diff(sorted_pos) != 1
    split_indices = np.where(condition)[0] + 1
    # 6. 终极奥义：利用 reduceat 瞬间进行分段区间求和
    reduce_indices = np.r_[0, split_indices]
    merged_lengths = np.add.reduceat(sorted_lengths, reduce_indices)
    return np.sum(merged_lengths >=filter_para)


def process_group(group,aldic_array, aldic_array_index,idex_to_sequence,aldic,all_sequences,fasta_dict,sequence_to_idx):
	component=[]
	group_id, group_df = group
	# print(group_df)
	# print(group_id)
	new_dict = {key: aldic[key] for key in group_df.index}
	keys = list(new_dict.keys())
	n_keys = len(keys)
	n_seqs = len(all_sequences)
	# print(all_sequences)
	# print(sequence_to_idx)
	seq_lengths = np.array([len(fasta_dict[seq]) for seq in all_sequences]) ##每个segment赋予一个长度标识
	matrix = np.zeros((n_keys, n_seqs), dtype=np.int32)
	matrix_sparse = np.zeros((n_keys, n_seqs), dtype=bool)
	key_lengths = np.zeros(n_keys)
	for i, key in enumerate(keys):
		sequences = aldic[key]
		indices = [sequence_to_idx[seq] for seq in sequences]
		np.add.at(matrix[i], indices, 1)
		matrix_sparse[i, indices] = True
		key_lengths[i] = np.sum(seq_lengths[indices])
	# print(list(seq_lengths))
	corr = []
	for i, j in combinations(range(n_keys), 2):
		abs_diff = np.abs(matrix[i] - matrix[j])
		diver = np.dot(abs_diff, seq_lengths)
		abs_max = np.maximum(matrix[i], matrix[j])
		allen = np.dot(abs_max, seq_lengths)
		div_END=1-diver/allen
		corr.append([keys[i], keys[j], div_END,i,j])
	# print(corr)
	corre=[roww for roww in corr if roww[2] > 0.97]
	corr = []
	for row in corre:
		i, j = row[3], row[4]
		a_diver = cal_diver(matrix_sparse, i, j, "A", seq_lengths, aldic_array, aldic_array_index, keys, idex_to_sequence)
		b_diver = cal_diver(matrix_sparse, i, j, "B", seq_lengths, aldic_array, aldic_array_index, keys, idex_to_sequence)
		# intersection = matrix[i] & matrix[j]
		# if np.any(intersection):
		# 	len_inter = np.sum(seq_lengths[intersection])
		# 	max_len = max(key_lengths[i], key_lengths[j])
		corr.append([keys[i], keys[j], max(a_diver,b_diver)])
	# print(corr)
	corre=[roww for roww in corr if roww[2] ==0]
	# print([roww for roww in corr if roww[2] >0])
	# print(len(corre))
	G = nx.Graph()
	for rowq in corre:
		G.add_edge(rowq[0], rowq[1])
	connected_components = list(nx.connected_components(G))
	component.extend(connected_components)
	return component





def para_iden(seg):
	print(seg)
	output_filt_file = f"./filt_out_PATH/{seg}.filt.{filter_para}"
	output_pair_file = f"./filt_out_PATH/{seg}.pair.{filter_para}"
	# if os.path.exists(output_filt_file) and os.path.exists(output_pair_file):
	# 	print(f"输出文件 {output_filt_file} 和 {output_pair_file} 已存在，跳过计算。")
	# 	return
	# seg="CHM13#0#chr1:223808501-223810000"
	file_path = './filt_out_PATH/'+seg + ".path.dou.bef"
	if not os.path.exists(file_path):
		with open("./log/"+seg+".not.exist.path.dou.bef.log", 'w', encoding='utf-8') as f:
			f.write(f"{seg}\n")
			return
	else:
		# alpaircut=pd.read_csv(seg+".path.dou.bef",sep="\t",header=None)
		alpaircut_raw = pd.read_csv(file_path,sep="\t",header=None)
		# ================== 修改 1：去重并记录重复关系 ==================
	# 记录全量数据的 ID 映射（供最后一步使用）
	ID_dict = dict(zip(alpaircut_raw.index, alpaircut_raw[1]))
	# 建立“第2列内容 -> 这一组所有原始index”的映射
	dup_map = alpaircut_raw.groupby(2).groups
	idx_to_raws = {}
	for group_indices in dup_map.values():
	    raw_list = list(group_indices)
	    if raw_list:
	        # 通过 ID_dict 将数字 Index 全部转换为 字符串 Name
	        keep_name = ID_dict[raw_list[0]]              # 保留的第一个样本的 Name
	        raw_names = [ID_dict[idx] for idx in raw_list] # 这一组所有样本的 Name 列表
	        idx_to_raws[keep_name] = raw_names
	# 丢弃重复，只留第一行
	alpaircut = alpaircut_raw.drop_duplicates(subset=[2], keep="first").copy().reset_index(drop=True)
	# group_seg=list(group_dict1[seg])[0]
	Sdf= [line.rstrip("\n").split("\t")[1:3] for line in open(f"./GFA/{seg}.final.gfa") if line.startswith("S\t")]
	Sdf = pd.DataFrame(Sdf, columns=[0, 1])
	# Sdf=pd.read_csv("./GFA/"+list(group_dict1[seg])[0]+".gfa",sep="\t",header=None)
	# pd.read_csv(args.S+"temp."+list(group_dict1[seg])[0]+".S.start",sep="\t",header=None)
	Sdf[0]=Sdf[0].astype("str")
	fasta_dict = dict(zip(Sdf.iloc[:, 0], Sdf.iloc[:, 1]))
	# alpaircut=pd.read_csv("chr1:12333500-12757000.path.dou.bef",sep="\t",header=None)
	alpaircut['note']=0
	alpaircut['node']=alpaircut[2].str.extract(r'(\d+)[+-]')
	alpaircut = alpaircut.sort_values('node')
	alpaircut['group_id'] = (alpaircut['node'] != alpaircut['node'].shift()).cumsum() - 1
	grouped = alpaircut.groupby('group_id')
	alpaircut['len']=alpaircut[0]
	aldic={}
	for index,row in alpaircut.iterrows():
		# print(index)
		letters_to_find =[part for part in re.split(",", row[2].replace("+","").replace("-","")) if part]
		if len(letters_to_find) != len(set(letters_to_find)):
			with open("./log/"+seg+".dup.log", 'w', encoding='utf-8') as f_dup:
				f_dup.write(f"{seg}\n")
			return
		aldic[index]=letters_to_find
	aldic_array={}
	aldic_array_index={}
	for index,row in alpaircut.iterrows():
		aldic_array[index]= np.array(aldic[index])
		aldic_array_index[index]=pd.Index(aldic_array[index])  ##pd.Index(np.unique(aldic_array[index])) #
	grouped = alpaircut.groupby('group_id')
	# 构建序列到索引的映射
	all_sequences = set()
	for sequences in aldic.values():
	    all_sequences.update(sequences)
	all_sequences = sorted(list(all_sequences))
	sequence_to_idx = {seq: i for i, seq in enumerate(all_sequences)} ##赋予每个segment一个id
	idex_to_sequence = {i: seq for i, seq in enumerate(all_sequences)} ##赋予每个segment一个id
	tasks = [(group, aldic_array, aldic_array_index,idex_to_sequence,aldic,all_sequences,fasta_dict,sequence_to_idx) for group in grouped]
	with multiprocessing.Pool(1) as pool:
	    results = pool.starmap(process_group, tasks)
	components = []
	for group_components in results:
	    components.extend(group_components)
	if components==[]:
		dellist=set()
	else:
		dellist= set.union(*components)
	allis = set(alpaircut.index)
	save1 = allis - dellist
	save1df = alpaircut.loc[list(save1)] ###没有构成一个components的就不管了
	first_elements = [next(iter(s)) for s in components if s]
	save2df = alpaircut.loc[first_elements]
	end=pd.concat([save1df, save2df])
	###对应的pair的情况
	pairs = []
	for s in components:
	    lst = list(s)
	    if len(lst) > 1:
	        a1 = lst[0]
	        for a2 in lst:  
	            pairs.append((a1, a2))
	for ele in save1:
		pairs.append((ele, ele))
	pairdf = pd.DataFrame(pairs, columns=['A1', 'A2'])
	ID_dict = dict(zip(alpaircut.index, alpaircut[1]))
	pairdf['A1_name'] = pairdf['A1'].map(ID_dict)
	pairdf['A2_name'] = pairdf['A2'].map(ID_dict)
	final_pairs = []
	for a1_keep, group in pairdf.groupby('A1_name'):
		# print(group)
		a2_keeps = group['A2_name'].unique()
		flat = list(chain.from_iterable(idx_to_raws[x] for x in a2_keeps))
		# 差集：flat独有的、不在a2_keeps里的index
		new_indexes = list(set(flat) - set(a2_keeps))
		for sub_item in new_indexes:
			final_pairs.append([0,0,a1_keep,sub_item])
	arr1 = pairdf.to_numpy()
	arr2 = pd.DataFrame(final_pairs).to_numpy()
	# 上下追加行，不看列名，只按列顺序对应
	if arr1.size == 0 and arr2.size == 0:
		# 如果两个都是空的，直接创建一个空的 DataFrame
		new_df = pd.DataFrame()
	elif arr1.size == 0:
		# 如果原本的 pairdf 是空的，只用新补充的
		new_df = pd.DataFrame(arr2)
	elif arr2.size == 0:
		# 如果新补充的是空的，只用原本的
		new_df = pd.DataFrame(arr1)
	else:
		# 都不为空时，才执行 vstack 上下追加
		new_df = pd.DataFrame(np.vstack([arr1, arr2]))
	# new_df = pd.DataFrame(np.vstack([arr1, arr2]))
	fin=end.iloc[:,:6]
	fin.to_csv('./filt_out_PATH/'+seg+".filt."+str(filter_para), sep="\t", index=False, header=False) ### >0.97的路径被过滤掉 之后改为一个输入的参数
	new_df.to_csv('./filt_out_PATH/'+seg+".pair."+str(filter_para), sep="\t", index=False, header=False) ## 所有的路径被替换生成的pair


# input_file = file_in #"pathin.1M"
# with open(input_file, 'r') as f:
#     formatted_lines = [
#         f"{parts[0]}:{parts[1]}-{parts[2]}" 
#         for line in f 
#         if (parts := line.strip().split()) and len(parts) >= 3
#     ]

sdpa=pd.read_csv("./GFA/Sregional.node",sep="\t",header=None)
mask = sdpa.iloc[:, 2].isin(all_key)
sdpa = sdpa[mask]

formatted_lines=set(sdpa[2])
group_dict1 = sdpa.groupby(2)[3].apply(set).to_dict()
del sdpa
# for region in formatted_lines:
#     para_iden(region)

with concurrent.futures.ProcessPoolExecutor(max_workers=int(args.t)) as executor:
    futures = {executor.submit(para_iden, seg): seg for seg in formatted_lines}
    for future in concurrent.futures.as_completed(futures):
        future.result() 

# with open("03.filter_path_nondup.OK", "w") as f:
#     f.write("filter_path_nondup step finished successfully\n")


