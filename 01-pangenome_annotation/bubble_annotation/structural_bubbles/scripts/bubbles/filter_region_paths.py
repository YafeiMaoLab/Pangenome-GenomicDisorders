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
parser.add_argument('--f', help='filter parameter')
parser.add_argument('--t', help='processes')
parser.add_argument('--chr', help='chromosome')
parser.add_argument('--cen', help='centromere region')
parser.add_argument('--i', help='centromere region')

args = parser.parse_args()





cen_df = pd.read_csv(args.cen, sep=r"\s+", header=None, names=range(4), engine="python")
cen_s=list(cen_df[cen_df[0]==args.chr][1])[0]
cen_e=list(cen_df[cen_df[0]==args.chr][2])[0]


sta_end_df = pd.read_csv(args.i, sep=r"\s+", header=None, names=range(4), engine="python")
sta_end_df = sta_end_df.drop_duplicates(subset=[1, 2], keep='first')

not_in_cen_sta_end = sta_end_df[~((sta_end_df[1] >= cen_s) & (sta_end_df[2] <= cen_e))]
in_cen_sta_end = sta_end_df[((sta_end_df[1] >= cen_s) & (sta_end_df[2] <= cen_e))][0].tolist()
cen_key=in_cen_sta_end
all_key=list(not_in_cen_sta_end[0])



filter_para=int(args.f)





def cal_diver(matrix, i, j, ID, seq_lengths, aldic_array,aldic_array_index, keys, idex_to_sequence):
    if ID == "A":
        only_mask = matrix[i] & (~matrix[j])
        sub_key = keys[i]
    else:
        only_mask = matrix[j] & (~matrix[i])
        sub_key = keys[j]
    if not np.any(only_mask):
        return 0
    SUB_array = aldic_array[sub_key]
    node_length = seq_lengths[only_mask]
    only_seq_ids = np.where(only_mask)[0]
    node_names = [idex_to_sequence[idx] for idx in only_seq_ids]
    indexer = aldic_array_index[sub_key]
    actual_pos = indexer.get_indexer(node_names)
    sort_idx = np.argsort(actual_pos)
    sorted_pos = actual_pos[sort_idx]
    sorted_lengths = node_length[sort_idx]
    condition = np.diff(sorted_pos) != 1
    split_indices = np.where(condition)[0] + 1
    reduce_indices = np.r_[0, split_indices]
    merged_lengths = np.add.reduceat(sorted_lengths, reduce_indices)
    return np.sum(merged_lengths >=filter_para)


def process_group(group,aldic_array, aldic_array_index,idex_to_sequence,aldic,all_sequences,fasta_dict,sequence_to_idx):
	component=[]
	group_id, group_df = group
	new_dict = {key: aldic[key] for key in group_df.index}
	keys = list(new_dict.keys())
	n_keys = len(keys)
	n_seqs = len(all_sequences)
	seq_lengths = np.array([len(fasta_dict[seq]) for seq in all_sequences])
	matrix = np.zeros((n_keys, n_seqs), dtype=np.int32)
	matrix_sparse = np.zeros((n_keys, n_seqs), dtype=bool)
	key_lengths = np.zeros(n_keys)
	for i, key in enumerate(keys):
		sequences = aldic[key]
		indices = [sequence_to_idx[seq] for seq in sequences]
		np.add.at(matrix[i], indices, 1)
		matrix_sparse[i, indices] = True
		key_lengths[i] = np.sum(seq_lengths[indices])
	corr = []
	for i, j in combinations(range(n_keys), 2):
		abs_diff = np.abs(matrix[i] - matrix[j])
		diver = np.dot(abs_diff, seq_lengths)
		abs_max = np.maximum(matrix[i], matrix[j])
		allen = np.dot(abs_max, seq_lengths)
		div_END=1-diver/allen
		corr.append([keys[i], keys[j], div_END,i,j])
	corre=[roww for roww in corr if roww[2] > 0.97]
	corr = []
	for row in corre:
		i, j = row[3], row[4]
		a_diver = cal_diver(matrix_sparse, i, j, "A", seq_lengths, aldic_array, aldic_array_index, keys, idex_to_sequence)
		b_diver = cal_diver(matrix_sparse, i, j, "B", seq_lengths, aldic_array, aldic_array_index, keys, idex_to_sequence)
		corr.append([keys[i], keys[j], max(a_diver,b_diver)])
	corre=[roww for roww in corr if roww[2] ==0]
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
	file_path = './filt_out_PATH/'+seg + ".path.dou.bef"
	if not os.path.exists(file_path):
		with open("./log/"+seg+".not.exist.path.dou.bef.log", 'w', encoding='utf-8') as f:
			f.write(f"{seg}\n")
			return
	else:
		alpaircut_raw = pd.read_csv(file_path,sep="\t",header=None)
	ID_dict = dict(zip(alpaircut_raw.index, alpaircut_raw[1]))
	dup_map = alpaircut_raw.groupby(2).groups
	idx_to_raws = {}
	for group_indices in dup_map.values():
	    raw_list = list(group_indices)
	    if raw_list:
	        keep_name = ID_dict[raw_list[0]]
	        raw_names = [ID_dict[idx] for idx in raw_list]
	        idx_to_raws[keep_name] = raw_names
	alpaircut = alpaircut_raw.drop_duplicates(subset=[2], keep="first").copy().reset_index(drop=True)
	Sdf= [line.rstrip("\n").split("\t")[1:3] for line in open(f"./GFA/{seg}.final.gfa") if line.startswith("S\t")]
	Sdf = pd.DataFrame(Sdf, columns=[0, 1])
	Sdf[0]=Sdf[0].astype("str")
	fasta_dict = dict(zip(Sdf.iloc[:, 0], Sdf.iloc[:, 1]))
	alpaircut['note']=0
	alpaircut['node']=alpaircut[2].str.extract(r'(\d+)[+-]')
	alpaircut = alpaircut.sort_values('node')
	alpaircut['group_id'] = (alpaircut['node'] != alpaircut['node'].shift()).cumsum() - 1
	grouped = alpaircut.groupby('group_id')
	alpaircut['len']=alpaircut[0]
	aldic={}
	for index,row in alpaircut.iterrows():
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
		aldic_array_index[index]=pd.Index(aldic_array[index])
	grouped = alpaircut.groupby('group_id')
	all_sequences = set()
	for sequences in aldic.values():
	    all_sequences.update(sequences)
	all_sequences = sorted(list(all_sequences))
	sequence_to_idx = {seq: i for i, seq in enumerate(all_sequences)}
	idex_to_sequence = {i: seq for i, seq in enumerate(all_sequences)}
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
	save1df = alpaircut.loc[list(save1)]
	first_elements = [next(iter(s)) for s in components if s]
	save2df = alpaircut.loc[first_elements]
	end=pd.concat([save1df, save2df])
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
		a2_keeps = group['A2_name'].unique()
		flat = list(chain.from_iterable(idx_to_raws[x] for x in a2_keeps))
		new_indexes = list(set(flat) - set(a2_keeps))
		for sub_item in new_indexes:
			final_pairs.append([0,0,a1_keep,sub_item])
	arr1 = pairdf.to_numpy()
	arr2 = pd.DataFrame(final_pairs).to_numpy()
	if arr1.size == 0 and arr2.size == 0:
		new_df = pd.DataFrame()
	elif arr1.size == 0:
		new_df = pd.DataFrame(arr2)
	elif arr2.size == 0:
		new_df = pd.DataFrame(arr1)
	else:
		new_df = pd.DataFrame(np.vstack([arr1, arr2]))
	fin=end.iloc[:,:6]
	fin.to_csv('./filt_out_PATH/'+seg+".filt."+str(filter_para), sep="\t", index=False, header=False)
	new_df.to_csv('./filt_out_PATH/'+seg+".pair."+str(filter_para), sep="\t", index=False, header=False)



sdpa=pd.read_csv("./GFA/Sregional.node",sep="\t",header=None)
mask = sdpa.iloc[:, 2].isin(all_key)
sdpa = sdpa[mask]

formatted_lines=set(sdpa[2])
group_dict1 = sdpa.groupby(2)[3].apply(set).to_dict()
del sdpa

with concurrent.futures.ProcessPoolExecutor(max_workers=int(args.t)) as executor:
    futures = {executor.submit(para_iden, seg): seg for seg in formatted_lines}
    for future in concurrent.futures.as_completed(futures):
        future.result() 



