import re
import argparse
import pandas as pd
import subprocess
import sys
import warnings
warnings.filterwarnings('ignore')
import itertools
import os









	




parser = argparse.ArgumentParser(description='Pan-SD-idencordinate')
parser.add_argument('--i', help='input file')
parser.add_argument('--S', help='corresponding sample name')
parser.add_argument('--c', help='chromosome')
parser.add_argument('--o', help='output file')
parser.add_argument('--l', help='foloder list of the corresponding chromosome')
parser.add_argument('--p', help='work folder absolute path')
args = parser.parse_args()




sam=args.S
inputpos=args.i
outputfile=args.o
workdir=args.p
cordir=args.l
CHR=args.c








if not os.path.exists(f"{cordir}/{sam}_{CHR}.filt.csv"):
    print(f"File {cordir}/{sam}_{CHR}.filt.csv does not exist. Exiting normally.")
    sys.exit(0)

with open(f"{cordir}/{sam}_{CHR}.filt.csv", 'r') as f:
    lines = f.readlines()

dfG=pd.DataFrame([line.strip().split('\t') for line in lines])

if dfG.empty:
    print("dfG is empty. Exiting with status 0.")
    pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
    sys.exit(0)

dfG['pos']=dfG[0]+":"+dfG[1]+"-"+dfG[2]


import pandas as pd
import pickle
import io

index_file = inputpos+".idx"

print("Loading index file...")
with open(index_file, 'rb') as idx_f:
    pos_to_offsets = pickle.load(idx_f)






def poly_chrom(ID,end):
	subout=[]
	for subchr in set(end['que_chr']):
		subdf=inter_pos[inter_pos['que_chr']==subchr]
		subdf=subdf.reset_index()
		subdf_pos={}
		for index,node in zip(subdf.index,subdf['node']):
			subdf_pos[node]=index
		pos_lis = list(map(subdf_pos.get, letters_to_find))
		filtered = [x for x in pos_lis if x is not None]
		ANO="COMPLI"
		if len(filtered)==0:
			ANO = "empty"
			df_lis=[ID,-1,-1,-1,-1,-1,-1,ANO,sam]
			subout.append(df_lis)
			continue
		elif pos_lis[0] is None or pos_lis[-1] is None:
			ANO = "SPLI"
		min_pos = min(filtered)
		max_pos = max(filtered)
		subend=subdf.loc[min_pos:max_pos]
		poly_out=process_item(ID,subend,ANO)
		subout.append(poly_out)
		if poly_out[-2]=="UNKNOW_DUP_EXRA" or poly_out[-2]=="UNKNOW_EXRA":
			poly_out_n=unknow(ID,end)
		subout.extend(poly_out_n)
	return subout





def process_item(ID,group,ANO):
	sd_reg_lis=ID.split(":")[1].split("-")
	start_range=int(sd_reg_lis[0])
	end_range=int(sd_reg_lis[1])
	que_chr=list(group['que_chr'])[0]
	if group['node'].duplicated().any():
		ANO = "DUP"
	sub=group.dropna(subset=['ref_end'])
	extra1=len(sub[sub['ref_end']<start_range])
	extra2=len(sub[sub['ref_start']>end_range])
	if ANO == "DUP":
		if (extra1+extra2)!=0:
			ANO = "UNKNOW_DUP_EXRA"
	else:
		if (extra1+extra2)!=0:
			ANO = "UNKNOW_EXRA"
	group['ref_s_diff']=group['ref_start']-start_range
	group['ref_e_diff']=end_range-group['ref_end']
	group.loc[group['ref_s_diff'] > 0, 'ref_s_diff'] = 0
	group.loc[group['ref_e_diff'] > 0, 'ref_e_diff'] = 0
	group['ref_s_diff'] = group['ref_s_diff'].fillna(0)
	group['ref_e_diff'] = group['ref_e_diff'].fillna(0)
	group['ref_start_n']=group['ref_start']-group['ref_s_diff']
	group['ref_end_n']=group['ref_end']+group['ref_e_diff']
	mask = group['ori_ref'] != group['ori']
	group.loc[mask, ['ref_s_diff', 'ref_e_diff']] = group.loc[mask, ['ref_e_diff', 'ref_s_diff']].values
	group['que_start_n']=group['que_start']-group['ref_s_diff']
	group['que_end_n']=group['que_end']+group['ref_e_diff']
	group['len']=group['que_end_n']-group['que_start_n']+1
	SAM_S = min(group['que_start_n'])
	SAM_E = max(group['que_end_n'])
	sub=group.dropna(subset=['ref_start_n', 'ref_end_n'])
	if ANO=="DUP":
		seen_ref = set()
		seen_que = set()
		results = []
		for index,row in sub.iterrows():
			ref_s, que_s = row['ref_start'], row['que_start']
			if ref_s not in seen_ref and que_s not in seen_que:
				results.append([ref_s, que_s,row['node'],row['len']])
				seen_ref.add(ref_s)
				seen_que.add(que_s)
		multi=pd.DataFrame(results)
		numrator=sum(multi[3])
	else:
		numrator=sum(sub['len'])
	REF_S = min(sub['ref_start_n'])
	REF_E = max(sub['ref_end_n'])
	ratio=numrator/(max(SAM_E-SAM_S+1,end_range-start_range))
	df_lis=[ID,SAM_S,SAM_E,REF_S,REF_E,que_chr,ratio,ANO,sam]
	return df_lis




def unknow(ID,end):
	subout=[]
	sd_reg_lis=ID.split(":")[1].split("-")
	start_range=int(sd_reg_lis[0])
	end_range=int(sd_reg_lis[1])
	sub=end.dropna(subset=['ref_end'])
	no_overlap_mask = (sub['ref_end'] < start_range) | (sub['ref_start'] > end_range)
	index_B = sub[no_overlap_mask].index.tolist()
	end['overlap_tag']=1
	end.loc[index_B, 'overlap_tag'] = 0
	end['group_id'] = (end['overlap_tag'] != end['overlap_tag'].shift()).cumsum()
	mask_to_drop = end.groupby('group_id').apply(
    lambda x: (x['overlap_tag'] == 0).any() or x['ref_end'].isna().all(),
    include_groups=False
	)
	keep_ids = mask_to_drop[~mask_to_drop].index
	end = end[end['group_id'].isin(keep_ids)]
	for group_id, group in end.groupby('group_id'):
		ANO="SPLI"
		is_na = group['ref_start'].isna()
		group['na_group'] = is_na.ne(is_na.shift()).cumsum()
		group_ids = group['na_group'].unique()
		first_gid = group_ids[0]
		last_gid = group_ids[-1]
		is_first_na = group.loc[group['na_group'] == first_gid, 'ref_start'].isna().all()
		is_last_na = group.loc[group['na_group'] == last_gid, 'ref_start'].isna().all()
		to_exclude = []
		if is_first_na:
			to_exclude.append(first_gid)
		if is_last_na:
			to_exclude.append(last_gid)
		group_final = group[~group['na_group'].isin(to_exclude)]
		appen=process_item(ID,group_final,ANO)
		subout.append(appen)
	return subout



xx=0
out=[]
for name,pos_set in dfG.groupby(4)['pos']:
	print(name)
	pos_set_lis=(pos_set.tolist())
	all_lines=[]
	with open(f"{workdir}/{sam}_{name.strip()}.bed", 'r') as f:
		lines = f.readlines()
		all_lines.extend([line.strip().split('\t') for line in lines])
	if not all_lines:
		print("all_lines is empty. Exiting with status 0.")
		pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
		sys.exit(0)
	inter_pos=pd.DataFrame(all_lines)
	inter_pos.columns=['chr','ref_start','ref_end','que_chr','que_start','que_end','sam','node','ori']
	inter_pos['que_start'] = pd.to_numeric(inter_pos['que_start'], errors='coerce')
	inter_pos['que_end'] = pd.to_numeric(inter_pos['que_end'], errors='coerce')
	inter_pos['que_start']=inter_pos['que_start']+1
	from collections import defaultdict
	df_pos = defaultdict(list)
	for index, node in zip(inter_pos.index, inter_pos['node']):
		df_pos[node].append(index)
	with open(inputpos, 'r') as f:
		for line in pos_to_offsets.keys():
			if line not in pos_set_lis:
				continue
			print(xx)
			xx=xx+1
			df = pd.DataFrame(columns=['SDregion', 'ps', 'pe',"pc","sim"])
			collected_lines = []
			offsets = pos_to_offsets.get(line, [])
			for off in offsets:
				f.seek(off)
				collected_lines.append(f.readline())
			if not collected_lines:
				continue
			backbone = pd.read_csv(io.StringIO("".join(collected_lines)), sep='\t', header=None) 
			backbone['pos']=backbone[0].astype(str)+":"+backbone[1].astype(str)+"-"+backbone[2].astype(str)      
			backbone[8]=backbone[8].astype(str) 
			letters_to_find =list(backbone[8])
			pos_lis = list(map(df_pos.get, letters_to_find))
			filtered = [x for x in pos_lis if x is not None]
			filtered =list(itertools.chain.from_iterable(filtered))
			ANO="COMPLI"
			if len(filtered)==0:
				ANO = "empty"
				continue
			elif pos_lis[0] is None or pos_lis[-1] is None:
				ANO = "SPLI"
			min_pos = min(filtered)
			max_pos = max(filtered)
			end=inter_pos.loc[min_pos:max_pos]
			anchor_end=backbone[[4,5,6,7,8,9]]
			anchor_end.columns=['chr','ref_start','ref_end','ref_sam','node','ori_ref']
			anchor_end['ref_start'] = pd.to_numeric(anchor_end['ref_start'], errors='coerce')
			anchor_end['ref_end'] = pd.to_numeric(anchor_end['ref_end'], errors='coerce')
			end=pd.merge(end[['que_chr','que_start','que_end','sam','node','ori']],anchor_end,on=['node'],how='left')
			end['ref_start']=end['ref_start']+1
			if len(set(end['que_chr']))>1:
				print(line)
				poly_out=poly_chrom(end)
				out.extend(poly_out)
			else:
				poly_out=process_item(line,end,ANO)
				out.append(poly_out)
				if poly_out[-2]=="UNKNOW_DUP_EXRA" or poly_out[-2]=="UNKNOW_EXRA":
					poly_out_n=unknow(line,end)
					out.extend(poly_out_n)






OUTDF=pd.DataFrame(out)
OUTDF.to_csv(outputfile, sep='\t', index=False)




