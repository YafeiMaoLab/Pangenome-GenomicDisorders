import re
import argparse
import pandas as pd
import subprocess
import sys
import warnings
warnings.filterwarnings('ignore')
import itertools









	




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




with open(f"{cordir}/{sam}_{CHR}can_sd.in", 'r') as f:
    lines = f.readlines()

dfG=pd.DataFrame([line.strip().split('\t') for line in lines])

if dfG.empty:
    print("dfG is empty. Exiting with status 0.")
    pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
    sys.exit(0)

dfG['pos']=dfG[0]+":"+dfG[1]+"-"+dfG[2]

with open(inputpos, 'r') as f:
    lines_al = f.readlines()

	

line_dict={}
for line in lines_al:
    line_list=line.strip().split('\t',)
    line_dict[line_list[0]]=line_list[3]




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
	mask = group['ori'] == '<'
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




from multiprocessing import Pool, cpu_count

def process_group(args):
    name, pos_set_lis, workdir, sam, line_dict, line_list = args
    print(name)
    all_lines = []
    with open(f"{workdir}/{sam}_{name.strip()}.bed", 'r') as f:
        lines = f.readlines()
        all_lines.extend([line.strip().split('\t') for line in lines])
    if not all_lines:
        print("all_lines is empty. Exiting with status 0.")
        return None
    inter_pos = pd.DataFrame(all_lines)
    inter_pos.columns = ['chr', 'ref_start', 'ref_end', 'que_chr', 'que_start', 'que_end', 'sam', 'node', 'ori']
    inter_pos['ref_start'] = pd.to_numeric(inter_pos['ref_start'], errors='coerce')
    inter_pos['ref_end'] = pd.to_numeric(inter_pos['ref_end'], errors='coerce')
    inter_pos['que_start'] = pd.to_numeric(inter_pos['que_start'], errors='coerce')
    inter_pos['que_end'] = pd.to_numeric(inter_pos['que_end'], errors='coerce')
    inter_pos['que_start'] = inter_pos['que_start'] + 1
    from collections import defaultdict
    df_pos = defaultdict(list)
    for index, node in zip(inter_pos.index, inter_pos['node']):
        df_pos[node].append(index)
    local_out = []
    local_x = 0
    for line in pos_set_lis:
        pa = line_dict[line]
        local_x = local_x + 1
        print(local_x)
        df = pd.DataFrame(columns=['SDregion', 'ps', 'pe', "pc", "sim"])
        letters_to_find = [part for part in re.split(r'[<>]', pa) if part]
        pos_lis = list(map(df_pos.get, letters_to_find))
        filtered = [x for x in pos_lis if x is not None]
        filtered = list(itertools.chain.from_iterable(filtered))
        ANO = "COMPLI"
        if len(filtered) == 0:
            ANO = "empty"
            continue
        elif pos_lis[0] is None or pos_lis[-1] is None:
            ANO = "SPLI"
        min_pos = min(filtered)
        max_pos = max(filtered)
        end = inter_pos.loc[min_pos:max_pos]
        if len(set(end['que_chr'])) > 1:
            print(line_list[0])
            poly_out = poly_chrom(end)
            local_out.extend(poly_out)
        else:
            poly_out = process_item(line, end, ANO)
            local_out.append(poly_out)
            if poly_out[-2] == "UNKNOW_DUP_EXRA" or poly_out[-2] == "UNKNOW_EXRA":
                poly_out_n = unknow(line, end)
                local_out.extend(poly_out_n)
    return local_out

group_args = []
for name, pos_set in dfG.groupby(3)['pos']:
    pos_set_lis = pos_set.tolist()
    group_args.append((name, pos_set_lis, workdir, sam, line_dict, line_list))

x = 0
out = []

num_processes = 20

print(f"Using {num_processes} parallel workers")

with Pool(processes=num_processes) as pool:
    results = pool.map(process_group, group_args)

for result in results:
    if result is None:
        pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
        sys.exit(0)
    out.extend(result)
    x += len(result)






OUTDF=pd.DataFrame(out)
OUTDF.to_csv(outputfile, sep='\t', index=False)
