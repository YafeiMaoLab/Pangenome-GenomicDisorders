import re
import argparse
import pandas as pd
import subprocess
import sys
import warnings
warnings.filterwarnings('ignore')
import itertools
import os
import numpy as np
###################################



### 之后要处理的是DUP_CHROM 的区域和UNKNOW的区域
'''
1. COMPLI:左右都存在完整的segment
2. SPLI:左右至少有一个segment不存在
3. DUP_CHROM:比对的染色体有多个
4. UNKNOW:其他存在DUP的segment或者reference上有额外的序列被包含的情况
3和4需要后续去处理

'''






	




parser = argparse.ArgumentParser(description='Pan-SD-idencordinate')
parser.add_argument('--i', help='input file')
# parser.add_argument('--S', help='corresponding sample name')
parser.add_argument('--c', help='chromosome')
parser.add_argument('--r', help='ref name')
parser.add_argument('--o', help='output file')
parser.add_argument('--l', help='foloder list of the corresponding chromosome')
parser.add_argument('--p', help='work folder absolute path')
parser.add_argument('--ca', help='candidate dir')

args = parser.parse_args()




# sam=args.S
sam=args.r
inputpos=args.i
outputfile=args.o
workdir=args.p
cordir=args.l
CHR=args.c
candir=args.ca
refin=candir+"01_preproc/spli_reg/"+CHR+".posCHM.txt"

align=[]

# if os.path.exists(outputfile):
# 	print("continue")
# 	sys.exit(0)

# sam="HG02602_2"
# inputpos="chr11.path"
# outputfile="a"
# workdir="/data/3/users/jmhan/HPRC2/graph_anchor/"
# cordir="/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/04_STA/1_PAIR_PATH/HG02602_pat/"
# candir="/home/jmhan/project/HPRC_v2/run_decom/run/"

# refin=candir+"01_preproc/spli_reg/"+CHR+".posCHM.txt"
# CHR="chr11"


# sam="HG02165_1"
# CHR = "chr16"
# cordir="/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/" ##存储了query染色体和ref染色体的相关性文件
# workdir="/data/3/users/jmhan/HPRC2/graph_anchor/" ##存储了每个样本对应的segment和位置
# inputpos='/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/chr16.filtered.path'

# lis_cmd = f"cat {cordir}/{sam}_REFcor.list | grep '@{CHR}@' | cut -f2"
# lis = subprocess.check_output(lis_cmd, shell=True, text=True).strip()

ref_name=sam #"CHM13_0"
if not os.path.exists(f"{cordir}/{CHR}_{ref_name}.csv"):
    print(f"文件 {cordir}/{CHR}_{ref_name}.csv 不存在，程序将正常退出")
    sys.exit(0)


align_file = f"{outputfile}.align"
if os.path.exists(align_file):
    print(f"文件 {align_file} 已存在，直接退出")
    sys.exit(0)



with open(f"{cordir}/{CHR}_{ref_name}.csv", 'r') as f:
    lines = f.readlines()

## 生成一个数据框 按照\t分割 第一列+“:”+第二列+“-”+第三列 共同生成一个字符串 作为第一列  而value为 第二列  按照第二列进行分组
dfG=pd.DataFrame([line.strip().split('\t') for line in lines])

if dfG.empty:
    print("dfG 为空，程序将退出（状态码0）")
    pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
    sys.exit(0)

dfG['pos']=dfG[0]+":"+dfG[1]+"-"+dfG[2]

##按照第三列分组并且循环对应的pos的set
with open(inputpos, 'r') as f:
    lines_al = f.readlines()

df_can=pd.DataFrame([line.strip().split('\t') for line in lines_al])
df_can['pos']=df_can[0]+":"+df_can[1]+"-"+df_can[2]




def merge(end,theres):
	df = end.dropna()
	df = df.sort_values(by='que_start_n').reset_index(drop=True)
	# 用 shift(1) 获取“上一行”的数据
	prev_2 = df['que_end'].shift(1)
	prev_4 = df['ref_start_n'].shift(1)
	prev_5 = df['ref_end_n'].shift(1)
	# 计算 a1, a2, a3
	a1 = df['que_start_n'] - prev_2
	a2 = df['ref_start_n'] - prev_5
	a3 = prev_4 - df['ref_end_n']
	is_breakpoint = ~((a1 < theres) & (np.maximum(a2, a3) < theres))
	is_breakpoint.iloc[0] = False
	group_id = is_breakpoint.cumsum()
	# [2] 取 max (因为 current_row[2]=next_row[2])
	# [4] 取 min (因为 current_row[4]=min(current_row[4], next_row[4]))
	# [5] 取 max (因为 current_row[5]=max(current_row[5], next_row[5]))
	result_df = df.groupby(group_id).agg({
		'que_chr': 'first',
		'que_start_n': 'first',
		'que_end_n': 'last',
		'chr': 'first',
		'ref_start_n': 'min',
		'ref_end_n': 'max',
	})
	return result_df


def merge_rev(end,theres):
    df = end.dropna()
    df = df.sort_values(by='ref_start_n').reset_index(drop=True)
    prev_5 = df['ref_end_n'].shift(1)
    prev_1 = df['que_start_n'].shift(1)
    prev_2 = df['que_end_n'].shift(1)
    # 计算 a1, a2, a3
    a1 = df['ref_start_n'] - prev_5
    a2 = df['que_start_n'] - prev_2
    a3 = prev_1 - df['que_end_n']
    is_breakpoint = ~((a1 < theres) & (np.maximum(a2, a3) < theres))
    is_breakpoint.iloc[0] = False
    group_id = is_breakpoint.cumsum()
    # [2] 取 max (因为 current_row[2]=next_row[2])
    # [4] 取 min (因为 current_row[4]=min(current_row[4], next_row[4]))
    # [5] 取 max (因为 current_row[5]=max(current_row[5], next_row[5]))
    result_df = df.groupby(group_id).agg({
        'que_chr': 'first',
        'que_start_n': 'min',
        'que_end_n': 'max',
        'chr': 'first',
        'ref_start_n': 'first',
        'ref_end_n': 'last',
    })
    return result_df


def poly_chrom(ID,end):
	subout=[]
	for subchr in set(end['que_chr']):
		# print(subchr)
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
		# print(subend)
		poly_out=process_item(ID,subend,ANO)
		# print(poly_out)
		subout.append(poly_out)
		if poly_out[-2]=="UNKNOW_DUP_EXRA" or poly_out[-2]=="UNKNOW_EXRA":
			poly_out_n=unknow(ID,end)
		subout.extend(poly_out_n)
	return subout





def process_item(ID,group,ANO):
	sd_reg_lis=ID.split(":")[1].split("-")
	start_range=int(sd_reg_lis[0])
	end_range=int(sd_reg_lis[1])
	# print("A")
	que_chr=list(group['que_chr'])[0]
	# if "<" in set(group['ori']) and (group['ori'].value_counts()['<']>group['ori'].value_counts()['>']):
	# 	print(line_list[0])
	# 	break
	# 判断node列是否有重复的元素
	if group['node'].duplicated().any():
		# print(line_list[0])
		ANO = "DUP"
	sub=group.dropna(subset=['ref_end'])
	# ### 找到为na的行
	# na_rows = sub[sub['ref_end'].isna()]
	# if not na_rows.empty:
	# 	print(line_list[0])
	# 	ANO = "UNKNOW"
	###判断是否有多余的reference的序列在所取的region之外
	extra1=len(sub[sub['ref_end']<start_range])
	extra2=len(sub[sub['ref_start']>end_range])
	if ANO == "DUP":
		if (extra1+extra2)!=0:
			# print(line_list[0])
			ANO = "UNKNOW_DUP_EXRA"
	else:
		if (extra1+extra2)!=0:
			# print(line_list[0])
			ANO = "UNKNOW_EXRA"
	group['ref_s_diff']=group['ref_start']-start_range
	group['ref_e_diff']=end_range-group['ref_end']
	group.loc[group['ref_s_diff'] > 0, 'ref_s_diff'] = 0
	group.loc[group['ref_e_diff'] > 0, 'ref_e_diff'] = 0
	## 设置na为0, 这些为ref不存在的segment
	group['ref_s_diff'] = group['ref_s_diff'].fillna(0)
	group['ref_e_diff'] = group['ref_e_diff'].fillna(0)
	group['ref_start_n']=group['ref_start']-group['ref_s_diff']
	group['ref_end_n']=group['ref_end']+group['ref_e_diff']
	mask = group['ori_ref'] != group['ori']  ## 改为 ori_ref不等于ori
	group.loc[mask, ['ref_s_diff', 'ref_e_diff']] = group.loc[mask, ['ref_e_diff', 'ref_s_diff']].values
	# 原逻辑：把大于0的diff置0
	group['que_start_n']=group['que_start']-group['ref_s_diff']
	group['que_end_n']=group['que_end']+group['ref_e_diff']
	# group['que_end_n']=group['que_end_n']-1
	merge_df=merge(group,50)
	merge_df_rev=merge_rev(merge_df,50)
	merge_df['id']=ID
	align.append(merge_df)
	group['len']=group['que_end_n']-group['que_start_n']+1
	SAM_S = min(group['que_start_n'])
	SAM_E = max(group['que_end_n'])
	# 去掉包含na的行
	sub=group.dropna(subset=['ref_start_n', 'ref_end_n'])
	if ANO=="DUP": ##对于dup的区域保留第一次和ref发生匹配的，ref为多个也会对应多个
		seen_ref = set()
		seen_que = set()
		results = []
		for index,row in sub.iterrows():
			ref_s, que_s = row['ref_start'], row['que_start']
			if ref_s not in seen_ref and que_s not in seen_que:
				results.append([ref_s, que_s,row['node'],row['len']])
				# 标记这两个位置已经被占用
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
	# if ratio<1:
	# 	print(numrator)
	# 	print(df_lis)
	# 	print(group)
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
	end.loc[index_B, 'overlap_tag'] = 0 # 其他情况为A
	end['group_id'] = (end['overlap_tag'] != end['overlap_tag'].shift()).cumsum()
	# for group_id, group in end.groupby('group_id'):
	# 	if (group['overlap_tag'] == 0).any() or group['ref_end'].isna().all():
	# 		end = end.drop(group.index, axis=0)
	mask_to_drop = end.groupby('group_id').apply(
    lambda x: (x['overlap_tag'] == 0).any() or x['ref_end'].isna().all(),
    include_groups=False
	)
	keep_ids = mask_to_drop[~mask_to_drop].index
	end = end[end['group_id'].isin(keep_ids)]
	for group_id, group in end.groupby('group_id'):
		##去除group中最前面和最后面为na的行，保证两边都有reference的seg
		ANO="SPLI"
		is_na = group['ref_start'].isna()
		group['na_group'] = is_na.ne(is_na.shift()).cumsum()
		group_ids = group['na_group'].unique()
		first_gid = group_ids[0]
		last_gid = group_ids[-1]
		# 3. 检查这两个组是否是 "NA 组"
		# 只需要看该组的第一行是否为 NA 即可（因为组内属性是统一的）
		is_first_na = group.loc[group['na_group'] == first_gid, 'ref_start'].isna().all()
		is_last_na = group.loc[group['na_group'] == last_gid, 'ref_start'].isna().all()
		# 4. 构建剔除列表
		to_exclude = []
		if is_first_na:
			to_exclude.append(first_gid)
		if is_last_na:
			to_exclude.append(last_gid)
		# 5. 过滤掉首尾的 NA 组
		group_final = group[~group['na_group'].isin(to_exclude)]
		appen=process_item(ID,group_final,ANO)
		subout.append(appen)
	return subout



##HG02165@1@CM087451.1@36493220@38224002
##35074916
out=[]
for name,pos_set in dfG.groupby(4)['pos']:
    print(name)
    pos_set_lis=(pos_set.tolist())
    all_lines=[]
    with open(refin, 'r') as f:
        lines = f.readlines()
        all_lines.extend([line.strip().split('\t') for line in lines])
    if not all_lines:
        print("all_lines 为空，程序将退出（状态码0）")
        pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
        sys.exit(0)
    inter_pos=pd.DataFrame(all_lines)
    inter_pos.columns=['que_chr','que_start','que_end','node','ori']
    ## 一个数据框中为空的设置为nan 同时 某列改为float类型
    # inter_pos['ref_start'] = pd.to_numeric(inter_pos['ref_start'], errors='coerce')
    # inter_pos['ref_end'] = pd.to_numeric(inter_pos['ref_end'], errors='coerce')
    inter_pos['que_start'] = pd.to_numeric(inter_pos['que_start'], errors='coerce')
    inter_pos['que_end'] = pd.to_numeric(inter_pos['que_end'], errors='coerce')
    inter_pos['sam']=ref_name
    from collections import defaultdict
    df_pos = defaultdict(list)  # 指定默认类型为列表
    for index, node in zip(inter_pos.index, inter_pos['node']):
        df_pos[node].append(index)
    for line in set(df_can['pos']):
        if line not in pos_set_lis:
            continue
        df = pd.DataFrame(columns=['SDregion', 'ps', 'pe',"pc","sim"])
        backbone=df_can[df_can['pos']==line]
        letters_to_find =list(backbone[8])
        pos_lis = list(map(df_pos.get, letters_to_find))
        filtered = [x for x in pos_lis if x is not None]
        filtered =list(itertools.chain.from_iterable(filtered))
        ANO="COMPLI"
        if len(filtered)==0:
            ANO = "empty"
            # df_lis=[line_list[0],-1,-1,-1,-1,-1,-1,ANO,sam]
            # out.append(df_lis)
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
pd.concat(align).to_csv(outputfile+".align", sep='\t', index=False)
OUTDF.to_csv(outputfile, sep='\t', index=False)




# ##下面验证一下一些区域得到的结果对不对
# a=pd.DataFrame(out)
# xx=a[a[6]!=-1]
# vali=xx[xx[6]<0.5]
# vali1=vali[vali[7]!="UNKNOW"]
# vali1_lis=list(vali1[0])
# range_expan=10000
# for line in lines:
# 	line_list=line.strip().split('\t',)
# 	df = pd.DataFrame(columns=['SDregion', 'ps', 'pe',"pc","sim"])
# 	line_list=line.strip().split('\t',)
# 	id = line_list[0]
# 	if id not in vali1_lis:
# 		continue
# 	letters_to_find =[part for part in re.split(r'[<>]', line_list[3]) if part]
# 	pos_lis = list(map(df_pos.get, letters_to_find))
# 	filtered = [x for x in pos_lis if x is not None]
# 	min_pos = min(filtered)
# 	max_pos = max(filtered)
# 	sd_reg_lis=line_list[0].split(":")[1].split("-")
# 	start_range=int(sd_reg_lis[0])
# 	end_range=int(sd_reg_lis[1])
# 	end=inter_pos.loc[(min_pos-range_expan):(max_pos+range_expan)]
# 	aa=a[a[0]==id]
# 	start_ranges=int(list(aa[1])[0])
# 	end_ranges=int(list(aa[2])[0])
# 	import matplotlib.pyplot as plt 
# 	plt.figure(figsize=(10, 8))
# 	plt.axhspan(start_ranges, end_ranges, color='green', alpha=0.3)
# 	plt.axvspan(start_range, end_range, color='red', alpha=0.3)
# 	plt.scatter(end['ref_start'], end['que_start'], alpha=0.5)
# 	plt.scatter(end['ref_end'], end['que_end'], alpha=0.5)
# 	plt.xlabel('ref_start/ref_end')
# 	plt.ylabel('que_start/que_end')
# 	plt.title('Dotplot of ref_start/que_start and ref_end/que_end')
# 	plt.savefig(f"/home/jmhan/draft/PNG/{id}.png")
