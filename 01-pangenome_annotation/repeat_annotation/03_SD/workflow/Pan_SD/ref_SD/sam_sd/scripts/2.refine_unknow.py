import re
import argparse
import pandas as pd
import subprocess
import sys
import warnings
warnings.filterwarnings('ignore')
import itertools
from collections import defaultdict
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


## 读入chr7.HG02622_1.split.txt文件
import pandas as pd
import re
import itertools
import os

base_dir="/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/02_refSD/sam_cor/1_SD_CANPATH"
workdir="/data/3/users/jmhan/HPRC2/graph_anchor/" ##存储了每个样本对应的segment和位置

##不同region对应的path
inputpos=base_dir+"/output/UNKNOW.seg.path"
path_reg=pd.read_csv(inputpos, sep='\t', header=None)
path_reg_dict=dict(zip(path_reg[0],path_reg[3]))
##寻找base_dir//output/unknow/下所有*.split.txt

file_list=os.listdir(base_dir+"/output/unknow/")
file_list=[f for f in file_list if f.endswith(".split.txt")]


file='chr2.HG03540_1.split.txt'
out=[]
for file in file_list:
	print(file)
	df = pd.read_csv(file, sep='\t', header=None)
	chr=file.split('.')[0]
	sam=file.split('.')[1]
	file_dir=base_dir+"/candi/"
	df_can=pd.read_csv(file_dir+sam+'_'+chr+'can_sd.in', sep='\t', header=None)
	df_can['chr']=df_can[0]+':'+df_can[1].astype(str)+'-'+df_can[2].astype(str)
	df_can=df_can.iloc[:,3:]
	df_can.columns=['from','id']
	df.rename(columns={df.columns[1]: 'id'}, inplace=True)
	df=pd.merge(df,df_can,on='id',how='left')
	##df按照from列分组并且循环对应的pos的set
	for name, group in df.groupby('from'):
		all_lines=[]
		with open(f"{workdir}/{sam}_{name.strip()}.bed", 'r') as f:
		    lines = f.readlines()
		    all_lines.extend([line.strip().split('\t') for line in lines])
	inter_pos=pd.DataFrame(all_lines)
	inter_pos.columns=['chr','ref_start','ref_end','que_chr','que_start','que_end','sam','node','ori']
	## 一个数据框中为空的设置为nan 同时 某列改为float类型
	inter_pos['ref_start'] = pd.to_numeric(inter_pos['ref_start'], errors='coerce')
	inter_pos['ref_end'] = pd.to_numeric(inter_pos['ref_end'], errors='coerce')
	inter_pos['que_start'] = pd.to_numeric(inter_pos['que_start'], errors='coerce')
	inter_pos['que_end'] = pd.to_numeric(inter_pos['que_end'], errors='coerce')
	inter_pos['que_start']=inter_pos['que_start']+1
	df_pos = defaultdict(list)  # 指定默认类型为列表
	for index, node in zip(inter_pos.index, inter_pos['node']):
	    df_pos[node].append(index)
	for index,row in group.iterrows():
		ID=row['id']
		PATH=path_reg_dict[ID]
		#df = pd.DataFrame(columns=['SDregion', 'ps', 'pe',"pc","sim"])
		letters_to_find =[part for part in re.split(r'[<>]', PATH) if part]
		pos_lis = list(map(df_pos.get, letters_to_find))
		filtered = [x for x in pos_lis if x is not None]
		filtered =list(itertools.chain.from_iterable(filtered))
		end=inter_pos.loc[filtered]
		min_pos = min(filtered)
		max_pos = max(filtered)
		end=inter_pos.loc[min_pos:max_pos]
		sd_reg_lis=ID.split(":")[1].split("-")
		start_range=int(sd_reg_lis[0])
		end_range=int(sd_reg_lis[1])
		sub=end.dropna(subset=['ref_end'])
		no_overlap_mask = (sub['ref_end'] < start_range) | (sub['ref_start'] > end_range)
		index_B = sub[no_overlap_mask].index.tolist()
		end['overlap_tag']=1
		end.loc[index_B, 'overlap_tag'] = 0 # 其他情况为A
		end['group_id'] = (end['overlap_tag'] != end['overlap_tag'].shift()).cumsum()
		##循环每个Group去掉overlap_tag为0的组
		for group_id, group in end.groupby('group_id'):
			 ##或者ref_end全部为na的行
		    if (group['overlap_tag'] == 0).any() or group['ref_end'].isna().all():
		        end = end.drop(group.index, axis=0)
		for group_id, group in end.groupby('group_id'):
			ANO="SPLI"
			appen=process_item(ID,group,ANO)
			out.append(appen)






def process_item(line_list,group,ANO):
	sd_reg_lis=line_list.split(":")[1].split("-")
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
	# 如果ori列为'<'，则交换ref_s_diff与ref_e_diff
	mask = group['ori'] == '<'
	group.loc[mask, ['ref_s_diff', 'ref_e_diff']] = group.loc[mask, ['ref_e_diff', 'ref_s_diff']].values
	# 原逻辑：把大于0的diff置0
	group['que_start_n']=group['que_start']-group['ref_s_diff']
	group['que_end_n']=group['que_end']+group['ref_e_diff']
	# group['que_end_n']=group['que_end_n']-1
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
	df_lis=[line_list,SAM_S,SAM_E,REF_S,REF_E,que_chr,ratio,ANO,sam]
	# if ratio<1:
	# 	print(numrator)
	# 	print(df_lis)
	# 	print(group)
	return df_lis









OUTDF=pd.DataFrame(out)
OUTDF.to_csv(outputfile, sep='\t', index=False)




