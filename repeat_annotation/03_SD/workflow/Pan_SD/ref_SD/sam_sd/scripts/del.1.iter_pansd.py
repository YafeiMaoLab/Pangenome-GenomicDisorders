import re
import argparse
import pandas as pd
import subprocess
import sys
import warnings
warnings.filterwarnings('ignore')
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

# sam="HG00097_1"
# CHR = "chr16"
# cordir="~/project/HPRC_v2/run_decom/run/01_preproc/conti_path/" ##存储了query染色体和ref染色体的相关性文件
# workdir="/data/3/users/jmhan/HPRC2/graph_anchor/" ##存储了每个样本对应的segment和位置
# inputpos='/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/02_refSD/sam_cor/1_SD_CANPATH/split/SD.single.chr16.path.txt'

lis_cmd = f"cat {cordir}/{sam}_REFcor.list | grep '@{CHR}@' | cut -f2"
lis = subprocess.check_output(lis_cmd, shell=True, text=True).strip()




# 在指定目录下查找包含 lis 文件名的文件
# 直接拼接路径：/data/3/users/jmhan/APG/graph_anchor/ + 文件名 + .bed
find_results = []
for name in lis.splitlines():
    if name.strip():                       # 跳过空行
        find_results.append(f"{workdir}/{sam}_{name.strip()}.bed")

## find_results 的文件cat 到一起 并且读取对应的文件按照\t分割 形成一个新的变量 我希望对应的文件名字的name为文件的新列
all_lines = []
for file_path in find_results:
    with open(file_path, 'r') as f:
        lines = f.readlines()
        all_lines.extend([line.strip().split('\t') for line in lines])



if not all_lines:
    print("all_lines 为空，程序将退出（状态码0）")
    pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
    sys.exit(0)

inter_pos=pd.DataFrame(all_lines)
inter_pos.columns=['chr','ref_start','ref_end','que_chr','que_start','que_end','sam','node','ori']
## 一个数据框中为空的设置为nan 同时 某列改为float类型
inter_pos['ref_start'] = pd.to_numeric(inter_pos['ref_start'], errors='coerce')
inter_pos['ref_end'] = pd.to_numeric(inter_pos['ref_end'], errors='coerce')
inter_pos['que_start'] = pd.to_numeric(inter_pos['que_start'], errors='coerce')
inter_pos['que_end'] = pd.to_numeric(inter_pos['que_end'], errors='coerce')


df_pos={}
for index,node in zip(inter_pos.index,inter_pos['node']):
	df_pos[node]=index


##分个组
with open(inputpos, 'r') as f:
	lines = f.readlines()



def poly_chrom(end):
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
			df_lis=[line_list[0],-1,-1,-1,-1,-1,-1,ANO,sam]
			subout.append(df_lis)
			continue
		elif pos_lis[0] is None or pos_lis[-1] is None:
			ANO = "SPLI"
		min_pos = min(filtered)
		max_pos = max(filtered)
		subend=subdf.loc[min_pos:max_pos]
		# print(subend)
		poly_out=process_item(line_list,subend,ANO)
		# print(poly_out)
		subout.append(poly_out)
	return subout





def process_item(line_list,group,ANO):
	sd_reg_lis=line_list[0].split(":")[1].split("-")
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
		ANO = "UNKNOW"
	sub=group.dropna(subset=['ref_end'])
	# ### 找到为na的行
	# na_rows = sub[sub['ref_end'].isna()]
	# if not na_rows.empty:
	# 	print(line_list[0])
	# 	ANO = "UNKNOW"
	###判断是否有多余的reference的序列在所取的region之外
	extra1=len(sub[sub['ref_end']<start_range])
	extra2=len(sub[sub['ref_start']>end_range])
	if (extra1+extra2)!=0:
		# print(line_list[0])
		ANO = "UNKNOW"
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
	group['que_end_n']=group['que_end_n']-1
	group['len']=group['que_end_n']-group['que_start_n']+1
	SAM_S = group['que_start_n'].iloc[0]
	SAM_E = group['que_end_n'].iloc[-1]
	# 去掉包含na的行
	sub=group.dropna(subset=['ref_start_n', 'ref_end_n'])
	REF_S = sub['ref_start_n'].iloc[0]
	REF_E = sub['ref_end_n'].iloc[-1]
	ratio=sum(sub['len'])/(max(SAM_E-SAM_S+1,end_range-start_range+1))
	df_lis=[line_list[0],SAM_S,SAM_E,REF_S,REF_E,que_chr,ratio,ANO,sam]
	return df_lis





out=[]
for line in lines:
	line_list=line.strip().split('\t',)
	df = pd.DataFrame(columns=['SDregion', 'ps', 'pe',"pc","sim"])
	line_list=line.strip().split('\t',)
	letters_to_find =[part for part in re.split(r'[<>]', line_list[3]) if part]
	pos_lis = list(map(df_pos.get, letters_to_find))
	filtered = [x for x in pos_lis if x is not None]
	ANO="COMPLI"
	if len(filtered)==0:
		ANO = "empty"
		df_lis=[line_list[0],-1,-1,-1,-1,-1,-1,ANO,sam]
		out.append(df_lis)
		continue
	elif pos_lis[0] is None or pos_lis[-1] is None:
		ANO = "SPLI"
	min_pos = min(filtered)
	max_pos = max(filtered)
	end=inter_pos.loc[min_pos:max_pos]
	if len(set(end['que_chr']))>1:
		poly_out=poly_chrom(end)
		out.extend(poly_out)
	else:
		poly_out=process_item(line_list,end,ANO)
		out.append(poly_out)
		



	



OUTDF=pd.DataFrame(out)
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
