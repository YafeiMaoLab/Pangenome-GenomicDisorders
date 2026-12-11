import re
import argparse
import pandas as pd
import subprocess
import sys
import warnings
warnings.filterwarnings('ignore')
import itertools
import os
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
# parser.add_argument('--o', help='output file')
parser.add_argument('--l', help='foloder list of the corresponding chromosome')
parser.add_argument('--p', help='work folder absolute path')
args = parser.parse_args()




sam=args.S
inputpos=args.i
# outputfile=args.o
workdir=args.p
cordir=args.l
CHR=args.c



# if os.path.exists(outputfile):
# 	print("continue")
# 	sys.exit(0)

# sam="HG00140_2"
# inputpos="can.mer.chr19.inter.txt"
# outputfile="a"
# workdir="/data/3/users/jmhan/HPRC2/graph_anchor/"
# cordir="/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/01_simpath/HG00140_hap2"
# CHR="chr19"


# sam="HG02165_1"
# CHR = "chr16"
# cordir="/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/" ##存储了query染色体和ref染色体的相关性文件
# workdir="/data/3/users/jmhan/HPRC2/graph_anchor/" ##存储了每个样本对应的segment和位置
# inputpos='/home/jmhan/project/APG/github/05_Pan-SD_RUN/HPRC/run/03_nonref/02_ITER/2_SD_GENE/PATH_SPLIT/chr16.filtered.path'

# lis_cmd = f"cat {cordir}/{sam}_REFcor.list | grep '@{CHR}@' | cut -f2"
# lis = subprocess.check_output(lis_cmd, shell=True, text=True).strip()

if not os.path.exists(f"{cordir}/{sam}_{CHR}.csv"):
    print(f"文件 {cordir}/{sam}_{CHR}.csv 不存在，程序将正常退出")
    sys.exit(0)

with open(f"{cordir}/{sam}_{CHR}.csv", 'r') as f:
    lines = f.readlines()

## 生成一个数据框 按照\t分割 第一列+“:”+第二列+“-”+第三列 共同生成一个字符串 作为第一列  而value为 第二列  按照第二列进行分组
dfG=pd.DataFrame([line.strip().split('\t') for line in lines])

if dfG.empty:
    print("dfG 为空，程序将退出（状态码0）")
    pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
    sys.exit(0)

dfG['pos']=dfG[0]+":"+dfG[1]+"-"+dfG[2]


import pandas as pd
import pickle
import io

index_file = inputpos+".idx"

# 1. 加载已经存在的索引
print("加载索引文件中...")
with open(index_file, 'rb') as idx_f:
    pos_to_offsets = pickle.load(idx_f)


##按照第三列分组并且循环对应的pos的set
# with open(inputpos, 'r') as f:
#     lines_al = f.readlines()

# df_can=pd.DataFrame([line.strip().split('\t') for line in lines_al])
# df_can['pos']=df_can[0]+":"+df_can[1]+"-"+df_can[2]

# import pandas as pd
# workdir="/data/3/users/jmhan/HPRC2/graph_anchor/"
# x=pd.read_csv("a",header=None,sep="\t")
# node=pd.read_csv("node.tem",header=None)
# node[0]=node.astype(str)
# for index,row in x.iterrows():
#     print(row[4])
#     all_lines=[]
#     name=row[4]
#     print(name)
#     with open(f"{workdir}/HG005_2_{name.strip()}.bed", 'r') as f:
#         lines = f.readlines()
#         all_lines.extend([line.strip().split('\t') for line in lines])
#     inter_pos=pd.DataFrame(all_lines)
#     A=set(inter_pos[7])
#     B=set(node[0])
#     print(A&B)

##HG02165@1@CM087451.1@36493220@38224002
##35074916
xx=0
candi_seg_dict={}
valid_pairs = set()
for name,pos_set in dfG.groupby(4)['pos']:
    print(name)
    pos_set_lis=(pos_set.tolist())
    all_lines=[]
    with open(f"{workdir}/{sam}_{name.strip()}.bed", 'r') as f:
        lines = f.readlines()
        all_lines.extend([line.strip().split('\t') for line in lines])
    if not all_lines:
        print("all_lines 为空，程序将退出（状态码0）")
        pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
        sys.exit(0)
    inter_pos=pd.DataFrame(all_lines)
    A=set(inter_pos[7])
    for line in pos_set_lis:
        xx=xx+1
        print(xx)
        if line in candi_seg_dict.keys():
            B=candi_seg_dict[line]
            print("yes")
        else:
            collected_lines = []
            with open(inputpos, 'r') as f:
                offsets = pos_to_offsets.get(line, [])
                for off in offsets:
                    f.seek(off)
                    collected_lines.append(f.readline())
            if not collected_lines:
                continue
            backbone = pd.read_csv(io.StringIO("".join(collected_lines)), sep='\t', header=None) 
            backbone[8]=backbone[8].astype(str)
            B=set(backbone[8])
            candi_seg_dict[line]=B
        intersection = A & B
        # print(intersection)
        # 如果交集不为空，记录有效的pair
        if intersection:
            valid_pairs.add((name, line))

# 按照valid_pairs过滤dfG
dfG = dfG[dfG.apply(lambda row: (row[4], row['pos']) in valid_pairs, axis=1)].reset_index(drop=True)
print(dfG)
dfG.to_csv(f"{cordir}/{sam}_{CHR}.filt.csv", sep='\t', index=False,header=None)
