####这个文件处理dup的时候不去split再聚类 这样快很多  我只改了dupiter和dupgene_factlen函数

#没有加anchor的情况


#from Bio import SeqIO
import re
import argparse
from collections import Counter
import pandas as pd
import glob
import os
import numpy as np
import pyranges as pr
import seaborn as sns
import sys
from collections import defaultdict
import re
from itertools import combinations
import networkx as nx
import multiprocessing as mp
import concurrent.futures
from itertools import combinations
from pathlib import Path


# for i in {1..22} X Y; do
#     DIR="/home/jmhan/project/HPRC_v2/run_decom/run/02_index_construction/bub/chr${i}"

#     # 1. 判断是否存在 06.gene_BLOCK.OK 文件
#     if [ -f "${DIR}/06.gene_BLOCK.OK" ]; then
#         echo "Processing chr${i}..."
        
#         # 2. 检查是否有匹配的 *_sta_fre.txt 文件
#         if compgen -G "${DIR}/*_sta_fre.txt" > /dev/null; then
#             # 创建 summ 目录并移动文件
#             mkdir -p "${DIR}/summ"
#             mv "${DIR}"/*_sta_fre.txt "${DIR}/summ/"
#             echo "  --> 已移动 *_sta_fre.txt 到 ${DIR}/summ/"
#         else
#             echo "  --> 未找到 *_sta_fre.txt 文件"
#         fi
#     else
#         echo "Skipping chr${i}: 未找到 06.gene_BLOCK.OK"
#     fi
# done

parser = argparse.ArgumentParser(description='MERGR')
parser.add_argument('--chr', help='centromere region')
parser.add_argument('--f', help='filter')
parser.add_argument('--s', help='filter')
parser.add_argument('--cen', help='filter')


args = parser.parse_args()
# file_in=args.i
fre_filter=int(args.f)
mer_para=int(args.s) ##1000 or 200


cen_df = pd.read_csv(args.cen, sep=r"\s+", header=None, names=range(4), engine="python") ##/home/jmhan/DATA/REF/chm13v2.0.refine.sat.bed
cen_s=list(cen_df[cen_df[0]==args.chr][1])[0]
cen_e=list(cen_df[cen_df[0]==args.chr][2])[0]


def ld(p):
    if os.path.isfile(p) and os.path.getsize(p) > 0:
        return pd.read_csv(p, sep=r"\s+", header=None, names=range(4), engine="python").drop_duplicates(subset=[1,2], keep="first")
    return pd.DataFrame(columns=range(4))  # 空df带上0‑3列，避免KeyError


sta_end_df,lar_sta_df=ld("STA.END"),ld("lar.STA")

not_in_cen_sta_end=sta_end_df[~((sta_end_df[1]>=cen_s)&(sta_end_df[2]<=cen_e))]
not_in_cen_lar_sta=lar_sta_df[~((lar_sta_df[1]>=cen_s)&(lar_sta_df[2]<=cen_e))]

in_cen_sta_end=sta_end_df[(sta_end_df[1]>=cen_s)&(sta_end_df[2]<=cen_e)][0].tolist()
in_cen_lar_sta=lar_sta_df[(lar_sta_df[1]>=cen_s)&(lar_sta_df[2]<=cen_e)][0].tolist()

cen_key=in_cen_sta_end+in_cen_lar_sta
tmp=[x[0] for x in [not_in_cen_sta_end,not_in_cen_lar_sta] if not x.empty]
all_key=list(pd.concat(tmp)) if tmp else []



import os

al_data = []
for reg in all_key:
    x=[]
    # 修正变量名：将 region 改为 reg
    file_pathA = f"./summ/@{fre_filter}@{mer_para}@{reg}_summary.txt"
    file_pathB = f"./summ/{reg}@{fre_filter}@{mer_para}@_sta_fre.txt"
    # 1. 默认初始化为空列表 []（避免用 "" 导致 extend 行为异常）
    contentA, contentB = [], []
    # 2. 读取 File A
    if os.path.exists(file_pathA):
        with open(file_pathA, "r", encoding="utf-8") as f:
            line = f.readline().strip()
            if line:
                contentA = line.split('\t')
    # 3. 读取 File B
    if os.path.exists(file_pathB):
        with open(file_pathB, "r", encoding="utf-8") as f:
            line = f.readline().strip()
            if line:
                contentB = line.split('\t')
    if contentA==[] or contentB==[]:
        al_data.append(contentA + contentB+['empty_list'])
    else:
        al_data.append(contentA + contentB)


# 没有任何问题，完美运行
pd.DataFrame(al_data).to_csv("summ.txt", index=False, header=None, sep="\t")