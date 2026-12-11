###################这一块为第二部分 因为有一些大的区域太慢了 全部改为并行
import lmdb
import msgpack
from collections import defaultdict
import gzip
import json
import os
import pandas as pd
import  pysam
import edlib
from Bio.Seq import Seq
import re
import numpy as np
import multiprocessing as mp
import math
import argparse
import concurrent.futures
from itertools import chain
import subprocess
import psutil
from datetime import datetime
import pickle
import pandas as pd
import os
import sys

parser = argparse.ArgumentParser(description='The bubble paths')
parser.add_argument('--threads', help='the threads')
parser.add_argument('--chr', help='chromosome')
parser.add_argument('--i', help='chromosome')

args = parser.parse_args()


# if (not os.path.exists("Sregional.node")) or os.path.getsize("Sregional.node") == 0:
#     open("path.txt", 'w').close()
#     sys.exit(0)


from pathlib import Path
# files = ["STA.END", "lar.STA"]
# if all(Path(f).exists() for f in files):
#     print("所有必要文件均已就绪！")
# else:
#     print("缺少关键文件，请检查！")
#     sys.exit(0)


sta_end_df = pd.read_csv(args.i, sep=r"\s+", header=None, names=range(4), engine="python")
# lar_sta_df = pd.read_csv("lar.STA", sep=r"\s+", header=None, names=range(4), engine="python")
all_key=list(sta_end_df[0])
print(all_key)

sdpa=pd.read_csv("./GFA/Sregional.node",sep="\t",header=None)
mask = sdpa.iloc[:, 2].isin(all_key)
sdpa = sdpa[mask]
print(sdpa)
group_dict = sdpa.groupby(2)[1].apply(list).to_dict()
group_dict1 = sdpa.groupby(3)[2].apply(set).to_dict() ##key 为large region
group_dict2 = sdpa.groupby(2)[3].apply(set).to_dict() ##key 为window region


large_keys = [key for key, value in group_dict1.items() if len(value) > 100]
small_dict = {k: v for k, v in group_dict1.items() if k not in large_keys}

for key in large_keys:
    val_list = list(group_dict1[key])
    for i in range(0, len(val_list), 50):
        chunk = val_list[i : i + 50]
        group_num = (i // 50) + 1
        new_key = f"{key}#ID_{group_num}"
        small_dict[new_key] = chunk  # 补充回去




def process_item(item):
    print(item)
    regs = list(small_dict[item])
    all_exist = all(
        os.path.exists(f"./GFA/{reg}.final.gfa") 
        for reg in regs
    )
    # if all_exist:
    #     print(f"item {item} 下的所有文件均已存在，跳过！")
    #     return None
    item_n=item.split("#ID")[0]
    subpath="./GFA/"+item_n+".gfa"
    with open(subpath, 'r') as f:
        lines = f.readlines()
    # cat args.path+item+.gfa |nl - |awk '$2=="S"'  |cut -f 1,3 |awk 'OFS="\t"{print $1-1,$2}'  >x
    # cat args.path+item+.gfa  |nl - |awk '$2=="L"'  |cut -f 1,3,5 |awk 'OFS="\t"{print $1-1,$2,$3}' >x1
    path_x = item+".s_index.txt"
    path_x1 = item+".l_index.txt"
    cmd_S = f"cat '{subpath}' | nl - | awk '$2==\"S\"' | cut -f 1,3 | awk 'OFS=\"\\t\"{{print $1-1,$2}}' > '{path_x}'"
    cmd_L = f"cat '{subpath}' | nl - | awk '$2==\"L\"' | cut -f 1,3,5 | awk 'OFS=\"\\t\"{{print $1-1,$2,$3}}' > '{path_x1}'"
    subprocess.run(cmd_S, shell=True, check=True)
    subprocess.run(cmd_L, shell=True, check=True)
    seg = pd.read_csv(path_x,sep="\t", header=None)
    L = pd.read_csv(path_x1,sep="\t", header=None)
    seg[1]=seg[1].astype(str)
    segment_dict = dict(zip(seg.iloc[:, 1], seg.iloc[:, 0]))
    L[1]=L[1].astype(str)
    L[2]=L[2].astype(str)
    for reg in list(small_dict[item]):
        print(reg)
        subpath2="./filt_out_PATH/"+reg+".path.dou.bef"
        if not os.path.exists(subpath2):
            print(f"跳过：{subpath2} 不存在")
            continue
        with open(subpath2, 'r') as f:
            lines_alpath = f.readlines()
        al_segments=set()
        for line in lines_alpath:
            line_list=line.split("\t")
            numbers=re.findall(r'\d+', line_list[2])
            al_segments.update(numbers)
        mapped_seg = pd.Series(list(al_segments)).map(segment_dict)
        matched_rows = L[L.iloc[:, 1].isin(al_segments) & L.iloc[:, 2].isin(al_segments)]
        all_indices = set(mapped_seg).union(matched_rows[0])
        extracted_lines = [lines[idx] for idx in all_indices]
        output_path = "./GFA/"+reg+".final.gfa"
        with open(output_path, 'w', encoding='utf-8') as f_out:
            f_out.writelines(extracted_lines)
    if os.path.exists(path_x):
        os.remove(path_x)
    if os.path.exists(path_x1):
        os.remove(path_x1)
    return None

with mp.Pool(int(args.threads)) as pool:
    # print("E")
    results = pool.map(process_item, small_dict.keys())



# with open("02.refinegfa.OK", "w") as f:
#     f.write("refinegfa step finished successfully\n")







# import pandas as pd
# rows = []
# for d in results:
#     for br, sd in d.items():
#         for sr, ns in sd.items():
#             rows.extend([[br, sr, n] for n in ns])


# x = pd.DataFrame(rows, columns=["big_region","small_region","node_id"])
# x['ID']="S"
# x[['ID','node_id','small_region','big_region']].to_csv("Sregional.node.update", sep="\t", index=False, header=False)   