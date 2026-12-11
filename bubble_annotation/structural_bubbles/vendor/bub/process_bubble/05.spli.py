





###################这一块为第一部分 大区域并行 小区域串行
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
import random

parser = argparse.ArgumentParser(description='The bubble paths')
parser.add_argument('--threads', help='the threads')
parser.add_argument('--refnode', help='the threads')
parser.add_argument('--n', help='note the ref')
parser.add_argument('--c', help='chromosome')
parser.add_argument('--l', help='link file ')
parser.add_argument('--f', help='filter parameter ')
parser.add_argument('--pathdir', help='filter parameter ')

args = parser.parse_args()



# subpath="/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/Wpath/HG02015_1.W"
# subpath="/home/jmhan/COMPLEXFEATURE/09_bubble_only/01_GFA/chr1/chr1:1-2000000.path"
if (not os.path.exists("Sregional.node")) or os.path.getsize("Sregional.node") == 0:
    open("path.txt", 'w').close()
    sys.exit(0)

import pandas as pd 
pos = pd.read_csv(args.refnode, sep='\t', header=None) ##"/home/jmhan/project/APG_v1/run_decom/run/01_preproc/spli_reg/chr1.posCHM.txt"
pos[3]=pos[3].astype(str)
# df = pd.read_csv("x.node", sep='\t', header=None)
# df[2] = df[2].astype(str).str.rstrip('+')
# df[3] = df[3].astype(str).str.rstrip('+')
start_dict = dict(zip(pos[3], pos[1]))
end_dict = dict(zip(pos[3], pos[2]))
pos_start_dict = dict(zip(pos[1], pos[3]))
start_end_dict = dict(zip(pos[1], pos[2]))


import numpy as np

# 1. 找出 start_dict 和 end_dict 中的最大节点 ID
max_id_start = max(int(k) for k in start_dict.keys()) if start_dict else 0
max_id_end = max(int(k) for k in end_dict.keys()) if end_dict else 0
max_node_id = max(max_id_start, max_id_end)

# 2. 构建 start 的查找数组（默认填充 np.inf，求 min 时会自动忽略）
start_lookup = np.full(max_node_id + 1, np.inf, dtype=np.float64)
for k, v in start_dict.items():
    start_lookup[int(k)] = v

# 3. 构建 end 的查找数组（默认填充 -np.inf，求 max 时会自动忽略）
end_lookup = np.full(max_node_id + 1, -np.inf, dtype=np.float64)
for k, v in end_dict.items():
    end_lookup[int(k)] = v

start_lookup[0] = np.inf
end_lookup[0] = -np.inf

sdpa=pd.read_csv("./GFA/Sregional.node",sep="\t",header=None)
# sdpa=sdpa[sdpa[3]=='CHM13v2#0#chr1:142280501-143891500']



group_dict = sdpa.groupby(2)[1].apply(list).to_dict()

sdpa=sdpa[[2,3]].drop_duplicates()
group_dict1 = sdpa.groupby(3)[2].apply(list).to_dict()
large_keys = [key for key, value in group_dict1.items() if len(value) > 1000]
small_dict = {k: v for k, v in group_dict1.items() if k not in large_keys}

print(large_keys)
# large_keys=['CHM13v2#0#chr8:7000501-12769500']


### 
conti_al=args.l #"/home/jmhan/project/APG_v1/run_decom/run/01_preproc/conti_path/al.can.pos.ori"
CHR=args.c  ##"chr17"
conti_pathinit = pd.read_csv(conti_al, sep='\t', header=None) ##"/home/jmhan/project/APG_v1/run_decom/run/01_preproc/spli_reg/chr1.posCHM.txt"
conti_pathinit.columns=['chr','start','end','sam_name','prefix','contig_rev','path_rev','z','f']
print(CHR)
conti_path=conti_pathinit[conti_pathinit['chr']==CHR]
conti_path_dict = dict(zip(conti_path['sam_name'], conti_path[['chr', 'start', 'end']].values.tolist()))


# chrpathsam=aldicmulti.keys()
def cluster_breakpoints(series, v_tolerance=100000):
    """
    对断点坐标进行聚类，相距在 tolerance 以内的坐标归为一类，
    并以该类中出现频数最高的坐标作为该类的‘代表’
    """
    # 1. 找出所有唯一的坐标并排序
    unique_coords = np.sort(series.unique())
    # 2. 聚类：计算相邻坐标的差值，如果大于阈值，就开辟一个新类
    coord_diffs = np.diff(unique_coords)
    cluster_ids = np.concatenate(([0], np.cumsum(coord_diffs > v_tolerance)))
    # 建立 原始坐标 -> 类ID 的映射字典
    coord_to_cluster = dict(zip(unique_coords, cluster_ids))
    mapped_clusters = series.map(coord_to_cluster)
    # 3. 找出每个类中频数最高的‘代表坐标’，让大家认祖归宗
    cluster_modes = series.groupby(mapped_clusters).agg(lambda x: x.value_counts().index[0])
    # 返回每个样本被平滑/容忍合并后的新坐标
    return mapped_clusters.map(cluster_modes)


# def check_outlier(storepdf,there,refname):
#     # print(storepdf)
#     starts = storepdf["smoothed_start"].values
#     ends = storepdf["smoothed_end"].values
#     g_min, g_max = int(np.min(starts)), int(np.max(ends))
#     genome_length = g_max - g_min + 1
#     # 2. 差分累加：精确计算每个碱基位置的真实 Coverage
#     diff_array = np.zeros(genome_length + 1, dtype=int)
#     for s, e in zip(starts, ends):
#         diff_array[s - g_min] += 1
#         diff_array[e - g_min] -= 1
#     base_coverage = np.cumsum(diff_array[:-1])
#     # 3. 寻找大部队（n >= 5）的安全核心边界
#     # 撞到第一堵支持度 >= 5 的墙，即为核心区的起点和终点
#     # print(base_coverage)
#     hit_idx = np.where(base_coverage >= there)[0]
#     if len(hit_idx) == 0:
#         # print(f"⚠️ 本区间无任何位置覆盖度≥{there}，全部判定为离群")
#         return list(set(list(storepdf[1])) - set(refname))
#     left_barrier_idx = np.where(base_coverage >= there)[0][0]
#     right_barrier_idx = np.where(base_coverage >= there)[0][-1]
#     safe_start_coord = g_min + left_barrier_idx
#     safe_end_coord = g_min + right_barrier_idx+1
#     # print(f"🔒 识别完成！核心高频区域为: {safe_start_coord} 至 {safe_end_coord}")
#     # 4. 【核心逻辑】只要样本与“非核心区域”有任何交集，即判定为 outlier
#     # 满足以下任意一个条件，说明样本必定踩到了 n < 5 的稀疏地带：
#     # 条件1: 样本起点比核心起点还要靠左 (踩了左边非核心)
#     # 条件2: 样本终点比核心终点还要靠右 (踩了右边非核心)
#     is_outlier = (storepdf["smoothed_start"] < safe_start_coord) | (
#         storepdf["smoothed_end"] > safe_end_coord
#     )
#     # 5. 分流数据
#     outliers = storepdf[is_outlier]
#     clean_pdf = storepdf[~is_outlier]
#     # print(f"🚨 踩到非核心区域（有交集）的离群样本数: {len(outliers)}")
#     # print(f"✅ 完全锁在核心高频区域内部的正常样本数: {len(clean_pdf)}")
#     return list(outliers[1])




def check_outlier(storepdf, there, refname):
    if there <= 0:
        return []  # Zero support threshold disables low-support outlier rejection.
    # 1. 直接提取为 NumPy 数组
    starts = storepdf["smoothed_start"].to_numpy()
    ends = storepdf["smoothed_end"].to_numpy()
    # 样本总数不足 threshold，全部判定为离群
    if len(starts) < there:
        return list(set(storepdf[1]) - set(refname))
    # 2. 核心边界极速确定（只需对区间端点排序，耗时小于 0.1ms）
    # 第 there 个起点即为左边界
    safe_start_coord = np.partition(starts, there - 1)[there - 1]
    # 倒数第 there 个终点即为右边界
    safe_end_coord = np.partition(ends, -there)[-there]
    # 3. 极速向量化筛选离群样本
    is_outlier = (starts < safe_start_coord) | (ends > safe_end_coord)
    # 4. 返回离群样本名
    return storepdf.loc[is_outlier, 1].tolist()


## 生成所有相关的需要考虑的
def check_lef_rig(df,start,end):
    left_idx = df.query(f"start < {start}").groupby('prefix')['end'].idxmax()
    right_idx = df.query(f"end > {end}").groupby('prefix')['start'].idxmin()
    overlap_df = df.query(f"start < {end} and end > {start}")
    idx_df = pd.concat([left_idx, right_idx], axis=1, keys=['left_idx', 'right_idx'])
    idx_df_filter =idx_df.dropna()
    if len(idx_df_filter)!=0:
        # 1. 确保索引是整型 (避免 float 导致 loc 报错)
        left_keys = idx_df_filter['left_idx'].astype(int)
        right_keys = idx_df_filter['right_idx'].astype(int)
    else:
        left_keys=[]
        right_keys=[]
    all_keys = list(set(left_keys) | set(right_keys) |set(overlap_df.index))
    return list(df.loc[all_keys]['sam_name'])





# def para_spli_process_item(item):
#     DELSAM=[]
#     reg_lar_lis=new_group_dict[item]
#     allnodesetsub = {
#     str(i) for reg in reg_lar_lis for i in group_dict.get(reg, [])
#     }
#     # print(f"自动观测到的断层阈值: {cutoff}")
#     # print(f"过滤掉的超级离群值数量: {len(s[s >= cutoff])}")
#     # print(f"被过滤掉的值有: {s[s >= cutoff].tolist()}")
#     # # cutoff = max(max(ref_mark)*10,storepdf[1].quantile(0.9) * 10)
#     # stat_df = storepdf[storepdf[1] > cutoff]
#     # if len(stat_df)<=int(args.f):
#     #     DELSAM=list(stat_df[2])
#     # else:
#     #     DELSAM=[]
#     print(DELSAM)
#     ####2.对所有结果进行迭代计算 生成完整子图
#     mark_s_e=[]
#     numbersset = set(allnodesetsub)
#     numbersset_up=numbersset.copy()
#     while True:  ##不断循环知道所加入的节点数量不再增加
#         # print(numbersset)
#         nodes_arr = np.array(list(numbersset))
#         storep=[]
#         old_len = len(numbersset)
#         for sam in chrpathsam:
#             if sam in DELSAM:
#                 continue
#             if not aldicmultinodeset[sam] & numbersset:
#                 continue
#             # print(x)
#             # print(sam)
#             # pa=aldicmultipath[sam]
#             samno=aldicmulti[sam]
#             samno_get = np.vectorize(lambda x: samno.get(x, None), otypes=[object])
#             # 批量获取所有 node 对应的 sampos 数组
#             sampos_arr = samno_get(nodes_arr)
#             s = pd.Series(sampos_arr)
#             # 2. 一句话完成：炸开多值 -> 扔掉 None -> 计算极值
#             # explode() 会把 Index([18415, 183141]) 拆成两行独立的数字
#             flattened_series = s.explode().dropna()
#             # if flattened_series.empty:
#             #     print(f"为空！！！！！！！！！！！！！！！{sam},{item}")
#             fro=min(flattened_series)
#             to=max(flattened_series)
#             sanoden=aldicmultinode[sam][int(fro):(int(to)+1)]
#             if sam in ref_name:
#                 mark_s_e.append([start_dict[sanoden[0]],end_dict[sanoden[-1]]])
#             numbersset_up.update(set(sanoden))
#             # print(len(numbersset))
#             nd_ori = pd.DataFrame({'nd': sanoden, 'ndori': aldicmultiori[sam][int(fro):(int(to)+1)]})
#             nd_ori['ndori'] = nd_ori['ndori'] .replace({'-': '-,', '+': '+,'})
#             nd_ori['mer']=nd_ori['nd']+nd_ori['ndori']
#             path=''.join(nd_ori['mer'].astype(str))
#             key=item+"@"+sam
#             storep.append([len(sanoden),key,path,"*",item,sam.split("@")[1],sam.split("@")[2],sam.split("@")[1]+"_"+sam.split("@")[2]])
#         new_len = len(numbersset_up)
#         numbersset=numbersset_up.copy()
#         min_val = min(row[0] for row in mark_s_e)  # 提取每一行的第1个元素取最小值
#         max_val = max(row[1] for row in mark_s_e)  # 提取每一行的第2个元素取最大值
#         if new_len == old_len:
#             print(f"{item} 集合稳定，停止循环。最终节点总数：{new_len}, 最终位置为 {min_val}  {max_val}")
#             break
#         else:
#             print(f"{item} 本轮新增 {new_len - old_len} 个节点，进入下一轮迭代")
#         pathdf=pd.DataFrame(storep)
#         pathdf.to_csv(item+".path.dou.bef", sep="\t", index=False, header=False)  
#     return None






def para_spli_process_item(item):
    print(item)
    DELSAM=[]
    reg_lar_lis=new_group_dict[item]
    allnodesetsub = {
    str(i) for reg in reg_lar_lis for i in group_dict.get(reg, [])
    }
    numbersset = set(allnodesetsub)
    numbersset_up=numbersset.copy()
    al_sta_lis=[]
    iterid=0
    reg=item
    al_sta=[]
    start, end = map(int, reg.split(":")[1].split("-"))
    ## 第二层循环  ##不断循环知道所加入的节点数量不再增加
    while True:
        choose_path=check_lef_rig(conti_path_n,start,end)
        DELSAM=[]
        iterid=iterid+1
        storep=[]
        storep1={}
        old_len = len(numbersset)
        nodes_arr = np.array(list(numbersset))
        nodes_arr_int = nodes_arr.astype(np.int32)
        sort_idx = np.argsort(nodes_arr_int)
        sorted_nodes = nodes_arr_int[sort_idx]
        numbersset_up_candi={}
        if choose_path==None: ### 只保存ref的结果就好
            samno_get = np.vectorize(lambda x: aldicmulti[ref_name[0]].get(x, None), otypes=[object])
            sampos_arr = samno_get(nodes_arr)
            s = pd.Series(sampos_arr)
            flattened_series = s.explode().dropna()
            tmp = flattened_series.tolist() 
            fro=min(tmp)
            to=max(tmp)
            sanoden=aldicmultinode[ref_name[0]][int(fro):(int(to)+1)]
            nd_ori = pd.DataFrame({'nd': sanoden, 'ndori': aldicmultiori[ref_name[0]][int(fro):(int(to)+1)]})
            nd_ori['ndori'] = nd_ori['ndori'] .replace({'-': '-,', '+': '+,'})
            nd_ori['mer']=nd_ori['nd']+nd_ori['ndori']
            path=''.join(nd_ori['mer'].astype(str))
            key=reg+"@"+ref_name[0]+"@"+"FILT"
            save_p=[key]
            subsam=ref_name[0]
            storep1[key]=[len(sanoden),key,path,"*",reg,subsam.split("@")[1],subsam.split("@")[2],subsam.split("@")[1]+"_"+subsam.split("@")[2]]
            break
        #### 第三层循环 不同的contig
        for contig in prefix_dict.keys():
            # print(contig)
            # if contig in DELSAM:
            #     continue
            #### 第四层循环 循环每个contig下的路径
            sub_dict=[]
            sub_dict1=[]
            for contig_path in prefix_dict[contig]:
                if "@".join(contig_path.split("@")[1:]) not in choose_path:
                    continue
                # samno_get = np.vectorize(lambda x: aldicmulti[contig_path].get(x, None), otypes=[object])
                # sampos_arr = samno_get(nodes_arr)
                # s = pd.Series(sampos_arr)
                insert_pos = np.searchsorted(sorted_nodes, aldicmultinode_int[contig_path])
                insert_pos = np.clip(insert_pos, 0, len(sorted_nodes) - 1)
                matched_mask = (sorted_nodes[insert_pos] == aldicmultinode_int[contig_path])
                # 获取交集在原 nodes_arr 中的真实索引位置
                path_hit_idx = np.nonzero(matched_mask)[0] # 对应 path_nodes 内部的索引
                tmp =path_hit_idx.tolist()
                # flattened_series = s.explode().dropna()
                # tmp = flattened_series.tolist()
                if tmp!=[]:
                    fro=min(tmp)
                    to=max(tmp)
                    #sanoden=aldicmultinode[contig_path][int(fro):(int(to)+1)]
                    # if [start_dict[x] for x in sanoden if x in start_dict]!=[]:
                    #     sub_s=min(start_dict[x] for x in sanoden if x in start_dict)
                    # else:
                    #     sub_s = float('inf')
                    # if [end_dict[x] for x in sanoden if x in end_dict]!=[]:
                    #     sub_e=max(end_dict[x] for x in sanoden if x in end_dict)
                    # else:
                    #     sub_e=0
                    sanoden = aldicmultinode_int[contig_path][int(fro):(int(to) + 1)]
                    safe_sanoden = np.where(sanoden < len(start_lookup), sanoden, 0)
                    if len(sanoden) > 0:
                        # 1. 批量映射并求最小值/最大值 (微秒级)
                        min_val = np.min(start_lookup[safe_sanoden])
                        max_val = np.max(end_lookup[safe_sanoden])
                        # 2. 还原边界默认值
                        sub_s = min_val if min_val != np.inf else float('inf')
                        sub_e = max_val if max_val != -np.inf else 0
                    else:
                        sub_s = float('inf')
                        sub_e = 0
                else:
                    sub_s = float('inf')
                    sub_e=0
                    fro=0
                    to=0
                # print([sub_s,sub_e])
                if contig_path not in ref_name:
                    startsam=np.searchsorted(inter_aldic_start[contig_path], min(sub_s,start))
                    if startsam==0: ##所以相当于是忽略了边界因素？还没想清楚
                        startsam=0
                    if startsam==len(inter_aldic_start[contig_path]):
                        startsam=len(inter_aldic_start[contig_path])-1
                    endsam=np.searchsorted(inter_aldic_end[contig_path], max(sub_e,end))
                    if endsam==0:
                        endsam=0
                    if endsam==len(inter_aldic_end[contig_path]):
                        endsam=len(inter_aldic_end[contig_path])-1
                    spos=inter_aldic_start[contig_path][startsam]
                    epos=inter_aldic_start[contig_path][endsam]
                    # print([spos,start_end_dict[epos]])
                    # print(al_contig_pos_dict[sam_n])
                    ADD_s=pos_start_dict[spos]
                    ADD_e=pos_start_dict[epos]
                    f=lambda x:x.min() if hasattr(x,"min") and len(x)>1 else x
                    n_s,n_e=f(aldicmulti[contig_path][ADD_s]),f(aldicmulti[contig_path][ADD_e])
                    tmp += [n_s, n_e]
                    if startsam==endsam:
                        al_lef_rig="YES"
                    sub_dict.append([contig_path,sub_s,sub_e,spos,start_end_dict[epos],fro,to,n_s,n_e]) # al_contig_pos_dict[sam_n][0],al_contig_pos_dict[sam_n][1]
                else:
                    sub_dict.append([contig_path,sub_s,sub_e,start,end,fro,to,0,0]) # al_contig_pos_dict[sam_n][0],al_contig_pos_dict[sam_n][1]
                ## sub_s sub_e 为query对应节点的start和end， spos和epos为找到最近的ref对应的start和end,
                ## 上面是两种类型 如果节点没有交集的话 就只能使用第二种方法才能获取
                ## fro 和 to为类型1对应的在que上的位置
                ## n_s和n_e为类型2对应的在que上的位置
                ## 后面的为当前contig的整体的位置
                fro=min(tmp)
                to=max(tmp)
                sanoden=aldicmultinode[contig_path][int(fro):(int(to)+1)]
                s_oris = aldicmultiori[contig_path][int(fro):(int(to)+1)] # 假设原始方向数组在这里
                path = "".join(f"{node}{ori}," for node, ori in zip(sanoden, s_oris))
                key=reg+"@"+contig_path+"@"+"FILT"
                storep1[key]=[len(sanoden),key,path,"*",reg,contig_path.split("@")[1],contig_path.split("@")[2],contig_path.split("@")[1]+"_"+contig_path.split("@")[2]]
                #storep1.append([len(sanoden),key,path,"*",reg,contig_path.split("@")[1],contig_path.split("@")[2],contig_path.split("@")[1]+"_"+contig_path.split("@")[2]])
                numbersset_up_candi[contig_path]=set(sanoden)
                if contig_path not in ref_name:
                    sub_dict1.append([contig_path,min(sub_s,spos),max(sub_e,start_end_dict[epos]),min(tmp),max(tmp)]) #al_contig_pos_dict[sam_n][0],al_contig_pos_dict[sam_n][1]
                else:
                    sub_dict1.append([contig_path,min(sub_s,start),max(sub_e,end),min(tmp),max(tmp)]) #al_contig_pos_dict[sam_n][0],al_contig_pos_dict[sam_n][1]
            # if contig_path in ref_name:
            #     mark_s_e.append([start_dict[sanoden[0]],end_dict[sanoden[-1]]])
            sub_dict1df=pd.DataFrame(sub_dict1)
            # print(sub_dict1df)
            if len(sub_dict1df)==0:
                continue
            ### 重新更新一下结果 因为有一些区域是断开为两条路径的
            subs_lis=[]
            sube_lis=[]
            if len(sub_dict1df)>=2:
                for idx, subsam in enumerate(list(sub_dict1df[0])):
                    if idx == 0:
                        fro=sub_dict1df.loc[0,3]
                        to=len(aldicmultinode[subsam])
                    elif idx == len(sub_dict1df[0]) - 1:
                        fro=0
                        to=sub_dict1df.loc[idx,4]
                    else:
                        fro=0
                        to=len(aldicmultinode[subsam])
                    sanoden=aldicmultinode[subsam][int(fro):(int(to)+1)]  
                    s_oris = aldicmultiori[subsam][int(fro):(int(to)+1)] # 假设原始方向数组在这里
                    path = "".join(f"{node}{ori}," for node, ori in zip(sanoden, s_oris))
                    # nd_ori = pd.DataFrame({'nd': sanoden, 'ndori': aldicmultiori[subsam][int(fro):(int(to)+1)]})
                    # nd_ori['ndori'] = nd_ori['ndori'] .replace({'-': '-,', '+': '+,'})
                    # nd_ori['mer']=nd_ori['nd']+nd_ori['ndori']
                    # path=''.join(nd_ori['mer'].astype(str))
                    key=reg+"@"+subsam+"@"+"FILT"
                    storep1[key]=[len(sanoden),key,path,"*",reg,subsam.split("@")[1],subsam.split("@")[2],subsam.split("@")[1]+"_"+subsam.split("@")[2]]
                    numbersset_up_candi[subsam]=set(sanoden)
                    sanoden=aldicmultinode_int[subsam][int(fro):(int(to)+1)]  
                    safe_sanoden = np.where(sanoden < len(start_lookup), sanoden, 0)
                    sub_s = np.min(start_lookup[safe_sanoden])
                    sub_e = np.max(end_lookup[safe_sanoden])
                    # sub_s=min(start_dict[x] for x in sanoden if x in start_dict)
                    # sub_e=max(end_dict[x] for x in sanoden if x in end_dict)
                    subs_lis.append(sub_s)
                    sube_lis.append(sub_e)
                reg_s=min(subs_lis)
                reg_e=max(sube_lis)
            else:
                fro=sub_dict1df.loc[0,3]
                to=sub_dict1df.loc[0,4]
                subsam=sub_dict1df.loc[0,0]
                sanoden=aldicmultinode_int[subsam][int(fro):(int(to)+1)]  
                safe_sanoden = np.where(sanoden < len(start_lookup), sanoden, 0)
                reg_s = np.min(start_lookup[safe_sanoden])
                reg_e = np.max(end_lookup[safe_sanoden])
            storep.append([reg,contig,reg_s,reg_e]) 
        storepdf = pd.DataFrame(storep)
        storepdf['smoothed_start'] = cluster_breakpoints(storepdf[2], v_tolerance=500000)
        storepdf['smoothed_end'] = cluster_breakpoints(storepdf[3], v_tolerance=500000)
        invalid_mask = storepdf['smoothed_start'] >= storepdf['smoothed_end']
        storepdf.loc[invalid_mask, 'smoothed_end'] = storepdf.loc[invalid_mask, 3]
        storepdf.loc[invalid_mask, 'smoothed_start'] = storepdf.loc[invalid_mask, 2]
        # print(storepdf)
        # print(storep)
        DELSAM.extend(check_outlier(storepdf,int(args.f),ref_name1)) ###大于2个样本支持的区域为可能的核心区域 ## 这里之前想做的其实是希望APG取6 HPRC取5 但是这里好像是按照contig水平来做的不是按照样本的频率做的 所以可能会有问题 另外有一些样本如果没有被完全比对上 我也会过滤掉那些样本 再路径的结果中并不会存在
        ## 改成10吧 这里希望让左右容忍高一点的同时 去掉一些真正离群的样本
        save_p=[]
        for sam in numbersset_up_candi.keys():
            if "@".join(sam.split("@")[1:4]) not in DELSAM:
                numbersset_up.update(numbersset_up_candi[sam])
                save_p.append(reg+"@"+sam+"@FILT")
        start=min(start_dict[x] for x in numbersset_up if x in start_dict)
        end=max(end_dict[x] for x in numbersset_up if x in end_dict)
        new_len = len(numbersset_up)
        numbersset=numbersset_up.copy()
        if new_len == old_len:
            print(f"{reg} 集合稳定，停止循环。最终节点总数：{new_len}")
            break
        else:
            print(f"{reg} 本轮新增 {new_len - old_len} 个节点，进入下一轮迭代")  
    pathdf=pd.DataFrame(list(map(storep1.get, save_p)))
    pathdf.to_csv("./spli_out_PATH/"+reg+".path.dou.bef", sep="\t", index=False, header=False)  
    min_val = start # 提取每一行的第1个元素取最小值
    max_val = end # 提取每一行的第2个元素取最大值     
    # CONCLUDE=0
    # for reg_now in reg_status:
    #     parts = reg_now.split(':')[-1].split('-')
    #     start, end = int(parts[0]), int(parts[1])
    #     if start >= min_val and end <= max_val:
    #         # print(f"{reg_now} 被完全包含在 {reg}中")
    #         reg_status[reg_now] = reg  # 完全包含，状态更新为 PASS
    #         CONCLUDE=CONCLUDE+1
    al_sta.append([reg,min_val,max_val,",".join(DELSAM)])
    return al_sta

import os
rows_al = []
for itemb in large_keys:
    val_list = list(group_dict1[itemb])
    df = pd.DataFrame(val_list, columns=[0])
    split_df = df[0].str.rsplit(":", n=1, expand=True)
    split_df.columns = ["chr_prefix", "range_str"]
    pos_df = split_df["range_str"].str.split("-", expand=True)
    orig_start = pos_df[0].astype(int)
    orig_end = pos_df[1].astype(int)
    start=min(orig_start)
    end=max(orig_end)
    #start, end = map(int, itemb.rsplit(":", 1)[1].split("-"))
    if end-start<2000000:
        continue
    out_path = f"./spli_out_PATH/{itemb}.cor.map"
    if os.path.exists(out_path):
        print("exists")
        continue
    print(itemb)
    subpath=args.pathdir+itemb+".path.dou.bef"  ##"./PATH/" ##subpath="/home/jmhan/project/APG_v1/run_decom/run/02_index_construction/bub/chr16/"+item+".path.dou.bef"
    val_list = list(group_dict1[itemb])
    aldicmultinodeset=defaultdict(list)
    aldicmulti_upnode = defaultdict(list)
    aldicmulti = defaultdict(list)
    # aldicmultipath=defaultdict(list)
    aldicmultinode = defaultdict(list)
    aldicmultinode_int = defaultdict(lambda: np.array([], dtype=np.int32))
    aldicmultiori = defaultdict(list)
    inter_aldic= defaultdict(list)
    inter_aldic_pos= defaultdict(list)
    inter_aldic_start= defaultdict(list)
    inter_aldic_end= defaultdict(list)
    with open(subpath, 'r') as f:
        lines = f.readlines()
    for line in lines:
        line_list = line.strip().split('\t')
        pa=line_list[2]
        samname=line_list[1]
        # print(samname)
        nodelist = pa.replace('+', ' ').replace(',', ' ').replace('-', ' ').split()
        s = pd.Series(nodelist)
        is_dup = s.duplicated(keep=False)
        non_dup_dict = s[~is_dup].to_dict()
        non_dup_dict = {v: k for k, v in non_dup_dict.items()}
        dup_series = s[is_dup]
        dup_dict = dup_series.index.groupby(dup_series)
        nodelistdict = {**non_dup_dict, **dup_dict}
        # nodelistdict = {value: index for index, value in enumerate(nodelist)}
        aldicmulti[samname] = nodelistdict
        # aldicmultipath[samname] = pa
        orilis=re.findall(r'[+-]',pa)
        nodelis=re.findall(r'\d+', pa)
        aldicmultiori[samname]=orilis
        aldicmultinode[samname]=nodelis
        aldicmultinode_int[samname]=np.array(nodelis, dtype=np.int32)
        aldicmultinodeset[samname]=set(nodelis)
    chrpathsam=list(aldicmultinode.keys())
    chrpathsam_n = [x.split('@', 1)[1] for x in chrpathsam]
    conti_path_n=conti_path[conti_path['sam_name'].isin(chrpathsam_n)]
    prefix_dict = {
        k: sorted(v['val'].tolist(), key=lambda x: int(x.split('@')[-2]))
        for k, v in pd.DataFrame(chrpathsam, columns=['val']).groupby(
            pd.DataFrame(chrpathsam, columns=['val'])['val'].str.split('@').str[1:4].str.join('@')
        )
    }
    ref_name = list(filter(lambda x: args.n in str(x), chrpathsam)) ##"CHM13v2@0@"
    if len(ref_name)==0:
        continue
    for sam in chrpathsam:
        if sam not in ref_name:
            # print(sam)
            inter_aldic[sam]=aldicmultinodeset[sam] & aldicmultinodeset[ref_name[0]]
            keys = inter_aldic[sam]
            if len(keys)==0:
                continue
            starts = list(map(start_dict.get, keys))
            ends = list(map(end_dict.get, keys))
            min_s = min(starts)
            max_e = max(ends)
            inter_aldic_pos[sam]=[min_s,max_e]
            inter_aldic_start[sam]=np.sort(np.fromiter(starts,dtype=int))
            inter_aldic_end[sam]=np.sort(np.fromiter(ends,dtype=int))
    ref_name1 = list(filter(lambda x: args.n in str(x), prefix_dict.keys())) ##"CHM13v2@0@"
    candi_dict={}
    cor_dict={}
    # bin_size = 2000000
    # bin_index = orig_start // bin_size
    # group_start = bin_index * bin_size
    # group_end = (bin_index + 1) * bin_size
    # result_df = pd.DataFrame(
    #     {
    #         "original_region": df[0],
    #         "chr": split_df["chr_prefix"],  # 严格保留冒号前的完整内容
    #         "orig_start": orig_start,
    #         "orig_end": orig_end,
    #         "group_start": group_start,
    #         "group_end": group_end,
    #     }
    # )
    bin_size = 2000000
    # 1. 基础算组
    bin_index = orig_start // bin_size
    raw_group_start = bin_index * bin_size
    raw_group_end = (bin_index + 1) * bin_size
    # 2. 按染色体获取最小起始值与最大终止值
    chr_min = orig_start.groupby(split_df["chr_prefix"]).transform("min")
    chr_max = orig_end.groupby(split_df["chr_prefix"]).transform("max")
    # 3. 限制边界：
    # - group_start 取计算值与最小起始值的【最大者】（仅第一组 0 会被替换为 1，后续 2000000、4000000 等保持不变）
    # - group_end 取计算值与最大终止值的【最小者】（仅最后一组 6000000 会被截断为实际最大值）
    group_start = np.maximum(raw_group_start, chr_min)
    group_end = np.minimum(raw_group_end, chr_max)
    result_df = pd.DataFrame(
        {
            "original_region": df[0],
            "chr": split_df["chr_prefix"],
            "orig_start": orig_start,
            "orig_end": orig_end,
            "group_start": group_start,
            "group_end": group_end,
        }
    )
    result_df["new_group"] = (
        result_df["chr"]
        + ":"
        + result_df["group_start"].astype(str)
        + "-"
        + result_df["group_end"].astype(str)
    )
    new_group_dict = (
        result_df.groupby("new_group")["original_region"].apply(list).to_dict()
    )
    with mp.Pool(processes=int(args.threads)) as pool:
    # print("E")
        results = pool.map(para_spli_process_item, set(new_group_dict.keys()))
    rows = []
    for d in results:
        rows.extend(d)
    x = pd.DataFrame(rows)
    x.to_csv("./spli_out_PATH/"+itemb+".STA.END", sep="\t", index=False, header=False)   
    result_df[['original_region','new_group']].to_csv("./spli_out_PATH/"+itemb+".cor.map", sep="\t", index=False, header=False)  