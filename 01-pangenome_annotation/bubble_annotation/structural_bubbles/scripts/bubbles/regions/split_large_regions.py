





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



if (not os.path.exists("Sregional.node")) or os.path.getsize("Sregional.node") == 0:
    open("path.txt", 'w').close()
    sys.exit(0)

import pandas as pd 
pos = pd.read_csv(args.refnode, sep='\t', header=None)
pos[3]=pos[3].astype(str)
start_dict = dict(zip(pos[3], pos[1]))
end_dict = dict(zip(pos[3], pos[2]))
pos_start_dict = dict(zip(pos[1], pos[3]))
start_end_dict = dict(zip(pos[1], pos[2]))


import numpy as np

max_id_start = max(int(k) for k in start_dict.keys()) if start_dict else 0
max_id_end = max(int(k) for k in end_dict.keys()) if end_dict else 0
max_node_id = max(max_id_start, max_id_end)

start_lookup = np.full(max_node_id + 1, np.inf, dtype=np.float64)
for k, v in start_dict.items():
    start_lookup[int(k)] = v

end_lookup = np.full(max_node_id + 1, -np.inf, dtype=np.float64)
for k, v in end_dict.items():
    end_lookup[int(k)] = v

start_lookup[0] = np.inf
end_lookup[0] = -np.inf

sdpa=pd.read_csv("./GFA/Sregional.node",sep="\t",header=None)



group_dict = sdpa.groupby(2)[1].apply(list).to_dict()

sdpa=sdpa[[2,3]].drop_duplicates()
group_dict1 = sdpa.groupby(3)[2].apply(list).to_dict()
large_keys = [key for key, value in group_dict1.items() if len(value) > 1000]
small_dict = {k: v for k, v in group_dict1.items() if k not in large_keys}

print(large_keys)


conti_al=args.l
CHR=args.c
conti_pathinit = pd.read_csv(conti_al, sep='\t', header=None)
conti_pathinit.columns=['chr','start','end','sam_name','prefix','contig_rev','path_rev','z','f']
print(CHR)
conti_path=conti_pathinit[conti_pathinit['chr']==CHR]
conti_path_dict = dict(zip(conti_path['sam_name'], conti_path[['chr', 'start', 'end']].values.tolist()))


def cluster_breakpoints(series, v_tolerance=100000):
    unique_coords = np.sort(series.unique())
    coord_diffs = np.diff(unique_coords)
    cluster_ids = np.concatenate(([0], np.cumsum(coord_diffs > v_tolerance)))
    coord_to_cluster = dict(zip(unique_coords, cluster_ids))
    mapped_clusters = series.map(coord_to_cluster)
    cluster_modes = series.groupby(mapped_clusters).agg(lambda x: x.value_counts().index[0])
    return mapped_clusters.map(cluster_modes)






def check_outlier(storepdf, there, refname):
    if there <= 0:
        return []
    starts = storepdf["smoothed_start"].to_numpy()
    ends = storepdf["smoothed_end"].to_numpy()
    if len(starts) < there:
        return list(set(storepdf[1]) - set(refname))
    safe_start_coord = np.partition(starts, there - 1)[there - 1]
    safe_end_coord = np.partition(ends, -there)[-there]
    is_outlier = (starts < safe_start_coord) | (ends > safe_end_coord)
    return storepdf.loc[is_outlier, 1].tolist()


def check_lef_rig(df,start,end):
    left_idx = df.query(f"start < {start}").groupby('prefix')['end'].idxmax()
    right_idx = df.query(f"end > {end}").groupby('prefix')['start'].idxmin()
    overlap_df = df.query(f"start < {end} and end > {start}")
    idx_df = pd.concat([left_idx, right_idx], axis=1, keys=['left_idx', 'right_idx'])
    idx_df_filter =idx_df.dropna()
    if len(idx_df_filter)!=0:
        left_keys = idx_df_filter['left_idx'].astype(int)
        right_keys = idx_df_filter['right_idx'].astype(int)
    else:
        left_keys=[]
        right_keys=[]
    all_keys = list(set(left_keys) | set(right_keys) |set(overlap_df.index))
    return list(df.loc[all_keys]['sam_name'])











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
        if choose_path==None:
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
        for contig in prefix_dict.keys():
            sub_dict=[]
            sub_dict1=[]
            for contig_path in prefix_dict[contig]:
                if "@".join(contig_path.split("@")[1:]) not in choose_path:
                    continue
                insert_pos = np.searchsorted(sorted_nodes, aldicmultinode_int[contig_path])
                insert_pos = np.clip(insert_pos, 0, len(sorted_nodes) - 1)
                matched_mask = (sorted_nodes[insert_pos] == aldicmultinode_int[contig_path])
                path_hit_idx = np.nonzero(matched_mask)[0]
                tmp =path_hit_idx.tolist()
                if tmp!=[]:
                    fro=min(tmp)
                    to=max(tmp)
                    sanoden = aldicmultinode_int[contig_path][int(fro):(int(to) + 1)]
                    safe_sanoden = np.where(sanoden < len(start_lookup), sanoden, 0)
                    if len(sanoden) > 0:
                        min_val = np.min(start_lookup[safe_sanoden])
                        max_val = np.max(end_lookup[safe_sanoden])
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
                if contig_path not in ref_name:
                    startsam=np.searchsorted(inter_aldic_start[contig_path], min(sub_s,start))
                    if startsam==0:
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
                    ADD_s=pos_start_dict[spos]
                    ADD_e=pos_start_dict[epos]
                    f=lambda x:x.min() if hasattr(x,"min") and len(x)>1 else x
                    n_s,n_e=f(aldicmulti[contig_path][ADD_s]),f(aldicmulti[contig_path][ADD_e])
                    tmp += [n_s, n_e]
                    if startsam==endsam:
                        al_lef_rig="YES"
                    sub_dict.append([contig_path,sub_s,sub_e,spos,start_end_dict[epos],fro,to,n_s,n_e])
                else:
                    sub_dict.append([contig_path,sub_s,sub_e,start,end,fro,to,0,0])
                fro=min(tmp)
                to=max(tmp)
                sanoden=aldicmultinode[contig_path][int(fro):(int(to)+1)]
                s_oris = aldicmultiori[contig_path][int(fro):(int(to)+1)]
                path = "".join(f"{node}{ori}," for node, ori in zip(sanoden, s_oris))
                key=reg+"@"+contig_path+"@"+"FILT"
                storep1[key]=[len(sanoden),key,path,"*",reg,contig_path.split("@")[1],contig_path.split("@")[2],contig_path.split("@")[1]+"_"+contig_path.split("@")[2]]
                numbersset_up_candi[contig_path]=set(sanoden)
                if contig_path not in ref_name:
                    sub_dict1.append([contig_path,min(sub_s,spos),max(sub_e,start_end_dict[epos]),min(tmp),max(tmp)])
                else:
                    sub_dict1.append([contig_path,min(sub_s,start),max(sub_e,end),min(tmp),max(tmp)])
            sub_dict1df=pd.DataFrame(sub_dict1)
            if len(sub_dict1df)==0:
                continue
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
                    s_oris = aldicmultiori[subsam][int(fro):(int(to)+1)]
                    path = "".join(f"{node}{ori}," for node, ori in zip(sanoden, s_oris))
                    key=reg+"@"+subsam+"@"+"FILT"
                    storep1[key]=[len(sanoden),key,path,"*",reg,subsam.split("@")[1],subsam.split("@")[2],subsam.split("@")[1]+"_"+subsam.split("@")[2]]
                    numbersset_up_candi[subsam]=set(sanoden)
                    sanoden=aldicmultinode_int[subsam][int(fro):(int(to)+1)]  
                    safe_sanoden = np.where(sanoden < len(start_lookup), sanoden, 0)
                    sub_s = np.min(start_lookup[safe_sanoden])
                    sub_e = np.max(end_lookup[safe_sanoden])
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
        DELSAM.extend(check_outlier(storepdf,int(args.f),ref_name1))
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
            print(f"{reg} has stabilized. Stopping iteration. Final node count: {new_len}")
            break
        else:
            print(f"{reg} added {new_len - old_len} nodes. Starting the next iteration.")  
    pathdf=pd.DataFrame(list(map(storep1.get, save_p)))
    pathdf.to_csv("./spli_out_PATH/"+reg+".path.dou.bef", sep="\t", index=False, header=False)  
    min_val = start
    max_val = end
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
    if end-start<2000000:
        continue
    out_path = f"./spli_out_PATH/{itemb}.cor.map"
    if os.path.exists(out_path):
        print("exists")
        continue
    print(itemb)
    subpath=args.pathdir+itemb+".path.dou.bef"
    val_list = list(group_dict1[itemb])
    aldicmultinodeset=defaultdict(list)
    aldicmulti_upnode = defaultdict(list)
    aldicmulti = defaultdict(list)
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
        nodelist = pa.replace('+', ' ').replace(',', ' ').replace('-', ' ').split()
        s = pd.Series(nodelist)
        is_dup = s.duplicated(keep=False)
        non_dup_dict = s[~is_dup].to_dict()
        non_dup_dict = {v: k for k, v in non_dup_dict.items()}
        dup_series = s[is_dup]
        dup_dict = dup_series.index.groupby(dup_series)
        nodelistdict = {**non_dup_dict, **dup_dict}
        aldicmulti[samname] = nodelistdict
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
    ref_name = list(filter(lambda x: args.n in str(x), chrpathsam))
    if len(ref_name)==0:
        continue
    for sam in chrpathsam:
        if sam not in ref_name:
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
    ref_name1 = list(filter(lambda x: args.n in str(x), prefix_dict.keys()))
    candi_dict={}
    cor_dict={}
    bin_size = 2000000
    bin_index = orig_start // bin_size
    raw_group_start = bin_index * bin_size
    raw_group_end = (bin_index + 1) * bin_size
    chr_min = orig_start.groupby(split_df["chr_prefix"]).transform("min")
    chr_max = orig_end.groupby(split_df["chr_prefix"]).transform("max")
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
        results = pool.map(para_spli_process_item, set(new_group_dict.keys()))
    rows = []
    for d in results:
        rows.extend(d)
    x = pd.DataFrame(rows)
    x.to_csv("./spli_out_PATH/"+itemb+".STA.END", sep="\t", index=False, header=False)   
    result_df[['original_region','new_group']].to_csv("./spli_out_PATH/"+itemb+".cor.map", sep="\t", index=False, header=False)  