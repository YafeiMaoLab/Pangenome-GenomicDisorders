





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
parser.add_argument('--f', help='filter parameter')
parser.add_argument('--n', help='note the ref')
parser.add_argument('--c', help='chromosome')
parser.add_argument('--l', help='link file ')
parser.add_argument('--inipath', help='link file ')
parser.add_argument('--cen', help='centromere region')
parser.add_argument('--filt', help='centromere region')
parser.add_argument('--sam', help='link file ')


args = parser.parse_args()
path_dir=args.inipath

sam_al_lis=[]
if args.sam:
    with open(args.sam) as f: 
        for line in f:
            if line.strip():
                p=line.split()
                sam_al_lis.append(p[0])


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

sdpa=pd.read_csv("./GFA/Sregional.node",sep="\t",header=None)

cen_df = pd.read_csv(args.cen, sep=r"\s+", header=None, names=range(4), engine="python")
cen_s=list(cen_df[cen_df[0]==args.c][1])[0]
cen_e=list(cen_df[cen_df[0]==args.c][2])[0]
def parse_pos(s):
    m = re.search(r":(\d+)-(\d+)", s)
    return int(m.group(1)), int(m.group(2))

mask = sdpa[2].apply(lambda x: (lambda s,e: s < cen_e and e > cen_s)(*parse_pos(x)))

sdpa = sdpa[~mask]
dellis=[]
if args.filt and os.path.exists(args.filt):
    with open(args.filt) as f:
        for line in f:
            if line.strip():
                p=line.split()
                dellis.append(f"{p[0]}:{p[1]}-{p[2]}")
if dellis:
    sdpa = sdpa[~sdpa[2].isin(dellis)]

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













def cluster_breakpoints(series, v_tolerance=300):
    unique_coords = np.sort(series.unique())
    coord_diffs = np.diff(unique_coords)
    cluster_ids = np.concatenate(([0], np.cumsum(coord_diffs > v_tolerance)))
    coord_to_cluster = dict(zip(unique_coords, cluster_ids))
    mapped_clusters = series.map(coord_to_cluster)
    cluster_modes = series.groupby(mapped_clusters).agg(lambda x: x.value_counts().index[0])
    return mapped_clusters.map(cluster_modes)


def check_outlier(storepdf,there,refname):
    starts = storepdf["smoothed_start"].values
    ends = storepdf["smoothed_end"].values
    g_min, g_max = int(np.min(starts)), int(np.max(ends))
    genome_length = g_max - g_min + 1
    diff_array = np.zeros(genome_length + 1, dtype=int)
    for s, e in zip(starts, ends):
        diff_array[s - g_min] += 1
        diff_array[e - g_min] -= 1
    base_coverage = np.cumsum(diff_array[:-1])
    hit_idx = np.where(base_coverage >= there)[0]
    if len(hit_idx) == 0:
        return list(set(list(storepdf[1])) - set(refname))
    left_barrier_idx = np.where(base_coverage >= there)[0][0]
    right_barrier_idx = np.where(base_coverage >= there)[0][-1]
    safe_start_coord = g_min + left_barrier_idx
    safe_end_coord = g_min + right_barrier_idx+1
    is_outlier = (storepdf["smoothed_start"] < safe_start_coord) | (
        storepdf["smoothed_end"] > safe_end_coord
    )
    outliers = storepdf[is_outlier]
    clean_pdf = storepdf[~is_outlier]
    return list(outliers[1])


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



def check_lef_rig1(df,start,end):
    left_idx = df.query(f"start < {start}").groupby('prefix')['end'].idxmax()
    right_idx = df.query(f"end > {end}").groupby('prefix')['start'].idxmin()
    idx_df = pd.concat([left_idx, right_idx], axis=1, keys=['left_idx', 'right_idx'])
    idx_df_filter =idx_df.dropna()
    if len(idx_df_filter)==0:
        return None
    left_keys = idx_df_filter['left_idx'].astype(int)
    right_keys = idx_df_filter['right_idx'].astype(int)
    all_keys = list(set(left_keys) | set(right_keys))
    return list(df.loc[all_keys]['prefix'])



def process_item(itemb,pattern):
    subpath=path_dir+itemb+".path.dou.bef"
    val_list = list(group_dict1[itemb])
    aldicmultinodeset=defaultdict(list)
    aldicmulti_upnode = defaultdict(list)
    aldicmulti = defaultdict(list)
    aldicmultinode = defaultdict(list)
    aldicmultiori = defaultdict(list)
    inter_aldic= defaultdict(list)
    inter_aldic_pos= defaultdict(list)
    inter_aldic_start= defaultdict(list)
    inter_aldic_end= defaultdict(list)
    with open(subpath, 'r') as f:
        lines = f.readlines()
    for line in lines:
        line_list = line.strip().split('\t')
        print(line_list[7])
        if len(sam_al_lis)>0:
            if line_list[7] not in sam_al_lis:
                continue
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
        return None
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
    tmp = sorted(small_dict[itemb])
    random.Random(42).shuffle(tmp)
    alreg = tmp
    al_sta=[]
    reg_status = {reg: "keep" for reg in alreg}
    for reg in alreg:
        ref_mark=[]
        start, end = map(int, reg.split(":")[1].split("-"))
        if reg_status[reg]!="keep":
            continue
        allnodesetsub = {str(i) for i in group_dict.get(reg, [])}
        numbers = allnodesetsub
        numbersset = set(allnodesetsub)
        numbersset_up=numbersset.copy()
        al_sta_lis=[]
        iterid=0
        while True:
            choose_path=check_lef_rig(conti_path_n,start,end)
            DELSAM=[]
            iterid=iterid+1
            storep=[]
            storep1={}
            old_len = len(numbersset)
            nodes_arr = np.array(list(numbersset))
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
                    samno_get = np.vectorize(lambda x: aldicmulti[contig_path].get(x, None), otypes=[object])
                    sampos_arr = samno_get(nodes_arr)
                    s = pd.Series(sampos_arr)
                    flattened_series = s.explode().dropna()
                    tmp = flattened_series.tolist()
                    if tmp!=[]:
                        fro=min(tmp)
                        to=max(tmp)
                        sanoden=aldicmultinode[contig_path][int(fro):(int(to)+1)]
                        if [start_dict[x] for x in sanoden if x in start_dict]!=[]:
                            sub_s=min(start_dict[x] for x in sanoden if x in start_dict)
                        else:
                            sub_s = float('inf')
                        if [end_dict[x] for x in sanoden if x in end_dict]!=[]:
                            sub_e=max(end_dict[x] for x in sanoden if x in end_dict)
                        else:
                            sub_e=0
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
                    nd_ori = pd.DataFrame({'nd': sanoden, 'ndori': aldicmultiori[contig_path][int(fro):(int(to)+1)]})
                    nd_ori['ndori'] = nd_ori['ndori'] .replace({'-': '-,', '+': '+,'})
                    nd_ori['mer']=nd_ori['nd']+nd_ori['ndori']
                    path=''.join(nd_ori['mer'].astype(str))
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
                        nd_ori = pd.DataFrame({'nd': sanoden, 'ndori': aldicmultiori[subsam][int(fro):(int(to)+1)]})
                        nd_ori['ndori'] = nd_ori['ndori'] .replace({'-': '-,', '+': '+,'})
                        nd_ori['mer']=nd_ori['nd']+nd_ori['ndori']
                        path=''.join(nd_ori['mer'].astype(str))
                        key=reg+"@"+subsam+"@"+"FILT"
                        storep1[key]=[len(sanoden),key,path,"*",reg,subsam.split("@")[1],subsam.split("@")[2],subsam.split("@")[1]+"_"+subsam.split("@")[2]]
                        numbersset_up_candi[subsam]=set(sanoden)
                        sub_s=min(start_dict[x] for x in sanoden if x in start_dict)
                        sub_e=max(end_dict[x] for x in sanoden if x in end_dict)
                        subs_lis.append(sub_s)
                        sube_lis.append(sub_e)
                    reg_s=min(subs_lis)
                    reg_e=max(sube_lis)
                else:
                    fro=sub_dict1df.loc[0,3]
                    to=sub_dict1df.loc[0,4]
                    subsam=sub_dict1df.loc[0,0]
                    sanoden=aldicmultinode[subsam][int(fro):(int(to)+1)]  
                    reg_s = min(start_dict[x] for x in sanoden if x in start_dict)
                    reg_e = max(end_dict[x] for x in sanoden if x in end_dict)
                storep.append([reg,contig,reg_s,reg_e]) 
                al_sta_lis.append([iterid,sam,reg_s,reg_e])
            storepdf = pd.DataFrame(storep)
            storepdf['smoothed_start'] = cluster_breakpoints(storepdf[2], v_tolerance=300)
            storepdf['smoothed_end'] = cluster_breakpoints(storepdf[3], v_tolerance=300)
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
                break
        pathdf=pd.DataFrame(list(map(storep1.get, save_p)))
        pathdf.to_csv("./filt_out_PATH/"+reg+".path.dou.bef", sep="\t", index=False, header=False)  
        min_val = start
        max_val = end
        CONCLUDE=0
        for reg_now in reg_status:
            parts = reg_now.split(':')[-1].split('-')
            start, end = int(parts[0]), int(parts[1])
            if start >= min_val and end <= max_val:
                reg_status[reg_now] = reg
                CONCLUDE=CONCLUDE+1
        al_sta.append([reg,min_val,max_val,",".join(DELSAM)])
        if pattern=="check":
            return [reg,min_val,max_val,CONCLUDE]
    return al_sta

from functools import partial
import traceback


def safe_wrapper(itemb, pattern):
    try:
        return process_item(itemb, pattern)
    except Exception as e:
        print(f"❌ [ERROR] Failed on itemb: {itemb}")
        traceback.print_exc()
        raise RuntimeError(f"item {itemb} failed") from e

pattern_val = "no_check"
items = list(set(small_dict.keys()))


func = partial(safe_wrapper, pattern=pattern_val)

results = []
with mp.Pool(processes=int(args.threads)) as pool:
    for res in pool.imap_unordered(func, items, chunksize=1):
        if res is not None:
            results.append(res)








rows = []
for d in results:
    rows.extend(d)


x = pd.DataFrame(rows)
x.to_csv("STA.END", sep="\t", index=False, header=False)   