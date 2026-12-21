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
parser.add_argument('--cen', help='centromere region')
parser.add_argument('--filt', help='centromere region')
parser.add_argument('--inipath', help='link file ')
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

print(sam_al_lis)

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


mi=list(sdpa[2])

group_dict = sdpa.groupby(2)[1].apply(list).to_dict()

sdpa=sdpa[[2,3]].drop_duplicates()
group_dict1 = sdpa.groupby(3)[2].apply(list).to_dict()
large_keys = [key for key, value in group_dict1.items() if len(value) > 1000]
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




def check_outlier(storepdf, there, refname):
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
    if len(idx_df_filter)==0:
        return None
    left_keys = idx_df_filter['left_idx'].astype(int)
    right_keys = idx_df_filter['right_idx'].astype(int)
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



def process_item(item,pattern):
    ref_name1 = [name for name in prefix_dict if name.startswith(args.n)]
    print(pattern)
    al_sta=[]
    storep1={}
    tmp = sorted(candi_dict[item])
    random.Random(42).shuffle(tmp)
    alreg = tmp
    reg_status = {reg: "keep" for reg in alreg}
    for reg in alreg:
        ref_mark=[]
        start, end = map(int, reg.split(":")[1].split("-"))
        if reg_status[reg]!="keep":
            continue
        print(reg)
        allnodesetsub = {str(i) for i in group_dict.get(reg, [])}
        numbers = allnodesetsub
        numbersset = set(allnodesetsub)
        numbersset_up=numbersset.copy()
        iterid=0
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
                key=reg+"@"+ref_name[0]+"@"+"FILT"
                save_p=[key]
                subsam=ref_name[0]
                storep1[key]=[key,ref_name[0],fro,to,"*",reg,subsam.split("@")[1],subsam.split("@")[2],subsam.split("@")[1]+"_"+subsam.split("@")[2]]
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
                    key=reg+"@"+contig_path+"@"+"FILT"
                    storep1[key]=[key,contig_path,fro,to,"*",reg,contig_path.split("@")[1],contig_path.split("@")[2],contig_path.split("@")[1]+"_"+contig_path.split("@")[2]]
                    numbersset_up_candi[contig_path]=[contig_path,fro,to]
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
                        key=reg+"@"+subsam+"@"+"FILT"
                        storep1[key]=[key,subsam,fro,to,"*",reg,subsam.split("@")[1],subsam.split("@")[2],subsam.split("@")[1]+"_"+subsam.split("@")[2]]
                        numbersset_up_candi[subsam]=[subsam,fro,to]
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
            storepdf['smoothed_start'] = cluster_breakpoints(storepdf[2], v_tolerance=300)
            storepdf['smoothed_end'] = cluster_breakpoints(storepdf[3], v_tolerance=300)
            invalid_mask = storepdf['smoothed_start'] >= storepdf['smoothed_end']
            storepdf.loc[invalid_mask, 'smoothed_end'] = storepdf.loc[invalid_mask, 3]
            storepdf.loc[invalid_mask, 'smoothed_start'] = storepdf.loc[invalid_mask, 2]
            DELSAM.extend(set(check_outlier(storepdf,int(args.f),ref_name1)) - set(ref_name1))
            save_p=[]
            for sam in numbersset_up_candi.keys():
                if "@".join(sam.split("@")[1:4]) not in DELSAM:
                    cor_sano=numbersset_up_candi[sam]
                    numbersset_up.update(set(aldicmultinode[sam][int(cor_sano[1]):(int(cor_sano[2])+1)]))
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
        path_lis=map(storep1.get, save_p)
        with open('./filt_out_PATH/'+reg+".path.dou.bef", "w", encoding="utf-8") as f:
            for path_lis_sub in path_lis:
                sanoden = aldicmultinode[path_lis_sub[1]][int(path_lis_sub[2]):(int(path_lis_sub[3]) + 1)]  
                s_oris = aldicmultiori[path_lis_sub[1]][int(path_lis_sub[2]):(int(path_lis_sub[3]) + 1)]
                path = "".join(f"{node}{ori}," for node, ori in zip(sanoden, s_oris))
                f.write(f"{len(sanoden)}\t{path_lis_sub[0]}\t{path}\t{path_lis_sub[4]}\t{path_lis_sub[5]}\t{path_lis_sub[6]}\t{path_lis_sub[7]}\t{path_lis_sub[8]}\n")
        min_val = start
        max_val = end
        CONCLUDE=0
        for reg_now in reg_status:
            parts = reg_now.split(':')[-1].split('-')
            start, end = int(parts[0]), int(parts[1])
            if start >= min_val and end <= max_val:
                print(f"{reg_now} is fully contained in {reg}")
                reg_status[reg_now] = reg
                CONCLUDE=CONCLUDE+1
        al_sta.append([reg,min_val,max_val,",".join(DELSAM)])
        if pattern=="check":
            return [reg,min_val,max_val,1,CONCLUDE]
    return al_sta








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
    else:
        print("large!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
        subdata=pd.read_csv("./spli_out_PATH/"+itemb+".cor.map",sep="\t",header=None)
        subdata=subdata[subdata[0].isin(mi)]
        STA=pd.read_csv("./spli_out_PATH/"+itemb+".STA.END",sep="\t",header=None)
        STA['group_rep'] = STA.groupby([1, 2])[0].transform('first')
        group_map = dict(zip(STA[0], STA['group_rep']))
        subdata[1] = subdata[1].map(group_map)
        for subitemb in set(subdata[1]):
            print(subitemb)
            subpath="./spli_out_PATH/"+subitemb+".path.dou.bef"
            val_list = list(subdata[subdata[1]==subitemb][0])
            aldicmultinodeset=defaultdict(list)
            aldicmulti_upnode = defaultdict(list)
            aldicmulti = defaultdict(list)
            aldicmultinode = defaultdict(list)
            aldicmultiori = defaultdict(list)
            inter_aldic= defaultdict(list)
            inter_aldic_pos= defaultdict(list)
            inter_aldic_start= defaultdict(list)
            inter_aldic_end= defaultdict(list)
            aldicmultinode_int = defaultdict(lambda: np.array([], dtype=np.int32))
            with open(subpath, 'r') as f:
                lines = f.readlines()
            for line in lines:
                line_list = line.strip().split('\t')
                if len(sam_al_lis)>0:
                    if line_list[7] not in sam_al_lis:
                        continue
                pa=line_list[2]
                samname=line_list[1].split('@', 1)[1].removesuffix('@FILT')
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
                aldicmultinode_int[samname]=np.array(nodelis, dtype=np.int32)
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
                if sam !=ref_name[0]:
                    print(sam)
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
            candi_dict={}
            cor_dict={}
            for i in val_list:
                file_path="./spli_out_PATH/"+i+".path.dou.bef"
                if os.path.exists(file_path):
                    os.remove(file_path)
            for i in range(0, len(val_list), 100):
                chunk = val_list[i : i + 100]
                group_num = (i // 100) + 1
                new_key = f"{itemb}#ID_{group_num}"
                candi_dict[new_key] = chunk
                cor_dict[new_key] = [chunk[0],chunk[-1]]
            cor_df = {
            key: (
                min(int(c.split(':')[-1].split('-')[0]) for c in values),
                max(int(c.split(':')[-1].split('-')[1]) for c in values)
            )
            for key, values in cor_dict.items()}
            chrpathsam=list(aldicmultinode.keys())
            ref_name = list(filter(lambda x: args.n in str(x), chrpathsam))
            pattern_val = "check"
            tasks = [(item, pattern_val) for item in set(candi_dict.keys())]
            def strict_process_item(item, pattern_val):
                try:
                    return process_item(item, pattern_val)
                except Exception as e:
                    raise RuntimeError(
                        f"Fatal error processing region/item [{item}]: {e}"
                    ) from e
            tasks = [(item, pattern_val) for item in set(candi_dict.keys())]
            with mp.Pool(processes=int(args.threads)) as pool:
                results = pool.starmap(strict_process_item, tasks)
            rows = []
            for d in results:
                rows.append(d)
            x = pd.DataFrame(rows)
            print(x)
            if x.empty:
                print(f"{subitemb} has stabilized. Stopping iteration. Final node count: {itemb}")
            x['dict_start'] = x[0].map(lambda k: cor_df[k][0] if k in cor_df else None)
            x['dict_end']   = x[0].map(lambda k: cor_df[k][1] if k in cor_df else None)
            x['min_start'] = x[[1, 'dict_start']].min(axis=1)
            x['max_end']   = x[[2, 'dict_end']].max(axis=1)
            x[1]=x['min_start']
            x[2]=x['max_end']
            x = x.drop(columns=['dict_start', 'dict_end','min_start','max_end'])
            core = x[x[4] > 1]
            df_sorted = core.sort_values(by=[1, 2]).copy()
            has_overlap = df_sorted[1] <= df_sorted[2].shift().cummax()
            group_id = (~has_overlap).cumsum()
            merged_x = df_sorted.groupby(group_id).agg({
                0: lambda s: ",".join(s.unique()),
                1: 'min',
                2: 'max',
                3: 'sum',
                4: 'sum'
            })
            not_in_merged = []
            belong_to_groups = {}
            for val in val_list:
                v_start, v_end = map(int, val.split(':')[-1].split('-'))
                matched = False
                for _, row in merged_x.iterrows():
                    m_id, m_start, m_end = row[0], row[1], row[2]
                    if max(v_start, m_start) <= min(v_end, m_end):
                        belong_to_groups.setdefault(m_id, []).append(val)
                        matched = True
                        break
                if not matched:
                    not_in_merged.append(val)
            grouped_mer_list = list(belong_to_groups.values())
            candi_dict={}
            for i in range(0, len(not_in_merged), 20):
                chunk = val_list[i : i + 20]
                group_num = (i // 20) + 1
                new_key = f"{subitemb}#ID_{group_num}"
                candi_dict[new_key] = chunk
            a=0
            for sub_mer in grouped_mer_list:
                new_key = f"{subitemb}#ID_mer{a}"
                a=a+1
                candi_dict[new_key] = sub_mer
            print("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
            print(len(candi_dict.keys()))
            pattern_val = "no_check"
            tasks = [(item, pattern_val) for item in set(candi_dict.keys())]
            with mp.Pool(processes=int(args.threads)) as pool:
                results = pool.starmap(process_item, tasks)
            for d in results:
                rows_al.extend(d)


print("OTHER!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")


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
        print(itemb)
        subpath=path_dir+itemb+".path.dou.bef"
        print(itemb)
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
        aldicmultinode_int = defaultdict(lambda: np.array([], dtype=np.int32))
        with open(subpath, 'r') as f:
            lines = f.readlines()
        for line in lines:
            line_list = line.strip().split('\t')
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
            aldicmultinode_int[samname]=np.array(nodelis, dtype=np.int32)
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
            if sam !=ref_name[0]:
                print(sam)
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
        for i in val_list:
            file_path="./spli_out_PATH/"+i+".path.dou.bef"
            if os.path.exists(file_path):
                os.remove(file_path)
        for i in range(0, len(val_list), 100):
            chunk = val_list[i : i + 100]
            group_num = (i // 100) + 1
            new_key = f"{itemb}#ID_{group_num}"
            candi_dict[new_key] = chunk
            cor_dict[new_key] = [chunk[0],chunk[-1]]
        cor_df = {
        key: (
            min(int(c.split(':')[-1].split('-')[0]) for c in values),
            max(int(c.split(':')[-1].split('-')[1]) for c in values)
        )
        for key, values in cor_dict.items()}
        pattern_val = "check"
        tasks = [(item, pattern_val) for item in set(candi_dict.keys())]
        with mp.Pool(processes=int(args.threads)) as pool:
            results = pool.starmap(process_item, tasks)
        rows = []
        for d in results:
            rows.append(d)
        x = pd.DataFrame(rows)
        x['dict_start'] = x[0].map(lambda k: cor_df[k][0] if k in cor_df else None)
        x['dict_end']   = x[0].map(lambda k: cor_df[k][1] if k in cor_df else None)
        x['min_start'] = x[[1, 'dict_start']].min(axis=1)
        x['max_end']   = x[[2, 'dict_end']].max(axis=1)
        x[1]=x['min_start']
        x[2]=x['max_end']
        x = x.drop(columns=['dict_start', 'dict_end','min_start','max_end'])
        core = x[x[4] > 1]
        df_sorted = core.sort_values(by=[1, 2]).copy()
        has_overlap = df_sorted[1] <= df_sorted[2].shift().cummax()
        group_id = (~has_overlap).cumsum()
        merged_x = df_sorted.groupby(group_id).agg({
            0: lambda s: ",".join(s.unique()),
            1: 'min',
            2: 'max',
            3: 'sum',
            4: 'sum'
        })
        not_in_merged = []
        belong_to_groups = {}
        for val in val_list:
            v_start, v_end = map(int, val.split(':')[-1].split('-'))
            matched = False
            for _, row in merged_x.iterrows():
                m_id, m_start, m_end = row[0], row[1], row[2]
                if max(v_start, m_start) <= min(v_end, m_end):
                    belong_to_groups.setdefault(m_id, []).append(val)
                    matched = True
                    break
            if not matched:
                not_in_merged.append(val)
        grouped_mer_list = list(belong_to_groups.values())
        candi_dict={}
        for i in range(0, len(not_in_merged), 20):
            chunk = val_list[i : i + 20]
            group_num = (i // 20) + 1
            new_key = f"{itemb}#ID_{group_num}"
            candi_dict[new_key] = chunk
        a=0
        for sub_mer in grouped_mer_list:
            new_key = f"{itemb}#ID_mer{a}"
            a=a+1
            candi_dict[new_key] = sub_mer
        print("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
        print(len(candi_dict.keys()))
        pattern_val = "no_check"
        tasks = [(item, pattern_val) for item in set(candi_dict.keys())]
        with mp.Pool(processes=int(args.threads)) as pool:
            results = pool.starmap(process_item, tasks)
        for d in results:
            rows_al.extend(d)
















x = pd.DataFrame(rows_al)
x.to_csv("lar.STA", sep="\t", index=False, header=False)   
