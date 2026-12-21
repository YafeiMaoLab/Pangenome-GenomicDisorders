####Skip splitting before DUP clustering for speed. Only dupiter and dupgene_factlen changed

#Without added anchors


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
import time
from collections import defaultdict
import re
from itertools import combinations
import networkx as nx
import multiprocessing as mp
import concurrent.futures
from itertools import combinations
from pathlib import Path
from collections import defaultdict
import pandas as pd


parser = argparse.ArgumentParser(description='MERGR')
# parser.add_argument('--i', help='input')
parser.add_argument('--t', help='thread')
parser.add_argument('--f', help='filter')
parser.add_argument('--s', help='split block length')
# parser.add_argument('--G', help='gfa_path')
# parser.add_argument('--Sp', help='S path')
parser.add_argument('--cen', help='centromere region')

parser.add_argument('--chr', help='centromere region')
parser.add_argument(
    '--outdir',
    default='summ_chain',
    help='directory for new block outputs (default: summ_chain)',
)
parser.add_argument(
    '--max-chain-span',
    type=int,
    default=250,
    help='maximum span of a connected endpoint chain (default: 250 bp)',
)
parser.add_argument(
    '--progress-seconds',
    type=int,
    default=600,
    help='emit overall region progress every N seconds (default: 600)',
)
parser.add_argument('--refine-ratio', type=float, default=.25)
args = parser.parse_args()
# file_in=args.i
fre_filter=int(args.f)
# print(region)



mer_para=int(args.s) ##1000 or 200
refine_para=mer_para * args.refine_ratio
output_dir = args.outdir
os.makedirs(output_dir, exist_ok=True)


def summ_file(name):
    return os.path.join(output_dir, name)


cen_df = pd.read_csv(args.cen, sep=r"\s+", header=None, names=range(4), engine="python") ##/home/jmhan/DATA/REF/chm13v2.0.refine.sat.bed
cen_s=list(cen_df[cen_df[0]==args.chr][1])[0]
cen_e=list(cen_df[cen_df[0]==args.chr][2])[0]



def ld(p):
    if os.path.isfile(p) and os.path.getsize(p) > 0:
        return pd.read_csv(p, sep=r"\s+", header=None, names=range(4), engine="python").drop_duplicates(subset=[1,2], keep="first")
    return pd.DataFrame(columns=range(4))  # Keep columns 0–3 in empty frames to avoid KeyError


sta_end_df,lar_sta_df=ld("STA.END"),ld("lar.STA")

not_in_cen_sta_end=sta_end_df[~((sta_end_df[1]>=cen_s)&(sta_end_df[2]<=cen_e))]
not_in_cen_lar_sta=lar_sta_df[~((lar_sta_df[1]>=cen_s)&(lar_sta_df[2]<=cen_e))]

in_cen_sta_end=sta_end_df[(sta_end_df[1]>=cen_s)&(sta_end_df[2]<=cen_e)][0].tolist()
in_cen_lar_sta=lar_sta_df[(lar_sta_df[1]>=cen_s)&(lar_sta_df[2]<=cen_e)][0].tolist()

cen_key=in_cen_sta_end+in_cen_lar_sta
tmp=[x[0] for x in [not_in_cen_sta_end,not_in_cen_lar_sta] if not x.empty]
all_key=list(pd.concat(tmp)) if tmp else []




# files = ["STA.END", "lar.STA","02.refinegfa.OK","03.filter_path_nondup.OK","04.dup_spli.OK","05.dup_filt.OK"]
# if all(Path(f).exists() for f in files):
#     print("All required files are ready!")
# else:
#     print("Check for missing required files!")
#     sys.exit(0)


# if (os.path.exists("06.gene_BLOCK.OK")):
#     print("File exists")
#     sys.exit(0)



log_dir = Path("./log")
dup_regions = [
    log_file.read_text(encoding="utf-8").strip() 
    for log_file in log_dir.glob("*dup.log") 
    if log_file.read_text(encoding="utf-8").strip() # Skip empty files
]


# sta_end_df = pd.read_csv("STA.END", sep=r"\s+", header=None, names=range(4), engine="python")
# lar_sta_df = pd.read_csv("lar.STA", sep=r"\s+", header=None, names=range(4), engine="python")
# not_in_cen_sta_end = sta_end_df[~((sta_end_df[1] >= cen_s) & (sta_end_df[2] <= cen_e))]
# not_in_cen_lar_sta = lar_sta_df[~((lar_sta_df[1] >= cen_s) & (lar_sta_df[2] <= cen_e))]
# in_cen_sta_end = sta_end_df[((sta_end_df[1] >= cen_s) & (sta_end_df[2] <= cen_e))][0].tolist()
# in_cen_lar_sta = lar_sta_df[((lar_sta_df[1] >= cen_s) & (lar_sta_df[2] <= cen_e))][0].tolist()
# cen_key=in_cen_sta_end+in_cen_lar_sta
# all_key=list(pd.concat([not_in_cen_sta_end[0],not_in_cen_lar_sta[0]]))

formatted_lines=all_key
# print("a")

def apply_refinement_safe(original_df, mapping):
    refined_df = original_df.copy()
    def get_new_pos(chrom, pos):
        while (chrom, pos) in mapping:
            pos = mapping[(chrom, pos)]
        return pos
    refined_df['ref_start'] = refined_df.apply(
        lambda x: get_new_pos(x['ref_chr'], x['ref_start']), axis=1
    )
    refined_df['ref_end'] = refined_df.apply(
        lambda x: get_new_pos(x['ref_chr'], x['ref_end']), axis=1
    )
    return refined_df.drop_duplicates()



def gene_color(p_data,region, templates):
    unique_groups = set(p_data['group'])
    colors = sns.color_palette("husl", len(unique_groups))
    hex_colors = [f"#{int(r*255):02x}{int(g*255):02x}{int(b*255):02x}" for r, g, b in colors]
    group_color_dict = dict(zip(unique_groups, hex_colors))
    colordata=p_data.copy()
    colordata['color'] = colordata['group'].map(group_color_dict)
    colordata[['seg','color']].to_csv(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+".color_n.csv"),index=False,header=0,sep=",")
    with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+".block_nodes.tsv"), 'w') as handle:
        handle.write('block_id\tcolor\tnode\ttemplate_step\n')
        for group, nodes in templates.items():
            if group in group_color_dict:
                for step, (node, strand) in enumerate(nodes, 1):
                    handle.write(f'B{group + 1:04d}\t{group_color_dict[group]}\t{node}\t{step}{strand}\n')

def merge_df(df_in,mer_para):
    df_in = df_in.dropna()
    df_in = df_in.sort_values(by=1).reset_index(drop=True)
    df_in[2] = df_in[2] + 1
    prev_2 = df_in[2].shift(1)
    prev_4 = df_in[4].shift(1)
    prev_5 = df_in[5].shift(1)
    a1 = df_in[1] - prev_2
    a2 = df_in[4] - prev_5
    a3 = prev_4 - df_in[5]
    is_breakpoint = ~((a1 < mer_para) & (np.maximum(a2, a3) < mer_para))
    is_breakpoint.iloc[0] = False
    group_id = is_breakpoint.cumsum()
    result_df = df_in.groupby(group_id).agg({
        0: 'first',
        1: 'first',
        2: 'last',
        3: 'first',
        4: 'min',
        5: 'max',
        6: 'first'
    })
    return result_df



def iter_mer_n2(other_name,choose_name,choose_s,choose_e,can_dict,non_uniq_node,key_del):
    out=[]
    ref_df=can_dict[choose_name][['chrom','pos_s','pos','chrom','node']] #can_dict[choose_name][0].iloc[:,3:]
    ref_df.columns=['ref_chr','ref_start','ref_end','ref_sam','segment']
    ref_sam_tem=list(ref_df['ref_sam'])[0]
    ref_df=ref_df[(ref_df['ref_start'] >=choose_s ) & (ref_df['ref_end'] <=choose_e )]
    if ref_df.empty:
        # This helper is consumed with ``list.extend`` below, so it must
        # always return edge records (not a DataFrame).  Preserve an
        # unsplit self-edge when the atomic interval has no internal node.
        return [[
            f"{choose_name}:{choose_s}-{choose_e}", choose_name,
            choose_s, choose_e, choose_name, choose_s, choose_e,
        ]]
    for other in other_name:
        que_df=can_dict[other][['chrom','pos_s','pos','chrom','node']] #.iloc[:,3:]
        que_df.columns=['que_chr','que_start','que_end','que_sam','segment']
        dup_node=non_uniq_node[choose_name]+non_uniq_node[other]
        f_ref_df = ref_df[~ref_df['segment'].isin(dup_node)]
        f_que_df = que_df[~que_df['segment'].isin(dup_node)]
        merged_df = pd.merge(f_ref_df, f_que_df, how='right')
        merged_df_drop=merged_df.dropna()
        if not merged_df.dropna().empty:
            que_s_m=min(merged_df_drop.dropna()['que_start'])
            que_e_m=max(merged_df_drop.dropna()['que_end'])
            ref_len=choose_e-choose_s
            que_len=que_e_m-que_s_m
            ratio=min(ref_len,que_len)/(max(ref_len,que_len))
            if ratio>0.5:
                out.append([f"{choose_name}:{choose_s}-{choose_e}",choose_name,choose_s,choose_e,other,que_s_m,que_e_m])
    return out

def merge_df2(df_in,mer_para):
    df_in = df_in.dropna()
    df_in = df_in.sort_values(by='ref_start').reset_index(drop=True)
    prev_2 = df_in['ref_end'].shift(1)
    prev_4 = df_in['que_start'].shift(1)
    prev_5 = df_in['que_end'].shift(1)
    a1 = df_in['ref_start'] - prev_2
    a2 = df_in['que_start'] - prev_5
    a3 = prev_4 - df_in['que_end']
    is_breakpoint = ~((a1 < mer_para) & (np.maximum(a2, a3) < mer_para))
    is_breakpoint.iloc[0] = False
    group_id = is_breakpoint.cumsum()
    result_df = df_in.groupby(group_id).agg({
        'ref_chr': 'first',
        'ref_start': 'first',
        'ref_end': 'last',
        'ref_sam': 'first',
        'que_chr': 'first',
        'que_start': 'min',
        'que_end': 'max',
        'que_sam': 'first'
    })
    return result_df


def gap_df(mer_df,alreg):
    gaps = []
    for chrom in mer_df['Chromosome'].unique():
        chrom_data = mer_df[mer_df['Chromosome'] == chrom]
        chrom_data = chrom_data.sort_values('Start')
        intervals = list(zip(chrom_data['Start'], chrom_data['End']))
        for i in range(len(intervals) - 1):
            if intervals[i+1][0] > intervals[i][1]:  # Gap present
                gaps.append({
                    'Chromosome': chrom,
                    'Gap_Start': intervals[i][1],
                    'Gap_End': intervals[i+1][0],
                    'Gap_Length': intervals[i+1][0] - intervals[i][1]
                })
    gap_n=pd.DataFrame(gaps)
    if not gap_n.empty:
        ou=pd.DataFrame(gaps).iloc[:,:3]
        ou.columns=mer_df.columns
    else:
        ou=pd.DataFrame()
    df_combined = pd.concat([ou, mer_df], ignore_index=True)
    grcomb = pr.PyRanges(df_combined)
    merged = gr.merge()
    comb_al = merged.df
    gralreg = pr.PyRanges(alreg)
    subtra=gralreg.subtract(grcomb).df ###Add segments missing from the reference to the gaps
    if not subtra.empty:
        subtra['Gap_Length']=subtra['End']-subtra['Start']
        subtra.columns=['Chromosome','Gap_Start','Gap_End','Gap_Length']
    
    
    return pd.concat([subtra,gap_n])


def gap_df_n(mer_df):
    gaps = []
    for chrom in mer_df['Chromosome'].unique():
        chrom_data = mer_df[mer_df['Chromosome'] == chrom]
        chrom_data = chrom_data.sort_values('Start')
        intervals = list(zip(chrom_data['Start'], chrom_data['End']))
        for i in range(len(intervals) - 1):
            if intervals[i+1][0] > intervals[i][1]:  # Gap present
                gaps.append({
                    'Chromosome': chrom,
                    'Gap_Start': intervals[i][1],
                    'Gap_End': intervals[i+1][0],
                    'Gap_Length': intervals[i+1][0] - intervals[i][1]
                })
    gap_n=pd.DataFrame(gaps)
    return gap_n


def gap_df_n2(gap_pr,mer_df):
    align=mer_df
    gap_last=gap_pr
    sub=gap_last.subtract(align).df
    if sub.empty:
        return pd.DataFrame()
    sub=sub[['Chromosome','Start','End']]
    sub.columns=['Chromosome','Gap_Start','Gap_End']
    sub['Gap_Length']=sub['Gap_End']-sub['Gap_Start']
    return sub

def iter_mer(other_name,choose_name,choose_s,choose_e,can_dict,non_uniq_node):
    out=[]
    ref_df=can_dict[choose_name][['chrom','pos_s','pos','chrom','node']] #can_dict[choose_name][0].iloc[:,3:]
    ref_df.columns=['ref_chr','ref_start','ref_end','ref_sam','segment']
    ref_sam_tem=list(ref_df['ref_sam'])[0]
    ref_df=ref_df[(ref_df['ref_start'] >=choose_s ) & (ref_df['ref_end'] <=choose_e )]
    if ref_df.empty:
        default_row = pd.DataFrame([{
            'ref_chr': choose_name,
            'ref_start': choose_s,
            'ref_end': choose_e,
            'ref_sam': ref_sam_tem,
            'que_chr': choose_name,
            'que_start': choose_s,
            'que_end': choose_e,
            'que_sam': choose_name
        }])
        return default_row
    for other in other_name:
        que_df=can_dict[other][['chrom','pos_s','pos','chrom','node']] #.iloc[:,3:]
        que_df.columns=['que_chr','que_start','que_end','que_sam','segment']
        dup_node=non_uniq_node[choose_name]+non_uniq_node[other]
        f_ref_df = ref_df[~ref_df['segment'].isin(dup_node)]
        f_que_df = que_df[~que_df['segment'].isin(dup_node)]
        merged_df = pd.merge(f_ref_df, f_que_df, how='right')
        if not merged_df.dropna().empty: 
            merged_df_out=merge_df2(merged_df,mer_para)
            out.append(merged_df_out)
    if not out:
        default_row = pd.DataFrame([{
            'ref_chr': choose_name,
            'ref_start': choose_s,
            'ref_end': choose_e,
            'ref_sam': ref_sam_tem,
            'que_chr': choose_name,
            'que_start': choose_s,
            'que_end': choose_e,
            'que_sam': choose_name
        }])
        return default_row
    break_df2=pd.concat(out)
    return break_df2



def iter_mer_n(other_name,choose_name,choose_s,choose_e,can_dict,non_uniq_node,key_del):
    out=[]
    ref_df=can_dict[choose_name][['chrom','pos_s','pos','chrom','node']] #can_dict[choose_name][0].iloc[:,3:]
    ref_df.columns=['ref_chr','ref_start','ref_end','ref_sam','segment']
    ref_sam_tem=list(ref_df['ref_sam'])[0]
    ref_df=ref_df[(ref_df['ref_start'] >=choose_s ) & (ref_df['ref_end'] <=choose_e )]
    if ref_df.empty:
        default_row = pd.DataFrame([{
            'ref_chr': choose_name,
            'ref_start': choose_s,
            'ref_end': choose_e,
            'ref_sam': ref_sam_tem,
            'que_chr': choose_name,
            'que_start': choose_s,
            'que_end': choose_e,
            'que_sam': choose_name
        }])
        return default_row
    for other in other_name:
        que_df=can_dict[other][['chrom','pos_s','pos','chrom','node']] #.iloc[:,3:]
        que_df.columns=['que_chr','que_start','que_end','que_sam','segment']
        dup_node=non_uniq_node[choose_name]+non_uniq_node[other]
        f_ref_df = ref_df[~ref_df['segment'].isin(dup_node)]
        f_que_df = que_df[~que_df['segment'].isin(dup_node)]
        merged_df = pd.merge(f_ref_df, f_que_df, how='right')
        if not merged_df.dropna().empty: 
            merged_df_out=merge_df2(merged_df,mer_para)
            merged_df_filtered = merged_df_out[
                ~merged_df_out.apply(lambda x: (x["que_sam"], x["que_start"], x["que_end"]) in key_del, axis=1)
            ]
            out.append(merged_df_filtered)
    if not out:
        default_row = pd.DataFrame([{
            'ref_chr': choose_name,
            'ref_start': choose_s,
            'ref_end': choose_e,
            'ref_sam': ref_sam_tem,
            'que_chr': choose_name,
            'que_start': choose_s,
            'que_end': choose_e,
            'que_sam': choose_name
        }])
        return default_row
    break_df2=pd.concat(out)
    return break_df2

# def update_GAP(GAP_last,break_df2):
#     x=break_df2.rename(columns={'ref_start': 'Start', 'ref_end': 'End','ref_chr':'Chromosome'})
#     gr = pr.PyRanges(x)
#     merged = gr.merge()
#     merged_df1 = merged.df ##Reference regions aligned to other queries
#     # set1 = set(break_df2['ref_start'])
#     # set2 = set(break_df2['ref_end'])
#     # combined_set = set1 | set2
#     # sorted_list = sorted(combined_set)  ###Consider removing duplicate regions from bread_df and counting breakpoint frequencies
#     x=break_df2.rename(columns={'que_start': 'Start', 'que_end': 'End','que_chr':'Chromosome'})
#     gr = pr.PyRanges(x)
#     merged = gr.merge()
#     merged_df2 = merged.df ##Query regions aligned to this reference
#     GAP_n=gap_df_n(merged.df) ##Use unaligned query segments as references in later iterations
#     gap_pr = pr.PyRanges(GAP_last.rename(columns={'Gap_Start': 'Start', 'Gap_End': 'End'}))
#     merged_pr = pr.PyRanges(pd.concat([merged_df1,merged_df2]))
#     result_pr = gap_pr.subtract(merged_pr) ###Residual reference segments outside blocks
#     ref_retain=result_pr.df
#     if not ref_retain.empty:
#         ref_retain.columns=['Chromosome', 'Gap_Start', 'Gap_End', 'Gap_Length', 'pro_lis']
#     GAP_end=pd.concat([GAP_n,ref_retain])
#     if not GAP_end.empty:
#         GAP_end['pro_lis']=",".join(set(GAP_end['Chromosome']))
#     GAP_end_unique = GAP_end.drop_duplicates(subset=['Chromosome', 'Gap_Start', 'Gap_End'])
#     return GAP_end_unique


def update_GAP(GAP_last,break_df2,final_break_df):
    x=break_df2.rename(columns={'ref_start': 'Start', 'ref_end': 'End','ref_chr':'Chromosome'})
    gr = pr.PyRanges(x)
    merged = gr.merge()
    merged_df1 = merged.df ##Reference regions aligned to other queries
    # set1 = set(break_df2['ref_start'])
    # set2 = set(break_df2['ref_end'])
    # combined_set = set1 | set2
    # sorted_list = sorted(combined_set)  ###Consider removing duplicate regions from bread_df and counting breakpoint frequencies
    x=break_df2.rename(columns={'que_start': 'Start', 'que_end': 'End','que_chr':'Chromosome'})
    gr = pr.PyRanges(x)
    merged = gr.merge()
    merged_df2 = merged.df ##Query regions aligned to this reference
    # print(merged.df)
    GAP_n=gap_df_n(merged.df) ##Use unaligned query segments as references in later iterations
    gap_pr = pr.PyRanges(GAP_last.rename(columns={'Gap_Start': 'Start', 'Gap_End': 'End'}))
    if final_break_df: # Nonempty list
        can_break = pd.concat(final_break_df)
        x = can_break[['que_sam', 'que_start', 'que_end']].rename(
            columns={'que_start': 'Start', 'que_end': 'End', 'que_sam': 'Chromosome'})
        y = can_break[['ref_chr', 'ref_start', 'ref_end']].rename(
            columns={'ref_start': 'Start', 'ref_end': 'End', 'ref_chr': 'Chromosome'})
        gr_temp = pr.PyRanges(pd.concat([x, y]))
        merged_df3 = gr_temp.merge().df
    else:
        # Create an empty frame with matching columns so concat succeeds
        merged_df3 = pd.DataFrame(columns=['Chromosome', 'Start', 'End'])
    merged_pr = pr.PyRanges(pd.concat([merged_df1,merged_df2,merged_df3]))
    # print("merged_pr")
    # print(merged_pr)
    # print("gap_pr")
    # print(gap_pr)
    result_pr = gap_pr.subtract(merged_pr) ###Residual reference segments outside blocks
    # print("result_pr")
    # print(result_pr)
    # print(GAP_n)
    if not GAP_n.empty:
        gap_pr = pr.PyRanges(GAP_n.rename(columns={'Gap_Start': 'Start', 'Gap_End': 'End'}))
        GAP_n_result_pr = gap_pr.subtract(merged_pr) ###Residual reference segments outside blocks
        GAP_n=GAP_n_result_pr.df 
        if not GAP_n.empty:
            GAP_n.columns=['Chromosome', 'Gap_Start', 'Gap_End', 'Gap_Length']
            GAP_n['Gap_Length']=GAP_n['Gap_End']-GAP_n['Gap_Start']
    ref_retain=result_pr.df
    if not ref_retain.empty:
        ref_retain.columns=['Chromosome', 'Gap_Start', 'Gap_End', 'Gap_Length', 'pro_lis']
    GAP_end=pd.concat([GAP_n,ref_retain])
    if not GAP_end.empty:
        GAP_end['pro_lis']=",".join(set(GAP_end['Chromosome']))
    GAP_end_unique = GAP_end.drop_duplicates(subset=['Chromosome', 'Gap_Start', 'Gap_End'])
    return GAP_end_unique



def update_GAP_n(GAP_last,break_df2,final_break_df):
    x=break_df2.rename(columns={'ref_start': 'Start', 'ref_end': 'End','ref_chr':'Chromosome'})
    gr = pr.PyRanges(x)
    merged = gr.merge()
    merged_df1 = merged.df ##Reference regions aligned to other queries
    # set1 = set(break_df2['ref_start'])
    # set2 = set(break_df2['ref_end'])
    # combined_set = set1 | set2
    # sorted_list = sorted(combined_set)  ###Consider removing duplicate regions from bread_df and counting breakpoint frequencies
    x=break_df2.rename(columns={'que_start': 'Start', 'que_end': 'End','que_chr':'Chromosome'})
    gr = pr.PyRanges(x)
    merged = gr.merge()
    merged_df2 = merged.df ##Query regions aligned to this reference
    # print(merged.df)
    gap_pr = pr.PyRanges(GAP_last.rename(columns={'Gap_Start': 'Start', 'Gap_End': 'End'}))
    GAP_n=gap_df_n2(gap_pr,merged) ##Use unaligned query segments as references in later iterations
    if final_break_df: # Nonempty list
        can_break = pd.concat(final_break_df)
        x = can_break[['que_sam', 'que_start', 'que_end']].rename(
            columns={'que_start': 'Start', 'que_end': 'End', 'que_sam': 'Chromosome'})
        y = can_break[['ref_chr', 'ref_start', 'ref_end']].rename(
            columns={'ref_start': 'Start', 'ref_end': 'End', 'ref_chr': 'Chromosome'})
        gr_temp = pr.PyRanges(pd.concat([x, y]))
        merged_df3 = gr_temp.merge().df
    else:
        # Create an empty frame with matching columns so concat succeeds
        merged_df3 = pd.DataFrame(columns=['Chromosome', 'Start', 'End'])
    merged_pr = pr.PyRanges(pd.concat([merged_df1,merged_df2,merged_df3]))
    # print("merged_pr")
    # print(merged_pr)
    # print("gap_pr")
    # print(gap_pr)
    result_pr = gap_pr.subtract(merged_pr) ###Residual reference segments outside blocks
    # print("result_pr")
    # print(result_pr)
    # print(GAP_n)
    if not GAP_n.empty:
        gap_pr = pr.PyRanges(GAP_n.rename(columns={'Gap_Start': 'Start', 'Gap_End': 'End'}))
        GAP_n_result_pr = gap_pr.subtract(merged_pr) ###Residual reference segments outside blocks
        GAP_n=GAP_n_result_pr.df 
        if not GAP_n.empty:
            GAP_n.columns=['Chromosome', 'Gap_Start', 'Gap_End', 'Gap_Length']
            GAP_n['Gap_Length']=GAP_n['Gap_End']-GAP_n['Gap_Start']
    ref_retain=result_pr.df
    if not ref_retain.empty:
        ref_retain.columns=['Chromosome', 'Gap_Start', 'Gap_End', 'Gap_Length', 'pro_lis']
    GAP_end=pd.concat([GAP_n,ref_retain])
    if not GAP_end.empty:
        GAP_end['pro_lis']=",".join(set(GAP_end['Chromosome']))
    GAP_end_unique = GAP_end.drop_duplicates(subset=['Chromosome', 'Gap_Start', 'Gap_End'])
    return GAP_end_unique




def replace_region_coordinates(row):
    chrom = row['Chromosome']
    start_key = (chrom, float(row['Start']))
    if start_key in merged_mapping:
        # merged_mapping format: {(old_chr, old_pos): (new_chr, new_pos)}
        _, new_start = merged_mapping[start_key]
        row['Start'] = int(new_start) # Restore integer genomic coordinates
    end_key = (chrom, float(row['End']))
    if end_key in merged_mapping:
        _, new_end = merged_mapping[end_key]
        row['End'] = int(new_end)
    return row


#####Generate small blocks
def generate_atomic_blocks(df):
    atomic_results = []
    for chrom, group in df.groupby('ref_chr'):
        breakpoints = sorted(list(set(group['ref_start'].tolist() + group['ref_end'].tolist())))
        for i in range(len(breakpoints) - 1):
            b_start = breakpoints[i]
            b_end = breakpoints[i+1]
            if b_start < b_end:
                atomic_results.append({
                    'ref_chr': chrom,
                    'ref_start': b_start,
                    'ref_end': b_end,
                    'atomic_length': b_end - b_start
                })
    return pd.DataFrame(atomic_results)


def generate_atomic_blocks2(df):
    atomic_results = []
    for cluster, group in df.groupby('Cluster'):
        breakpoints = sorted(list(set(group['Start'].tolist() + group['End'].tolist())))
        for i in range(len(breakpoints) - 1):
            b_start = breakpoints[i]
            b_end = breakpoints[i+1]
            if b_start < b_end:
                atomic_results.append({
                    'ref_chr': list(group['Chromosome'])[0],
                    'ref_start': b_start,
                    'ref_end': b_end,
                    'atomic_length': b_end - b_start
                })
    return pd.DataFrame(atomic_results)


#####Find and color the corresponding nodes 
def gene_seg_color(atomic_df2,can_dict,templates=None):
    group_id=0
    group_dict={}
    for chrom, group in atomic_df2.groupby('ref_chr'):
        df=can_dict[chrom]
        for _, row in group.iterrows():
            mask = (df['pos'] <= row['ref_end']) & \
                   (df['pos_s'] >= row['ref_start'])
            match_segments = df[mask]['node'].unique()
            if templates is not None:
                templates[group_id] = list(df.loc[mask, ['node', 'ori']].itertuples(index=False, name=None))
            group_dict[group_id]=match_segments
            group_id=group_id+1
    flattened_data = [
        (segment, gid) 
        for gid, segments in group_dict.items() 
        for segment in segments
    ]
    flattened_datadf=pd.DataFrame(flattened_data)
    return flattened_datadf


def flatten_endpoint_mapping(mapping):
    """Resolve each endpoint to its terminal coordinate in the mapping."""
    resolved = {}
    for start in mapping:
        path = []
        visited = set()
        endpoint = start
        while endpoint in mapping and endpoint not in resolved and endpoint not in visited:
            path.append(endpoint)
            visited.add(endpoint)
            endpoint = mapping[endpoint]
        if endpoint in visited:
            cycle = path[path.index(endpoint):]
            # A cycle has no terminal coordinate. Use a stable representative.
            endpoint = min(cycle)
        else:
            endpoint = resolved.get(endpoint, endpoint)
        for key in path:
            resolved[key] = endpoint
    return resolved


def generate_refine_map_by_cluster(atomic_df, pos_to_freq, threshold, max_chain_span):
    refine_map = {}
    all_pts = []
    for _, row in atomic_df.iterrows():
        all_pts.append((row['ref_chr'], int(row['ref_start'])))
        all_pts.append((row['ref_chr'], int(row['ref_end'])))
    df_pts = pd.DataFrame(all_pts, columns=['ref_chr', 'pos']).drop_duplicates()
    for chrom, sub_df in df_pts.groupby('ref_chr'):
        sorted_pos = sorted(sub_df['pos'].tolist())
        if not sorted_pos:
            continue
        clusters = []
        current_cluster = [sorted_pos[0]]
        for p in sorted_pos[1:]:
            # Neighbouring endpoints must be close, but a transitive chain
            # cannot grow beyond max_chain_span from its first endpoint.
            if (p - current_cluster[-1] < threshold
                    and p - current_cluster[0] <= max_chain_span):
                current_cluster.append(p)
            else:
                clusters.append(current_cluster)
                current_cluster = [p]
        clusters.append(current_cluster) # Append to the last cluster
        for cluster in clusters:
            if len(cluster) == 1:
                continue # An isolated point needs no merging
            best_target = max(cluster, key=lambda x: (pos_to_freq.get(float(x), 0), -x))
            for p in cluster:
                if p != best_target:
                    refine_map[(chrom, float(p))] = float(best_target)   
    return refine_map




def gene_break_df_by_chromosome(break_df, bg_df, fre_filter):
    df_high = break_df[break_df['freq_count'] > fre_filter].copy()
    df_high['pos'] = df_high['pos'].astype(int)
    high_freq_pts_set = set(zip(df_high['ref_chr'], df_high['pos']))
    # print(high_freq_pts_set)
    blocks = []
    for idx, row in bg_df.iterrows():
        chrom = row['Chromosome']
        start = int(row['Start'])
        end = int(row['End'])
        if start >= end:
            continue
        internal_pts = [
            p for (c, p) in high_freq_pts_set 
            if c == chrom and start <= p <= end
        ]
        if not internal_pts: 
            continue
        # print(internal_pts)
        current_pts = sorted(list(set([start] + internal_pts + [end])))
        for s, e in zip(current_pts[:-1], current_pts[1:]):
            blocks.append({
                'ref_chr': chrom,
                'ref_start': s,
                'ref_end': e,
                'atomic_length': e - s
            })
    # Keep the schema even when this valid region has no splittable block.
    atomic_df2 = pd.DataFrame(
        blocks,
        columns=['ref_chr', 'ref_start', 'ref_end', 'atomic_length'],
    ).drop_duplicates().reset_index(drop=True)
    return atomic_df2





def gene_break_df_by_chromosome_n(break_df, bg_df):
    part1 = break_df[["Chromosome", "Start"]]
    part2 = break_df[["Chromosome", "End"]]
    new_cols = ["Chromosome", "pos"]
    part1.columns = new_cols
    part2.columns = new_cols
    df_high = pd.concat([part1, part2], axis=0, ignore_index=True)
    df_high['pos'] = df_high['pos'].astype(int)
    high_freq_pts_set = set(zip(df_high['Chromosome'], df_high['pos']))
    # print(high_freq_pts_set)
    blocks = []
    for idx, row in bg_df.iterrows():
        chrom = row['Chromosome']
        start = int(row['Start'])
        end = int(row['End'])
        if start >= end:
            continue
        internal_pts = [
            p for (c, p) in high_freq_pts_set 
            if c == chrom and start <= p <= end
        ]
        if not internal_pts: 
            continue
        # print(internal_pts)
        current_pts = sorted(list(set([start] + internal_pts + [end])))
        for s, e in zip(current_pts[:-1], current_pts[1:]):
            blocks.append({
                'ref_chr': chrom,
                'ref_start': s,
                'ref_end': e,
                'atomic_length': e - s
            })
    # ``blocks`` can legitimately be empty after all boundaries collapse.
    # Preserve the expected columns so downstream empty-result handling runs.
    atomic_df2 = pd.DataFrame(
        blocks,
        columns=['ref_chr', 'ref_start', 'ref_end', 'atomic_length'],
    ).drop_duplicates().reset_index(drop=True)
    return atomic_df2


def write_empty_region_summary(region, sam_before=0, sam_after=0):
    """Finish a valid no-retained-segment region without aborting its chromosome."""
    with open(summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt"), "w") as f:
        f.write(f"{region}\t1\tempty\n")
    with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt"), "w") as f:
        f.write(f"{region}\t{sam_after}\t{sam_before}\t0\tno\n")


def para_iden(region):
    # print(region)
    file_path = summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt")
    if os.path.exists(file_path):
        # print("Exists")
        return None
    # else:
    #     print("File does not exist")
    # Sdf=pd.read_csv(args.Sp+"temp."+list(group_dict1[region])[0]+".S.start",sep="\t",header=None)
    Sdf= [line.rstrip("\n").split("\t")[1:3] for line in open(f"./GFA/{region}.final.gfa") if line.startswith("S\t")]
    Sdf = pd.DataFrame(Sdf, columns=[0, 1])
    # Sdf=pd.read_csv("temp."+region+".S.start",sep="\t",header=None)
    Sdf[0]=Sdf[0].astype("str")
    fasta_dict_init = dict(zip(Sdf.iloc[:, 0], Sdf.iloc[:, 1]))
    if region in dup_regions:
        if os.path.exists('./filt_out_PATH/'+region+".dup.path.dou.bef"):
            data_al = pd.read_csv('./filt_out_PATH/'+region+".dup.path.dou.bef", sep="\t", header=None)
        else:
            return None
    else:
        if os.path.exists('./filt_out_PATH/'+region+".path.dou.bef"):
            data_al = pd.read_csv('./filt_out_PATH/'+region+".path.dou.bef", sep="\t",header=None)  ##"CHM13v2#0#chr1:154330001-154331000.filt"
        else:
            return None
    # print("mi")
    sta_sam=[]
    ALSAM=[]
    for index, row in data_al.iterrows():
        name=row[7]   #row[7]
        numbers = re.findall(r'\d+', row[2])
        a=pd.DataFrame({'fa': list(map(fasta_dict_init.get, numbers))}, index=numbers)
        a['base_count'] = a['fa'].apply(lambda x: len(x))
        sta_sam.append([name,sum(a['base_count']),0])
        ALSAM.append(name)
    STA=pd.DataFrame(sta_sam)
    SAM_lenbef=len(set(ALSAM)) ###Sample count before merging
    lenbef=sum(STA[1]) ##Sample lengths before merging
    # Count connections per node end: {node_id: {'L': 0, 'R': 0}}
    node_ends = defaultdict(lambda: {'L': 0, 'R': 0})
    gfa_path = './GFA/'+region+'.final.gfa' ##args.G+"/"+
    with open(gfa_path, 'r') as f:
        for line in f:
            if not line.startswith('L'):
                continue
            parts = line.strip().split()
            if len(parts) < 5:
                continue
            node_from, orient_from = parts[1], parts[2]
            node_to, orient_to     = parts[3], parts[4]
            # 1. Source node
            if orient_from == '+':
                node_ends[node_from]['R'] += 1  # + exits on the right (tail)
            else:
                node_ends[node_from]['L'] += 1  # - exits on the left (head)
            # 2. Destination node
            if orient_to == '+':
                node_ends[node_to]['L'] += 1    # + enters on the left (head)
            else:
                node_ends[node_to]['R'] += 1    # - enters on the right (tail)

    missing_nodes_list = []
    for node, ends in node_ends.items():
        if ends['L'] == 0 and ends['R'] > 0:
            missing_nodes_list.append(node)
        elif ends['R'] == 0 and ends['L'] > 0:
            missing_nodes_list.append(node)

    leaf_nodes = {str(node) for node in missing_nodes_list}
    mask_seq = "N" * 2000 ##Mark leaves to retain them and split only at cluster changes
    Sdf.loc[Sdf[0].isin(leaf_nodes), 1] = mask_seq
    fasta_dict = dict(zip(Sdf.iloc[:, 0], Sdf.iloc[:, 1]))
    #fasta_dict = dict(zip(Sdf.iloc[:, 0], Sdf.iloc[:, 1]))
    # print('./filt_out_PATH/'+region+".filt"+"."+str(mer_para))
    if not os.path.exists('./filt_out_PATH/'+region+".filt"+"."+str(mer_para)):#mi
        return None
    data = pd.read_csv('./filt_out_PATH/'+region+".filt"+"."+str(mer_para), sep="\t",header=None)  ##"CHM13v2#0#chr1:154330001-154331000.filt"
    if len(data) == 1:
        with open(summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt"), "w") as f:
            f.write(f"{region}\t1\tcomplete\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
        # with open("./summ/"+region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt", "w") as f:
        #     f.write(f"{region}\t{SAM_lenbef}\t{SAM_lenbef}\t{lenbef}\t{lenbef}\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
        with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt"), "w") as f:
            f.write(f"{region}\t{SAM_lenbef}\t{SAM_lenbef}\t1\tcomplete\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
        return None
    else:
        print(f"Loaded {len(data)} representative fragments")
    Pair = pd.read_csv('./filt_out_PATH/'+region+".pair"+"."+str(mer_para), sep="\t",header=None)  ##"CHM13v2#0#chr1:154330001-154331000.filt"
    # counts_dict = Pair[2].value_counts().to_dict()
    # data['freq'] = data[1].map(counts_dict)
    extracted_col3 = Pair[3].apply(lambda x: x.split("@")[0])
    grouped = extracted_col3.groupby(Pair[2]).unique()
    can_fre = grouped.apply(len).to_dict()
    samples_unique_dict = grouped.apply(list).to_dict()
    can_dict={}
    alreg_lis=[]
    non_uniq_node={}
    can_dict = defaultdict(list)  # Store multiple subframes in a dictionary of lists
    for index, row in data.iterrows():
        symbols = re.findall(r'[+-]',row[2])
        numbers = re.findall(r'\d+', row[2])
        end = pd.DataFrame({'fa': list(map(fasta_dict.get, numbers))}, index=numbers)
        end['fa'] = end['fa'].fillna('NA')
        end['ori']=symbols
        end['base_count'] = end['fa'].apply(lambda x: len(x))
        end['pos']=end['base_count'].cumsum()
        end['pos_s']=end['pos']-end['base_count']
        end['node']=end.index
        end = end.reset_index()
        end['chrom']=row[1]
        counts = Counter(list(end['node']))
        more_node = [item for item, count in counts.items() if count >= 2]
        subdf = end
        alreg=subdf[['chrom','pos_s','pos']] #subdf[[3,4,5]]
        alreg_x=alreg.rename(columns={'pos_s': 'Start', 'pos': 'End','chrom':'Chromosome'}) #alreg.rename(columns={4: 'Start', 5: 'End',3:'Chromosome'})
        gr = pr.PyRanges(alreg_x)
        merged = gr.merge()
        alreg_lis.append(merged.df)
        key = row[1]
        can_dict[key]=subdf
        non_uniq_node[key]=more_node
    # if any(non_uniq_node.values()):
    #     print("Found a nonempty list!")
    #     with open("./after/"+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt", "w") as f:
    #         f.write(f"{region}\t0\tDUP\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
    #     return None
    # else:
    #     print("All lists are empty.")
    print(region)
    alreg=pd.concat(alreg_lis) ###Full interval and length per sample in this region
    alreg.columns=['Chromosome','Start','End']
    GAP=alreg
    # print("mmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmm")
    # print(GAP)
    if GAP.empty:
        with open(summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt"), "w") as f:
            f.write(f"{region}\t{1}\tempty\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
        # with open("./summ/"+region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt", "w") as f:
        #     f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t{lenn}\t{lenbef}\n") ## Alignment counts before and after filtering rare alignments and corresponding blocks
        with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt"), "w") as f:
            f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t0\tno\n")  ## Alignment counts before and after filtering rare alignments and corresponding blocks
        return None
    GAP['pro_lis']=",".join(set(GAP['Chromosome']))
    GAP['Gap_Length']=GAP['End']-GAP['Start']
    GAP['freq']=GAP['Chromosome'].map(can_fre).pipe(pd.to_numeric)
    GAP['freq'] = pd.to_numeric(GAP['freq'])
    GAP = GAP.sort_values(by='freq', ascending=False)
    GAP = GAP.drop(columns=['freq'])
    ################Begin iteration
    initial_gaps=GAP
    queue = initial_gaps[['Chromosome', 'Start', 'End','pro_lis']].values.tolist()
    final_break_df = []
    while queue:
        curr_chrom, curr_start, curr_end,curr_lis = queue.pop(0)
        # print(f"--- Exploring region: {curr_chrom}:{curr_start}-{curr_end} ---")
        others = [n for n in curr_lis.split(",") if n != curr_chrom]
        found_segments = iter_mer(others, curr_chrom, curr_start, curr_end,can_dict,non_uniq_node)
        found_segments['freq'] = found_segments['que_chr'].map(can_fre).pipe(pd.to_numeric)
        found_segments['freq'] = pd.to_numeric(found_segments['freq'])
        final_break_df.append(found_segments)
        # Check for new query gaps as well as filled reference gaps
        # Extend update_GAP
        n_GAP=update_GAP(initial_gaps,found_segments,final_break_df)  ##
        initial_gaps=n_GAP
        if not initial_gaps.empty:
            initial_gaps['freq'] = initial_gaps['Chromosome'].map(can_fre).pipe(pd.to_numeric)
            initial_gaps['freq'] = pd.to_numeric(initial_gaps['freq'])
            initial_gaps = initial_gaps.sort_values(by='freq', ascending=False)
            initial_gaps = initial_gaps.drop(columns=['freq'])
            queue = initial_gaps[['Chromosome', 'Gap_Start', 'Gap_End','pro_lis']].values.tolist()
        else:
            queue=[]
    # All candidates can legitimately disappear after duplicate/low-frequency
    # filtering.  This means no block survives for this region, not a pandas
    # error and not a chromosome-level failure.
    if not final_break_df:
        write_empty_region_summary(region, SAM_lenbef, 0)
        return None
    END=pd.concat(final_break_df)
    # print("##########################################1")
    ### Compute nodes on both sides together
    END['freq1'] = END['ref_chr'].map(can_fre).pipe(pd.to_numeric)
    END['freq2'] = END['que_sam'].map(can_fre).pipe(pd.to_numeric)
    END[END['freq1']<END['freq2']] ##Check for low frequency on the left and high frequency on the right
    END_ref_range=END.rename(columns={'ref_start': 'Start', 'ref_end': 'End','ref_chr':'Chromosome'}) #alreg.rename(columns={4: 'Start', 5: 'End',3:'Chromosome'})
    gr = pr.PyRanges(END_ref_range)
    ref_merge_reg = gr.merge().df
    ## Generate node results
    que_break=END[['ref_chr','ref_start','ref_end','que_sam']] ##Query breakpoints
    ref_break  = END.loc[END['que_sam'].isin(que_break['ref_chr']), ['que_sam','que_start','que_end']]
    que_miss = set(que_break['ref_chr']) - set(END['que_sam']) ##Check whether missing reference samples require a separate node lookup
    # print(samples_unique_dict)
    # print(que_break)
    # print(list(que_break['que_sam']))
    que_break['freq_lis']=que_break['que_sam'].map(samples_unique_dict)
    ref_break['freq_lis']=ref_break['que_sam'].map(samples_unique_dict)


    A=que_break[['ref_chr','ref_start','freq_lis']] ##Left node
    A1=que_break[['ref_chr','ref_end','freq_lis']]  ##Right node
    B=ref_break[['que_sam','que_start','freq_lis']] ##Left node
    B1=ref_break[['que_sam','que_end','freq_lis']] ##Right node
    # print(A)
    A = A.groupby(['ref_chr', 'ref_start'])['freq_lis'].agg(
        lambda x: list(set([item for sublist in x for item in sublist]))
    ).reset_index()
    A1 = A1.groupby(['ref_chr', 'ref_end'])['freq_lis'].agg(
        lambda x: list(set([item for sublist in x for item in sublist]))
    ).reset_index()
    A_rename = A.rename(columns={'ref_start': 'pos'})
    A1_rename = A1.rename(columns={'ref_end': 'pos'})
    A_total = pd.concat([A_rename, A1_rename], ignore_index=True)
    B_rename = B.rename(columns={'que_start': 'pos'})
    B1_rename = B1.rename(columns={'que_end': 'pos'})
    B_total = pd.concat([B_rename, B1_rename], ignore_index=True)

    A_total_unique =  A_total.groupby(['ref_chr', 'pos'])['freq_lis'].agg(
        lambda x: list(set([item for sublist in x for item in sublist]))
    ).reset_index()
    B_total_unique =  B_total.groupby(['que_sam', 'pos'])['freq_lis'].agg(
        lambda x: list(set([item for sublist in x for item in sublist]))
    ).reset_index()

    ## Match paired columns 1 and 2 of B and B1 against the combined rows
    valid_pairs = set(zip(A_total_unique['ref_chr'], A_total_unique['pos']))
    b_pairs = B_total_unique[['que_sam', 'pos']].apply(tuple, axis=1)
    filtered_B = B_total_unique[b_pairs.isin(valid_pairs)]

    filtered_B = filtered_B.rename(columns={'que_sam': 'ref_chr'})
    break_total = pd.concat([filtered_B, A_total_unique], ignore_index=True)
    break_total =break_total.groupby(['ref_chr', 'pos'])['freq_lis'].agg(
        lambda x: list(set([item for sublist in x for item in sublist]))
    ).reset_index()
    break_total['freq_count'] = break_total['freq_lis'].str.len()
    # print("##########################################2")




    # print(END)
    x=END[END['ref_chr']!=END['que_sam']]
    y=END[END['ref_chr']==END['que_sam']] ##Correct fre for matching chromosomes
    if len(y)!=0:
        y_lis=[]
        for chr_id, group in y.groupby('ref_chr'):
            print(f"Fragment {chr_id}: {len(group)} alignment records")
            xx = x[(x['ref_chr'] == chr_id) | (x['que_chr'] == chr_id)]
            combined = pd.concat([
                xx[['ref_start', 'freq']].rename(columns={'ref_start': 'pos'}),
                xx[['ref_end', 'freq']].rename(columns={'ref_end': 'pos'})
            ])
            result = combined.groupby('pos')['freq'].sum().reset_index()
            pos_to_freq = result.set_index('pos')['freq'].to_dict()
            s_freq = group['ref_start'].map(pos_to_freq)
            e_freq = group['ref_end'].map(pos_to_freq)
            min_f = np.fmin(group['freq'], np.fmin(s_freq, e_freq))
            group['freq'] = min_f.fillna(group['freq'])
            y_lis.append(group)
        # y['freq'] = np.minimum(s_freq, e_freq)
        new_data = pd.concat(y_lis)
        END=pd.concat([x,new_data])
    # print("oh")
    # print(END)
    can_break = END.groupby(['ref_chr', 'ref_start', 'ref_end'])['freq'].sum().reset_index()
    can_break = can_break.sort_values(['ref_chr', 'ref_start'])
    # can_break=END[['ref_chr','ref_start','ref_end']].drop_duplicates() ###Candidate blocks
    #####Filter can_break using alignment similarity >90%
    can_break.reset_index(drop=True, inplace=True)
    can_break['Length']=can_break['ref_end']-can_break['ref_start']
    similar_pairs = []
    bp_threshold = refine_para
    for chrom, group in can_break.groupby('ref_chr'):
        # print(group)
        for (i, row1), (j, row2) in combinations(group.iterrows(), 2):
            start_diff = abs(row1['ref_start'] - row2['ref_start'])
            end_diff = abs(row1['ref_end'] - row2['ref_end'])
            # Reject if either end exceeds the difference threshold
            if start_diff > bp_threshold or end_diff > bp_threshold:
                continue
            overlap = min(row1['ref_end'], row2['ref_end']) - max(row1['ref_start'], row2['ref_start'])
            if overlap > 0:
                similarity = overlap / max(row1['Length'], row2['Length'])
                if similarity > 0.95:
                    similar_pairs.append((i, j, similarity))
    to_drop = set()
    for i, j, sim in similar_pairs:
        if can_break.loc[i, 'Length'] >= can_break.loc[j, 'Length']:
            to_drop.add(j)
        else:
            to_drop.add(i)
    
    G = nx.Graph()
    for i, j, sim in similar_pairs:
        G.add_edge(i, j)
    
    clusters = list(nx.connected_components(G))
    to_drop = set()
    corres={} ### attention!!
    for cluster in clusters:
        cluster_list = list(cluster)
        best_idx = max(cluster_list, key=lambda idx: can_break.loc[idx, 'freq'])
        for idx in cluster_list:
            if idx != best_idx:
                can_break.at[best_idx, 'freq'] += can_break.loc[idx, 'freq']
                corres[idx]=best_idx
                to_drop.add(idx)
    
    # print("##########################################3")

    # # Initialize a coordinate map
    pos_mapping = {}
    for k, v in corres.items():
        # Get source row k
        src_chr = can_break.loc[k, 'ref_chr']
        src_start = can_break.loc[k, 'ref_start']
        src_end = can_break.loc[k, 'ref_end']
        # Get target row v
        dst_chr = can_break.loc[v, 'ref_chr']
        dst_start = can_break.loc[v, 'ref_start']
        dst_end = can_break.loc[v, 'ref_end']
        # Map both endpoints as floats to match break_total.pos
        pos_mapping[(src_chr, float(src_start))] = (dst_chr, float(dst_start))
        pos_mapping[(src_chr, float(src_end))] = (dst_chr, float(dst_end))



    can_break_filtered = can_break.drop(index=list(to_drop))
    atomic_df = generate_atomic_blocks(can_break_filtered)
    #####Reconcile boundaries to prevent fragmented blocks 
    
    combined = pd.concat([
                can_break_filtered[['ref_start', 'freq']].rename(columns={'ref_start': 'pos'}),
                can_break_filtered[['ref_end', 'freq']].rename(columns={'ref_end': 'pos'})
            ])
    
    result = combined.groupby('pos')['freq'].sum().reset_index()
    pos_to_freq = result.set_index('pos')['freq'].to_dict()
    threshold = refine_para
    refine_map = generate_refine_map_by_cluster(
        atomic_df, pos_to_freq, threshold, args.max_chain_span
    )
    merged_mapping = pos_mapping.copy()
    # 2. Normalize and incorporate refine_map entries
    for (chrom, old_pos), new_pos in refine_map.items():
        # Match the (chrom, new_pos) structure of pos_mapping
        merged_mapping[(chrom, float(old_pos))] = (chrom, float(new_pos))
    merged_mapping = flatten_endpoint_mapping(merged_mapping)

    # print("##########################################4")

    break_total_updated = break_total.copy()
    # Define a row function to replace the first two columns
    def replace_coordinates(row):
        current_key = (row['ref_chr'], row['pos'])
        if current_key in merged_mapping:
            new_chr, new_pos = merged_mapping[current_key]
            row['ref_chr'] = new_chr
            row['pos'] = new_pos
        return row

    
    def replace_region_coordinates(row):
        chrom = row['Chromosome']
        start_key = (chrom, float(row['Start']))
        if start_key in merged_mapping:
            # merged_mapping format: {(old_chr, old_pos): (new_chr, new_pos)}
            _, new_start = merged_mapping[start_key]
            row['Start'] = int(new_start) # Restore integer genomic coordinates
        end_key = (chrom, float(row['End']))
        if end_key in merged_mapping:
            _, new_end = merged_mapping[end_key]
            row['End'] = int(new_end)
        return row



    def replace_region_coordinates_q(row):
        chrom = row['q_Chromosome']
        start_key = (chrom, float(row['q_Start']))
        if start_key in merged_mapping:
            # merged_mapping format: {(old_chr, old_pos): (new_chr, new_pos)}
            _, new_start = merged_mapping[start_key]
            row['q_Start'] = int(new_start) # Restore integer genomic coordinates
        end_key = (chrom, float(row['q_End']))
        if end_key in merged_mapping:
            _, new_end = merged_mapping[end_key]
            row['q_End'] = int(new_end)
        return row

    END['Chromosome'] = END.iloc[:, 0]
    END['Start'] = END.iloc[:, 1]
    END['End'] = END.iloc[:, 2]
    END['q_Chromosome'] = END.iloc[:, 4]
    END['q_Start'] = END.iloc[:, 5]
    END['q_End'] = END.iloc[:, 6]


    # Apply replacements
    break_total_updated = break_total_updated.apply(replace_coordinates, axis=1)
    break_total_updated = break_total_updated.groupby(['ref_chr', 'pos'])['freq_lis'].agg(
        lambda x: list(set([item for sublist in x for item in sublist]))
    ).reset_index()
    break_total_updated['freq_count'] = break_total_updated['freq_lis'].str.len()
    
    #### Begin revised implementation
    # END['Chromosome'] = END.iloc[:, 0]
    # END['Start'] = END.iloc[:, 1]
    # END['End'] = END.iloc[:, 2]
    # END=END.apply(replace_region_coordinates, axis=1)

    END=END.apply(replace_region_coordinates, axis=1)
    END=END.apply(replace_region_coordinates_q, axis=1)

    FIL=break_total_updated[break_total_updated['freq_count']<fre_filter][['ref_chr','pos']]
    # print("FIL")
    # print(END.iloc[:,[0,1,2,4,5,6]])
    # print(FIL)
    merged = END.merge(FIL, left_on='Chromosome', right_on='ref_chr', suffixes=('', '_fil'))
    merged2 = END.merge(FIL, left_on='que_chr', right_on='ref_chr', suffixes=('', '_fil'))

    ## Remove alignments with a rare breakpoint at either end
    result = pd.concat([
        merged[merged['pos'] == merged['End']][['que_chr', 'que_start', 'que_end']],
        merged[merged['pos'] == merged['Start']][['que_chr', 'que_start', 'que_end']]
    ], axis=0)  # axis=0 concatenates rows
    result2 = pd.concat([
        merged2[merged2['pos'] == merged2['que_start']][['que_chr', 'que_start', 'que_end']],
        merged2[merged2['pos'] == merged2['que_end']][['que_chr', 'que_start', 'que_end']]
    ], axis=0)  # axis=0 concatenates rows

    del_sam_reg= pd.concat([result,result2]).drop_duplicates() ###Sample regions to remove
    # del_sam_reg= result.drop_duplicates() ###Sample regions to remove
    # print(del_sam_reg)
    key_del = set(zip(del_sam_reg["que_chr"], del_sam_reg["que_start"], del_sam_reg["que_end"]))
    ## Exclude these sample regions first
    GAP=alreg
    gr_alreg = pr.PyRanges(GAP)
    gr_del = pr.PyRanges(del_sam_reg.rename(columns={
        'que_chr': 'Chromosome', 
        'que_start': 'Start', 
        'que_end': 'End'
    }))
    # print("*************")
    # print(gr_del)
    if gr_del.empty:
        print("*************")
    else:
        counts = gr_del.merge().df['Chromosome'].value_counts()
        multiple_rows_samples = counts[counts > 1]
        print("Samples with multiple records:")
        print(multiple_rows_samples)
        result_df = (
            gr_del.merge()
            .df.groupby("Chromosome")
            .agg(Start=("Start", "min"), End=("End", "max"))
            .reset_index()
        )
        result_df['freq']=result_df['Chromosome'].map(can_fre).pipe(pd.to_numeric)
        result_df['freq'] = pd.to_numeric(result_df['freq'], errors='coerce').astype('Int64')
        print("High-frequency samples:")
        x=result_df[result_df['freq']>10]
        print(x)
        gr_del=pr.PyRanges(result_df)
    
    gr_del.df.to_csv(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@DEL.sam.reg"),index=False,header=0,sep="\t")
    GAP = gr_alreg.subtract(gr_del).df 
    SAM_lenn=0
    lenn=0
    # print("mmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmmnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnn")
    if GAP.empty:
        with open(summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt"), "w") as f:
            f.write(f"{region}\t{1}\tempty\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
        with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt"), "w") as f:
            f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t0\tno\n") ## Alignment counts before and after filtering rare alignments and corresponding blocks
        # with open("./summ/"+region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt", "w") as f:
        #     f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t{lenn}\t{lenbef}\n") ## Alignment counts before and after filtering rare alignments and corresponding blocks
        return None
    
    ### Step 1. Recompute after excluding node-based outlier regions in gr_del
    # print(GAP)
    GAP['pro_lis']=",".join(set(GAP['Chromosome']))
    GAP['Gap_Length']=GAP['End']-GAP['Start']
    GAP['freq']=GAP['Chromosome'].map(can_fre).pipe(pd.to_numeric)
    GAP['freq'] = pd.to_numeric(GAP['freq'], errors='coerce')
    GAP = GAP.sort_values(by='freq', ascending=False)
    GAP = GAP.drop(columns=['freq'])
    ################Begin iteration
    initial_gaps=GAP
    queue = initial_gaps[['Chromosome', 'Start', 'End','pro_lis']].values.tolist()
    final_break_df = []
    while queue:
        curr_chrom, curr_start, curr_end,curr_lis = queue.pop(0)
        others = [n for n in curr_lis.split(",") if n != curr_chrom]
        found_segments = iter_mer_n(others, curr_chrom, curr_start, curr_end,can_dict,non_uniq_node,key_del)
        found_segments['freq'] = found_segments['que_chr'].map(can_fre).pipe(pd.to_numeric)
        # Check for new query gaps as well as filled reference gaps
        # Extend update_GAP
        if found_segments.empty:
            continue
        final_break_df.append(found_segments)
        n_GAP=update_GAP_n(initial_gaps,found_segments,final_break_df)  ##
        initial_gaps=n_GAP
        if not initial_gaps.empty:
            initial_gaps['freq'] = initial_gaps['Chromosome'].map(can_fre).pipe(pd.to_numeric)
            initial_gaps['freq'] = pd.to_numeric(initial_gaps['freq'], errors='coerce')
            initial_gaps = initial_gaps.sort_values(by='freq', ascending=False)
            initial_gaps = initial_gaps.drop(columns=['freq'])
            queue = initial_gaps[['Chromosome', 'Gap_Start', 'Gap_End','pro_lis']].values.tolist()
        else:
            queue=[]
    if not final_break_df:
        write_empty_region_summary(region, SAM_lenbef, SAM_lenn)
        return None
    END=pd.concat(final_break_df)
    END['Chromosome'] = END.iloc[:, 0]
    END['Start'] = END.iloc[:, 1]
    END['End'] = END.iloc[:, 2]
    END=END.apply(replace_region_coordinates, axis=1)
    gr = pr.PyRanges(END)
    ref_merge_reg = gr.merge().df
    atomic_df2 =gene_break_df_by_chromosome_n(END, ref_merge_reg)
    ### Step 2. Build blocks and collect rare haplotype edges in delsam
    atomic_df2['pro_lis']=",".join(can_dict.keys())
    # Some valid no-split branches return coordinates without this temporary
    # bookkeeping column.  It is not part of the downstream schema.
    atomic_df2 = atomic_df2.drop(columns=['atomic_length'], errors='ignore')
    atomic_df2.columns=['Chromosome', 'Start', 'End','pro_lis']
    queue = atomic_df2[['Chromosome', 'Start', 'End','pro_lis']].values.tolist()
    atomic_df2['block']=atomic_df2['Chromosome'].astype(str) + ":" + atomic_df2['Start'].astype(str) + "-" + atomic_df2['End'].astype(str)
    id_series, uniques = pd.factorize(atomic_df2['block'])
    chr_to_id_map = dict(zip(uniques, range(len(uniques))))
    final_break_df=[]
    while queue:
        curr_chrom, curr_start, curr_end,curr_lis = queue.pop(0)
        others = curr_lis.split(",")
        found_segments = iter_mer_n2(others, curr_chrom, curr_start, curr_end,can_dict,non_uniq_node,key_del)
        if len(found_segments)==0:
            continue
        final_break_df.extend(found_segments)
    n_END=pd.DataFrame(final_break_df)
    if n_END.empty:
        # No sample supports an atomic-edge traversal.  This is not evidence
        # for deleting a sample: retain all samples and continue to stage 3.
        print("No block edges available for support filtering; retaining all samples.")
        delsam=[]
    else:
        n_END[0] = n_END[0].map(chr_to_id_map)
        n_END_sorted = n_END.sort_values(by=[4, 5], ascending=[True, True])
        n_END_sorted[[0,4,5,6]]
        n_END_sorted['fre']=n_END_sorted[4].map(can_fre).pipe(pd.to_numeric)
        edge_weighted_counts = defaultdict(float)  # Use int for integral frequencies
        edge_to_samples = defaultdict(list)  # Store samples per edge
        for chrom, group in n_END_sorted.groupby(4):
            sample_weight = can_fre[list(group[4])[0]]
            path = ["E"] + group[0].astype(str).tolist() + ["E"]
            for i in range(len(path) - 1):
                u, v = path[i], path[i + 1]
                if u == "E" or v == "E":
                    edge = (u, v) if u == "E" else (v, u)
                else:
                    edge = (u, v) if str(u) < str(v) else (v, u)
                edge_weighted_counts[edge] += sample_weight
                edge_to_samples[edge].append(chrom)
        low_support_edges = {edge: count for edge, count in edge_weighted_counts.items() if count < fre_filter}
        print("Low-support edges and weights:", low_support_edges)
        # Output: {('E', '4'): 1.0}
        delsam=[]
        for edge in low_support_edges:
            samples = edge_to_samples[edge]
            delsam.extend(samples)
    pd.DataFrame(delsam).to_csv(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@DEL.sam.reg2"),index=False,header=0,sep="\t")
    ### Step 3. Filter rare samples from step 2
    gr_alreg = pr.PyRanges(alreg)
    gr_alreg = gr_alreg[~gr_alreg.Chromosome.isin(delsam)]
    GAP = gr_alreg.subtract(gr_del).df 
    if GAP.empty:
        with open(summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt"), "w") as f:
            f.write(f"{region}\t{1}\tempty\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
        with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt"), "w") as f:
            f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t0\tno\n") ## Alignment counts before and after filtering rare alignments and corresponding blocks
        # with open("./summ/"+region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt", "w") as f:
        #     f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t{lenn}\t{lenbef}\n") ## Alignment counts before and after filtering rare alignments and corresponding blocks
        return None
    GAP['pro_lis']=",".join(set(GAP['Chromosome']))
    GAP['Gap_Length']=GAP['End']-GAP['Start']
    GAP['freq']=GAP['Chromosome'].map(can_fre).pipe(pd.to_numeric)
    GAP['freq'] = pd.to_numeric(GAP['freq'], errors='coerce')
    GAP = GAP.sort_values(by='freq', ascending=False)
    GAP = GAP.drop(columns=['freq'])
    ################Begin iteration
    initial_gaps=GAP
    queue = initial_gaps[['Chromosome', 'Start', 'End','pro_lis']].values.tolist()
    final_break_df = []
    while queue:
        curr_chrom, curr_start, curr_end,curr_lis = queue.pop(0)
        others = [n for n in curr_lis.split(",") if n != curr_chrom]
        found_segments = iter_mer_n(others, curr_chrom, curr_start, curr_end,can_dict,non_uniq_node,key_del)
        found_segments['freq'] = found_segments['que_chr'].map(can_fre).pipe(pd.to_numeric)
        # Check for new query gaps as well as filled reference gaps
        # Extend update_GAP
        if found_segments.empty:
            continue
        final_break_df.append(found_segments)
        n_GAP=update_GAP_n(initial_gaps,found_segments,final_break_df)  ##
        initial_gaps=n_GAP
        if not initial_gaps.empty:
            initial_gaps['freq'] = initial_gaps['Chromosome'].map(can_fre).pipe(pd.to_numeric)
            initial_gaps['freq'] = pd.to_numeric(initial_gaps['freq'], errors='coerce')
            initial_gaps = initial_gaps.sort_values(by='freq', ascending=False)
            initial_gaps = initial_gaps.drop(columns=['freq'])
            queue = initial_gaps[['Chromosome', 'Gap_Start', 'Gap_End','pro_lis']].values.tolist()
        else:
            queue=[]
    if not final_break_df:
        write_empty_region_summary(region, SAM_lenbef, SAM_lenn)
        return None
    END=pd.concat(final_break_df)
    END['Chromosome'] = END.iloc[:, 0]
    END['Start'] = END.iloc[:, 1]
    END['End'] = END.iloc[:, 2]
    END=END.apply(replace_region_coordinates, axis=1)
    gr = pr.PyRanges(END)
    ref_merge_reg = gr.merge().df
    atomic_df2 =gene_break_df_by_chromosome_n(END, ref_merge_reg)
    #####End revised implementation
    df1 = END[['ref_chr','ref_start','ref_end']].set_axis(["ref_chr",'ref_start','ref_end'], axis=1)
    df2 = END[['que_chr','que_start','que_end']].set_axis(["ref_chr",'ref_start','ref_end'], axis=1)
    res = pd.concat([df1, df2], ignore_index=True).drop_duplicates()
    flattened_datadf0=gene_seg_color(res,can_dict)
    # print(flattened_datadf0)
    # if clustered_pr.df.empty:
    #     with open("./after/"+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt", "w") as f:
    #         f.write(f"{region}\t{id_1}\t{id_2}\t{1}\tempty\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
    #     with open(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt", "w") as f:
    #         f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t{lenn}\t{lenbef}\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
    #     return None
    # else:
        # atomic_df2 =gene_break_df_by_chromosome(break_total_updated, ref_merge_reg_updated, fre_filter)
        #atomic_df2 = generate_atomic_blocks2(clustered_pr.df) ###Inspect blocks in overlapping clusters
    # print("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
    # print(atomic_df2)
    atomic_df2.to_csv(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+".seg_len.csv"),index=False,header=0,sep=",")
    id_3=len(atomic_df2)
    if atomic_df2.empty:
        with open(summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt"), "w") as f:
            f.write(f"{region}\t{1}\tempty\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
        with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt"), "w") as f:
            f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t0\tno\n") ## Alignment counts before and after filtering rare alignments and corresponding blocks
        # with open("./summ/"+region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt", "w") as f:
        #     f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t{lenn}\t{lenbef}\n") ## Alignment counts before and after filtering rare alignments and corresponding blocks
        return None
    
    SAM_lenn=0  ###Count samples at the merged nodes
    lenn=0  ##Sample lengths after merging
    templates = {}
    flattened_datadf=gene_seg_color(atomic_df2,can_dict,templates)
    id_3=len(atomic_df2)
    flattened_datadf.columns=['seg','group']
    ##Count samples retained across final segments
    # alseg=set(list(flattened_datadf['seg']))
    alseg=set(list(flattened_datadf0[0]))
    sta_sam=[]
    ALSAM=[]
    for index, row in data_al.iterrows():
        name=row[7]   #row[7]
        numbers = re.findall(r'\d+', row[2])
        numbers_set=set(numbers)
        a=pd.DataFrame({'fa': list(map(fasta_dict_init.get, numbers))}, index=numbers)
        a['base_count'] = a['fa'].apply(lambda x: len(x))
        if len(numbers_set & set(numbers))>0:
            mask = a.index.isin(alseg)
            a['retained_seg'] = np.where(mask, a['base_count'], 0)
        else:
            a['retained_seg']=0
        sta_sam.append([name,sum(a['base_count']),sum(a['retained_seg'])])
        ALSAM.append(name)
    STA=pd.DataFrame(sta_sam)
    # print(STA)

    SAM_lenn=len(set(STA[0])) ###Count samples at the merged nodes
    SAM_lenbef=len(set(ALSAM)) ###Sample count before merging
    lenbef=sum(STA[1]) ##Sample lengths before merging
    lenn=sum(STA[2])  ##Sample lengths after merging
    lenratio=np.mean(STA[2]/STA[1])
    with open(summ_file(region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt"), "w") as f:
        f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t{lenratio}\tvali\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
    # with open("./summ/"+region+"@"+str(fre_filter)+"@"+str(mer_para)+"@"+"_sta_fre.txt", "w") as f:
    #     f.write(f"{region}\t{SAM_lenn}\t{SAM_lenbef}\t{lenn}\t{lenbef}\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
    gene_color(flattened_datadf,region,templates)
    with open(summ_file("@"+str(fre_filter)+"@"+str(mer_para)+"@"+region+"_summary.txt"), "w") as f:
        f.write(f"{region}\t{id_3}\tcomplete\n") ## Count alignments before and after rare alignment filtering and count resulting blocks
    return None




# input_file = file_in #"pathin.1M"
# with open(input_file, 'r') as f:
#     formatted_lines = [
#         f"{parts[0]}:{parts[1]}-{parts[2]}" 
#         for line in f 
#         if (parts := line.strip().split()) and len(parts) >= 3
#     ]


# sdpa=pd.read_csv("Sregional.node",sep="\t",header=None)
# group_dict1 = sdpa.groupby(2)[3].apply(set).to_dict()

# for region in formatted_lines:
#     para_iden(region)

total_regions = len(formatted_lines)
progress_interval = max(1, args.progress_seconds)
started_at = time.monotonic()
last_report_at = started_at
completed_regions = 0

print(
    f"[CHAIN] start regions={total_regions} workers={args.t} "
    f"max_chain_span={args.max_chain_span} progress_every={progress_interval}s",
    flush=True,
)

with concurrent.futures.ProcessPoolExecutor(max_workers=int(args.t)) as executor:
    pending = {executor.submit(para_iden, region): region for region in formatted_lines}
    while pending:
        done, pending = concurrent.futures.wait(
            pending,
            timeout=progress_interval,
            return_when=concurrent.futures.FIRST_COMPLETED,
        )
        for future in done:
            future.result()
            completed_regions += 1

        now = time.monotonic()
        if now - last_report_at >= progress_interval or not pending:
            elapsed = now - started_at
            rate = completed_regions / elapsed if elapsed else 0.0
            remaining = total_regions - completed_regions
            eta = remaining / rate if rate else float('inf')
            eta_text = "unknown" if eta == float('inf') else f"{eta / 60:.1f}m"
            print(
                f"[CHAIN] progress={completed_regions}/{total_regions} "
                f"pending={len(pending)} elapsed={elapsed / 60:.1f}m "
                f"rate={rate:.3f} regions/s eta={eta_text}",
                flush=True,
            )
            last_report_at = now





# with open("06.gene_BLOCK.OK","w") as f:
#     f.write("block generation step finished successfully\n")

