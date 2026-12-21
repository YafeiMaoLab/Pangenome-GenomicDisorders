
import json
import re
import pandas as pd
import argparse
import pandas as pd
import numpy as np
from sklearn.cluster import DBSCAN
from sklearn.preprocessing import StandardScaler
import argparse
import networkx as nx
from pathlib import Path
import os
import sys
parser = argparse.ArgumentParser(description='MERGR')
parser.add_argument('--threads', help='threads')
parser.add_argument('--chr', help='chromosome')


args = parser.parse_args()








paths = ["STA.END", "lar.STA"]
dfs = []
for p in paths:
    if os.path.isfile(p) and os.path.getsize(p)>0:
        dfs.append(pd.read_csv(p, sep=r"\s+", header=None, names=range(4), engine="python")[0])

all_key = list(pd.concat(dfs)) if dfs else []



log_dir = Path("./log")
dup_regions = [
    log_file.read_text(encoding="utf-8").strip() 
    for log_file in log_dir.glob("*dup.log") 
    if log_file.read_text(encoding="utf-8").strip()
]
common_keys = list(set(all_key) & set(dup_regions))

if len(common_keys)==0:    
    with open("04.dup_spli.OK", "w") as f:
        f.write("dup path split step finished successfully\n")
    sys.exit(0)




def para(reg):
    pink_nodes,fasta_dict=find_backbone(reg)
    with open('./filt_out_PATH/'+reg+".path.dou.bef", 'r', encoding='utf-8') as f:
        lines = f.readlines()
    n_lis=[]
    for line in lines:
        line_list = line.strip().split('\t')
        pa=line_list[2]
        samname=line_list[1]
        numbers = re.findall(r'\d+', pa)
        symbols = re.findall(r'[+-]',pa)
        s = pd.Series(numbers)
        is_dup = s.duplicated(keep=False)
        if len(s[is_dup])==0:
            n_lis.append([line_list[0],line_list[1],line_list[2],line_list[3],line_list[4],line_list[5],line_list[6],line_list[7],"syn","*"])
            continue
        print(samname)
        end = pd.DataFrame({'fa': list(map(fasta_dict.get, numbers))}, index=numbers)
        end['fa'] = end['fa'].fillna('NA')
        end['ori']=symbols
        end['base_count'] = end['fa'].apply(lambda x: len(x))
        end['pos']=end['base_count'].cumsum()
        end['pos_s']=end['pos']-end['base_count']
        end['node']=end.index
        end_init=end.copy()
        middle= end[end['node'].isin(pink_nodes)].copy()
        end=pd.concat([end.iloc[[0]], middle, end.iloc[[-1]]]).drop_duplicates()
        df_plot = end.reset_index(drop=True)
        unique_nodes = df_plot['node'].unique()
        node_map = {node: i + 1 for i, node in enumerate(unique_nodes)}
        df_plot['mapped_node'] = df_plot['node'].map(node_map)
        df_plot["mapped_node_ori"]=df_plot['ori']+df_plot["mapped_node"].astype("str")
        df_plot["mapped_node_ori"]=df_plot["mapped_node_ori"].astype(int)
        df_plot_indexed = df_plot.reset_index()
        df_plot_indexed['cluster'] = -1
        global_cluster_offset = 0
        for strand, group in df_plot_indexed.groupby('ori'):
            if group.empty:
                continue
            data_for_clustering = group[['index', 'mapped_node_ori']].values
            scaler = StandardScaler()
            X_scaled = scaler.fit_transform(data_for_clustering)
            db = DBSCAN(eps=0.01, min_samples=1)
            clusters = db.fit_predict(X_scaled)
            df_plot_indexed.loc[group.index, 'cluster'] = clusters + global_cluster_offset
            if len(clusters) > 0:
                global_cluster_offset = (clusters + global_cluster_offset).max() + 1
        df_plot['cluster'] = df_plot_indexed['cluster'].values
        summ=summary_df_cluster(df_plot)
        summ['clus_n'] = 0
        S_init = summ.loc[0, 'Genome_Start']
        E_init = summ.loc[0, 'Genome_End']
        NODE_INIT = list(df_plot[(df_plot['pos_s'] >= S_init) & (df_plot['pos'] <= E_init)]['node'])
        clus_n = 0
        summ.loc[0, 'clus_n'] = clus_n
        for i in range(1, len(summ)):
            S = summ.loc[i, 'Genome_Start']
            E = summ.loc[i, 'Genome_End']
            NODELI = list(df_plot[(df_plot['pos_s'] >= S) & (df_plot['pos'] <= E)]['node'])
            combined_nodes = NODE_INIT + NODELI
            if len(combined_nodes) == len(set(combined_nodes)):
                NODE_INIT = combined_nodes
                summ.loc[i, 'clus_n'] = clus_n
            else:
                clus_n += 1
                summ.loc[i, 'clus_n'] = clus_n
                NODE_INIT = NODELI
        summ_merged = summ.groupby('clus_n').agg({
            'Genome_Start': 'min',
            'Genome_End': 'max'
        }).reset_index()
        for row in summ_merged.itertuples():
            s = row.Genome_Start
            e = row.Genome_End
            can=end_init[(end_init['pos_s']>=s) & (end_init['pos']<=e)]
            P_n=",".join(can['node'].astype(str)+can['ori'])
            NAME=samname+"@"+str(s)+"@"+str(e)
            n_lis.append([len(can['node']),NAME,P_n,"*",line_list[4],line_list[5],line_list[6],line_list[7],"dup",samname])
    out=pd.DataFrame(n_lis)
    out.to_csv('./filt_out_PATH/'+reg+".dup.path.dou.bef", sep="\t", index=False, header=False)
    return None

def dbscan_png(df_plot,file):
    plt.figure(figsize=(14, 7))
    noise = df_plot[df_plot['cluster'] == -1]
    clustered = df_plot[df_plot['cluster'] != -1]
    plt.scatter(noise.index, noise['mapped_node_ori'], c='lightgray', s=1, alpha=0.2, label='Noise')
    scatter = plt.scatter(
        clustered.index, 
        clustered['mapped_node_ori'], 
        c=clustered['cluster'], 
        s=2, 
        cmap='tab20', 
        alpha=0.8
    )
    plt.title('Genomic Path Trace - DBSCAN 2D Clustered')
    plt.xlabel('Path Index (Step)')
    plt.ylabel('Mapped Node ID')
    plt.grid(True, linestyle='--', alpha=0.4)
    plt.colorbar(scatter, label='Segment Cluster ID')
    plt.savefig('./'+file+'_dbscan_2d_colored.png', dpi=300, bbox_inches='tight')
    print(f"Clustering complete. Identified {len(set(clusters)) - (1 if -1 in clusters else 0)} path segments.")
    return None


def summary_df_cluster(df):
    G_START, G_END, C_ID = df.columns[4], df.columns[3], df.columns[-1]
    results = []
    if not df.empty:
        curr_c = df.loc[0, C_ID]
        curr_len = 0
        seg_start = df.loc[0, G_START]
        for i in range(len(df)):
            row_c = df.loc[i, C_ID]
            row_l = df.loc[i, G_END] - df.loc[i, G_START]
            if row_c == curr_c:
                curr_len += row_l
                seg_end = df.loc[i, G_END]
            else:
                results.append({'Cluster_ID': curr_c, 'Total_Length': curr_len, 'Genome_Start':seg_start, 'Genome_End':seg_end})
                curr_c, curr_len = row_c, row_l
                seg_start, seg_end = df.loc[i, G_START], df.loc[i, G_END]
        results.append({'Cluster_ID': curr_c, 'Total_Length': curr_len, 'Genome_Start':seg_start, 'Genome_End':seg_end})
    summary_df = pd.DataFrame(results)
    return summary_df






def merge_by_size_priority(df, gap_threshold=1000):
    df[['Start', 'End']] = df['Genome_Range'].str.split('-', expand=True).astype(int)
    size_rank = df[df['Cluster_ID'] != -1].groupby('Cluster_ID')['Total_Length'].sum().sort_values(ascending=False)
    for cid in size_rank.index:
        while True:
            indices = df[df['Cluster_ID'] == cid].index.tolist()
            if len(indices) < 2:
                break
            merged_in_this_round = False
            for k in range(len(indices) - 1):
                idx1, idx2 = indices[k], indices[k+1]
                gap = df.loc[idx2, 'Start'] - df.loc[idx1, 'End']
                if gap < gap_threshold:
                    new_start = df.loc[idx1, 'Start']
                    new_end = df.loc[idx2, 'End']
                    df.at[idx1, 'End'] = new_end
                    df.at[idx1, 'Total_Length'] = new_end - new_start
                    df.at[idx1, 'Genome_Range'] = f"{new_start}-{new_end}"
                    rows_to_drop = list(range(idx1 + 1, idx2 + 1))
                    df = df.drop(rows_to_drop).reset_index(drop=True)
                    merged_in_this_round = True
                    break
            if not merged_in_this_round:
                break
    return df







def find_backbone(reg):
    gfa_path = "./GFA/"+reg+".final.gfa"
    G = nx.DiGraph()
    S_node={}
    with open(gfa_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            if cols[0] == "L":
                u = cols[1]
                v = cols[3]
                G.add_edge(u, v)
            if cols[0] == "S":
                S_node[cols[1]]=cols[2]
    G_und = G.to_undirected()
    pink_nodes=[]
    idx=0
    for i in G.nodes:
        idx=idx+1
        nodes = nx.single_source_shortest_path_length(G_und, i, cutoff=2).keys()
        local_sub_undirected = G_und.subgraph(nodes)
        x=list(nx.articulation_points(local_sub_undirected))
        pink_nodes.extend(list(set(x) & set([i])))
    return pink_nodes,S_node

def vali_dup(reg):
    AL_STA=[]
    with open('./filt_out_PATH/'+reg+".dup.path.dou.bef", 'r', encoding='utf-8') as f:
        lines = f.readlines()
    for line in lines:
        line_list = line.strip().split('\t')
        if line_list[-2]=="syn":
            continue
        pa=line_list[2]
        samname=line_list[1]
        numbers = re.findall(r'\d+', pa)
        s = pd.Series(numbers)
        is_dup = s.duplicated(keep=False)
        AL_STA.append([samname,len(numbers),len(s[is_dup]),line_list[-6],line_list[-3]])
    return AL_STA




import multiprocessing as mp
with mp.Pool(processes=int(args.threads)) as pool:
    results = pool.map(para, common_keys)

x=[]
for reg in common_keys:
    print(reg)
    x.extend(vali_dup(reg))

a=pd.DataFrame(x)
a.to_csv("STA.dup.init", sep="\t", index=False, header=False)
sta_dup=a[[3,4]].value_counts().reset_index(name="dup_count")
sta_dup.to_csv("STA.dup", sep="\t", index=False, header=False)




