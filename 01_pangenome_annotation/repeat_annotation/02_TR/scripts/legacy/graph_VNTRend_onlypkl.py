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
import sys
import msgpack


parser = argparse.ArgumentParser(description='Pan-VNTR')
# parser.add_argument('--CHR', help='chromsome')
parser.add_argument('--script', help='script of VNTR calculation')
# parser.add_argument('--T2Tpos', help='segment of T2T')
# parser.add_argument('--vntr', help='VNTR')
parser.add_argument('--w', help='the fold of W path')
parser.add_argument('--CHR', help='chromosome name')
# parser.add_argument('--json', help='the file of json')
# parser.add_argument('--s', help='reruns')
# parser.add_argument('--e', help='rerune')
args = parser.parse_args()

sys.path.append(args.script)  ##'/home/jmhan/project/APG/github_final/01_1p36/index_construction/script/intra_seg/'
from vntr_fun import *



# trfpath=args.vntr
trfpath="can.VNTR.pos"
# trfdf = pd.read_csv(trfpath,sep="\t",header=None)
# trfdf['add'] = trfdf[0] + ":" + trfdf[1].astype(str) + "-" + trfdf[2].astype(str)
# delreg = pd.read_csv("del.reg",sep="\t",header=None)
# ou=trfdf[~trfdf['add'].isin(delreg[0])]
# ou = ou.drop('add', axis=1)
# ou.to_csv("can.VNTR.pos", index=False, sep="\t", header=False)

# CHRn=args.CHR
allWfold=args.w
CHRn=args.CHR
T2Tchmpos=allWfold+"spli_reg/"+CHRn+".posCHM.txt"   #"/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/spli_reg/chr17.posCHM.txt"
dbfile= allWfold+"seg_db"  #"/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/seg_db"

#T2Tchmpos="/home/jmhan/project/APG/github_final/01_1p36/DATA/graph/reg.posCHM.txt"

T2Tpos = pd.read_csv(T2Tchmpos,sep="\t",header=None)
# T2Tcen = pd.read_csv("/share/home/zhanglab/user/maoyafei/data/chm13v2.0.refine.sat.bed",sep="\t",header=None)
# T2Tcen.columns=['chr','ref_start','ref_end']
# cenlines=int(list(T2Tcen[T2Tcen['chr']==CHRn]['ref_start'])[0])
# cenlinee=int(list(T2Tcen[T2Tcen['chr']==CHRn]['ref_end'])[0])
T2Tpos.columns=["CHR","start_position","end_position","node","orient"]
T2Tpos['node'] = T2Tpos['node'].astype(str)
node_to_start_dict = T2Tpos.set_index('node')['start_position'].to_dict() ##存放了T2T的node对应的位置信息
pos_to_start_dict = T2Tpos.set_index('start_position')['node'].to_dict() ##存放了T2T的node对应的位置信息
allnode=T2Tpos['node']
allnodeset=set(allnode)
######### allnodeset=set([str(node) for node in allnodeset])


############下面这个是HPRC的结果
### 下面的处理路径都在/home/jmhan/pangenome/WGSfea/SDsim/chr1/
### less -S chr1.vcf  |cut -f 1-4,8 |less -S |sed 's/AT=/\t/g'|sed 's/;NS/\t/g' |less -S |cut -f 1-4,6 |less -S |grep -v "^#" |less -S >chr1.simply
### less -S chr1.simply  |awk 'OFS="\t"{print $1,$2,$2+length($4)-1,$0}' |less -S >chr1.simply.bed
### bedtools intersect -a chr1.simply.bed -b /home/jmhan/breakpoints/trf/test/vntrpri.bed -wa|less -S >chr1.vntr.vcfcor
### less -S /home/jmhan/pangenome/WGSfea/allW/CHM13.Wallposend.tsv |awk '$1=="chr1"' >CHM13.chr1.Wallposend.tsv



# with open(args.json, 'rt', encoding='utf-8') as gz_file:  ##'/home/jmhan/project/APG/github_final/01_1p36/DATA/graph/reg.json'
#     fasta_dict = json.load(gz_file)


import lmdb
env = lmdb.open(dbfile, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)  # 


# vntrnode = pd.read_csv("vntrinter.node",sep="\t",header=None)
# vntrnodelist=list(vntrnode[0])

dic = pd.read_csv(allWfold+"/cor_name.bed",sep="\t",header=None)


directory_path = allWfold+"/Wpath/"
dic['path'] = dic.apply(lambda row: f"{directory_path}{row[0]}/{row[1]}_{CHRn}.W", axis=1)

Wfile_list =list(dic['path'])

###上面这个有点大了，分成五个list运行吧
def split_list(lst, n):
    k, m = divmod(len(lst), n)
    return [lst[i * k + min(i, m):(i + 1) * k + min(i + 1, m)] for i in range(n)]


##test一下



def df_fa(daf):
	fa_series = daf.loc[daf['ori'] == '<', 'fa']
	fa_series = fa_series.apply(lambda x: str(Seq(x).reverse_complement()))
	daf.loc[daf['ori'] == '<', 'fa'] = fa_series
	samseq=''.join(daf['fa'])
	return samseq










def find_pos(node, sampleW): ##这里的sampleW是一个样本的所有染色体组成的字典
    samwhich = []
    pathnow = []
    for path, samname in sampleW.items():
        nodelis=path.replace('<', ' ').replace('>', ' ').split()
        if node in nodelis:  # 修改为使用 `in` 检查
            pathnow.append(path)
            samwhich.append(samname)
            return pathnow, samwhich
    return []




def find_specipos(node,pa):
	plist=[">"+node+">",">"+node+"<","<"+node+"<","<"+node+">"]
	for nop in plist:
		whi=pa.find(nop)
		if whi!=-1:
			return [whi,whi+len(nop)]
	




def find_chr_pa(allnodeset, sampleW): ##这里的sampleW是一个样本的所有染色体组成的字典
    samchr=[]
    for path, samname in sampleW.items():
        nodelis=path.replace('<', ' ').replace('>', ' ').split()
        if len(allnodeset & set(nodelis))!=0:  # 修改为使用 `in` 检查
            samchr.append(samname)
    return samchr



# def test_intersect(lis):
# 	new_lis=list(range(lis[0][0],lis[0][1]+1))
# 	new_tup=[(lis[0])]
# 	for li in range(1,len(lis)):
# 		ne=list(range(lis[li][0],lis[li][1]+1))
# 		if len(set(ne)&set(new_lis))/len(set(ne))>=0.7:
# 			continue
# 		else:
# 			new_lis.extend(ne)
# 			new_tup.append((lis[li]))
# 	return new_tup
	




def process_file(file):
    print(file)
    with open(file, 'r') as f:
        lines = f.readlines()
    aldic = {}
    for line in lines:
        line_list = line.strip().split('\t')
        samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
        aldic[line_list[6]] = samname
    return aldic


def process_file2(file):
    print(file)
    with open(file, 'r') as f:
        lines = f.readlines()
    local_dict = defaultdict(list)  # 使用局部字典减少锁竞争
    for line in lines:
        line_list = line.strip().split('\t')
        samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
        # if samname in chrpathsam:
        nodelist = (line_list[6]).replace('<', ' ').replace('>', ' ').split()
        local_dict[samname] = nodelist
    return local_dict

def process_file3(file):
    print(file)
    with open(file, 'r') as f:
        lines = f.readlines()
    local_dict = defaultdict(list)  # 使用局部字典减少锁竞争
    for line in lines:
        line_list = line.strip().split('\t')
        samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
        # if samname in chrpathsam:
        local_dict[samname] = line_list[6]
    return local_dict



def process_file4(target_value,lines):
    print(target_value)
    values = np.fromiter(interdict[target_value].values(), dtype=int)
    sorted_values=np.sort(values)
    local_canpos = defaultdict(list)
    for line in lines:
        allduc={}
        split_line = line.strip().split("\t")
        CHR=split_line[0]
        if CHR!=CHRn:
            continue
        start=int(split_line[1])
        end=int(split_line[2])
        name=CHR+"_"+str(start)+"_"+str(end)
        startsam=np.searchsorted(sorted_values, start)
        if startsam==0 or startsam==len(sorted_values): ##所以相当于是忽略了边界因素？还没想清楚
            continue
        endsam=np.searchsorted(sorted_values, end)
        if endsam==0 or endsam==len(sorted_values):
            continue
        spos=sorted_values[startsam-1]
        epos=sorted_values[endsam]
        allduc[target_value]=[pos_to_start_dict[spos],pos_to_start_dict[epos]]
        local_canpos[name].append(allduc)
    return local_canpos

		

def process_sample(sampledic):
    result = find_chr_panew(allnodeset, sampledic)
    print(result)  # 确保缩进正确
    return result

def find_chr_panew(allnodeset, sampleW): ##这里的sampleW是一个样本的所有染色体组成的字典
    samchr=[]
    for path, samname in sampleW.items():
        nodelis=path.replace('<', ' ').replace('>', ' ').split()
        if not set(nodelis).isdisjoint(allnodeset):  # 修改为使用 `in` 检查
            samchr.append(samname)
    return samchr

def df2hapdf(df_combined,df_mark_zerodf):
	df_combined['intefa'] = None
	df_filtered = df_combined[df_combined['mark'] != 0]
	concatenated_values = (
		df_filtered.groupby('mark')['newfa']
		.apply(lambda x: ''.join(x.dropna()))  # Concatenate non-null 'newfa' values
	).reset_index()
	df_combined = df_combined.merge(concatenated_values, on='mark', how='left', suffixes=('', '_concat'))
	df_combined['intefa'] = df_combined['newfa_concat']
	df_combined.drop(columns=['newfa_concat'], inplace=True)
	df_combinedclus = df_combined.merge(df_mark_zerodf[['cluster']], left_index=True, right_index=True, how='left', suffixes=('', '_concat'))
	df_filtered = df_combinedclus[df_combinedclus['mark'] == 0]
	concatenated_values = (
		df_filtered.groupby('cluster')['newfa']
		.apply(lambda x: ''.join(x.dropna()))  # Concatenate non-null 'newfa' values
	).reset_index()
	df_combinedclus = df_combinedclus.merge(concatenated_values, on='cluster', how='left', suffixes=('', '_concat'))
	return df_combinedclus
	

def makefasta(input_file,allseq):
	with open(input_file, 'w') as f:
		f.write('>sequence\n')  # 描述行
		f.write(allseq+ '\n')
	from tr_motif import TRF_ARGS
	result = subprocess.run(['trf', input_file, *TRF_ARGS], check=True, text=True, capture_output=True)
	result=result.stdout.split('\n')
	result=[item for item in result[1:] if item]
	return result

from pathlib import Path
from bisect import bisect_left, bisect_right
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from anchor_union_region import node_regions, SharedIndex

trfpos = pd.read_csv(trfpath, sep="\t", header=None, names=['CHR','S','E','CN','MOTIF'])
suffix = (trfpos.groupby(['CHR','S','E']).cumcount()+1).astype(str)
trfpos['uid'] = trfpos.CHR+'_'+trfpos.S.astype(str)+'_'+trfpos.E.astype(str)+'@'+suffix
reference = {node:(int(a)-1,int(b),strand)
             for _,a,b,node,strand in T2Tpos.itertuples(index=False,name=None)}
for shard, files in enumerate(split_list(Wfile_list, 100)):
    if not files:
        continue
    mapped = defaultdict(dict)
    with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get("PANVNTR_REF_THREADS","20"))) as executor:
        for paths in executor.map(process_file3, files):
            for path, sequence in paths.items():
                records = []
                offset = 0
                with env.begin() as txn:
                    for strand,node in re.findall(r'([<>])(\d+)',sequence):
                        length = len(msgpack.unpackb(txn.get(node.encode())))
                        if node in reference:
                            a,b,orientation = reference[node]
                            records.append((node,a,b,path,offset,offset+length,strand==orientation))
                        offset += length
                if not records:
                    continue
                index = SharedIndex(records)
                for locus in trfpos.itertuples(index=False):
                    a,b = locus.S-1,locus.E
                    windows = node_regions(index.overlapping(a,b),a,b,details=True)
                    if windows:
                        mapped[locus.uid][path] = windows
    with open(str(shard)+"pos.pkl","wb") as out:
        pickle.dump(dict(mapped),out)
