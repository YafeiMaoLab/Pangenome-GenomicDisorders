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
import warnings

warnings.filterwarnings('ignore')

parser = argparse.ArgumentParser(description='Pan-VNTR')
parser.add_argument('--w', help='the fold of W path')
parser.add_argument('--CHR', help='chromosome name')
args = parser.parse_args()




CHRn=args.CHR
allWfold=args.w
T2Tchmpos=allWfold+"spli_reg/"+CHRn+".posCHM.txt"
dbfile= allWfold+"seg_db"


T2Tpos = pd.read_csv(T2Tchmpos,sep="\t",header=None)
T2Tpos.columns=["CHR","start_position","end_position","node","orient"]
T2Tpos['node'] = T2Tpos['node'].astype(str)
node_to_start_dict = T2Tpos.set_index('node')['start_position'].to_dict()
pos_to_start_dict = T2Tpos.set_index('start_position')['node'].to_dict()
allnode=T2Tpos['node']
allnodeset=set(allnode)







import lmdb
env = lmdb.open(dbfile, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)



dic = pd.read_csv(allWfold+"/cor_name.bed",sep="\t",header=None)


directory_path = allWfold+"/Wpath/"
dic['path'] = dic.apply(lambda row: f"{directory_path}{row[0]}/{row[1]}_{CHRn}.W", axis=1)

Wfile_list =list(dic['path'])

def split_list(lst, n):
    k, m = divmod(len(lst), n)
    return [lst[i * k + min(i, m):(i + 1) * k + min(i + 1, m)] for i in range(n)]





def df_fa(daf):
	fa_series = daf.loc[daf['ori'] == '<', 'fa']
	fa_series = fa_series.apply(lambda x: str(Seq(x).reverse_complement()))
	daf.loc[daf['ori'] == '<', 'fa'] = fa_series
	samseq=''.join(daf['fa'])
	return samseq










def find_pos(node, sampleW):
    samwhich = []
    pathnow = []
    for path, samname in sampleW.items():
        nodelis=path.replace('<', ' ').replace('>', ' ').split()
        if node in nodelis:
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
	




def find_chr_pa(allnodeset, sampleW):
    samchr=[]
    for path, samname in sampleW.items():
        nodelis=path.replace('<', ' ').replace('>', ' ').split()
        if len(allnodeset & set(nodelis))!=0:
            samchr.append(samname)
    return samchr



	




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
    local_dict = defaultdict(list)
    for line in lines:
        line_list = line.strip().split('\t')
        samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
        nodelist = (line_list[6]).replace('<', ' ').replace('>', ' ').split()
        local_dict[samname] = nodelist
    return local_dict

def process_file3(file):
    print(file)
    with open(file, 'r') as f:
        lines = f.readlines()
    local_dict = defaultdict(list)
    for line in lines:
        line_list = line.strip().split('\t')
        samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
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
        if startsam==0 or startsam==len(sorted_values):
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
    print(result)
    return result

def find_chr_panew(allnodeset, sampleW):
    samchr=[]
    for path, samname in sampleW.items():
        nodelis=path.replace('<', ' ').replace('>', ' ').split()
        if not set(nodelis).isdisjoint(allnodeset):
            samchr.append(samname)
    return samchr

def df2hapdf(df_combined,df_mark_zerodf):
	df_combined['intefa'] = None
	df_filtered = df_combined[df_combined['mark'] != 0]
	concatenated_values = (
		df_filtered.groupby('mark')['newfa']
		.apply(lambda x: ''.join(x.dropna()))
	).reset_index()
	df_combined = df_combined.merge(concatenated_values, on='mark', how='left', suffixes=('', '_concat'))
	df_combined['intefa'] = df_combined['newfa_concat']
	df_combined.drop(columns=['newfa_concat'], inplace=True)
	df_combinedclus = df_combined.merge(df_mark_zerodf[['cluster']], left_index=True, right_index=True, how='left', suffixes=('', '_concat'))
	df_filtered = df_combinedclus[df_combinedclus['mark'] == 0]
	concatenated_values = (
		df_filtered.groupby('cluster')['newfa']
		.apply(lambda x: ''.join(x.dropna()))
	).reset_index()
	df_combinedclus = df_combinedclus.merge(concatenated_values, on='cluster', how='left', suffixes=('', '_concat'))
	return df_combinedclus
	

def makefasta(input_file,allseq):
	with open(input_file, 'w') as f:
		f.write('>sequence\n')
		f.write(allseq+ '\n')
	trf_command = f'trf {input_file}  2 7 7 80 10 50 500 -h -l 20 -ngs'
	result = subprocess.run(['bash', '-c', trf_command], check=True, text=True, capture_output=True)
	result=result.stdout.split('\n')
	result=[item for item in result[1:] if item]
	return result

def findt2tloc(seq, T2T, T2Trev, t2ts):
    res1 = edlib.align(seq, T2T, mode='HW', task="path")
    l1="FALSE"
    for loc in res1['locations']:
        if (loc[1] - loc[0] + 1)/len(seq)>=0.95:
            l1="TRUE"
            t2tsn1 = t2ts + loc[0]
            t2ten1 = t2ts + loc[1]+1         
    res2 = edlib.align(seq, T2Trev, mode='HW', task="path")
    l2="FALSE"
    for loc in res2['locations']:
        if (loc[1] - loc[0] + 1)/len(seq)>=0.95:
            l2="TRUE"
            t2tsn2 = t2ts + (len(T2Trev)-loc[1])-1
            t2ten2 = t2ts + (len(T2Trev)-loc[0])
            break
    if l1=="TRUE" and l2=="TRUE":
        if res1['editDistance']>res2['editDistance']:
            return t2tsn2, t2ten2
        else:
            return t2tsn1, t2ten1
    if l1=="TRUE" and l2=="FALSE":
        return t2tsn1, t2ten1
    if l1=="FALSE" and l2=="TRUE":
        return t2tsn2, t2ten2
    if l1=="FALSE" and l2=="FALSE":
        return None
    
    
def process_seq(subsam):
	print(subsam)
	result_dict = {}
	for vntrid in canpos.keys():
		samall=canpos[vntrid]
		for single_dict in samall:
			if list(single_dict.keys())[0]==subsam:
				result_dict[vntrid]=(single_dict[subsam])
	if result_dict == {}:
		return None
	symbols = re.findall(r'[<>]',aldicmultipath[subsam])
	numbers = re.findall(r'\d+', aldicmultipath[subsam])
	with env.begin() as txn:
		end = pd.DataFrame({'fa': [msgpack.unpackb(txn.get(key.encode('utf-8'))) for key in numbers] }, index=numbers)
	end['fa'] = end['fa'].fillna('NA')
	end['ori']=symbols
	end['base_count'] = end['fa'].apply(lambda x: len(x))
	end['pos']=end['base_count'].cumsum()
	end['pos_s']=end['pos']-end['base_count']
	end['ref_s'] = end.index.map(lambda x: node_to_start_dict.get(x))
	end['ref_e']=end['ref_s']+end['base_count']-1
	end['node']=end.index
	end = end.reset_index()
	subsamsim={}
	node_to_index = {node: idx for idx, node in enumerate(end['node'])}
	for pos,anchor in result_dict.items():
		A=node_to_index[anchor[0]]
		B=node_to_index[anchor[1]]
		subdf=end.iloc[min(A,B):(max(A,B)+1),]
		new_refs=subdf['ref_s'].min(skipna=True)
		new_refe=subdf['ref_e'].max(skipna=True)
		if new_refe-new_refs>100000:
			continue
		subdf['nfa']=subdf['fa']
		subdf.loc[subdf['ori'] == '<', 'nfa'] = subdf.loc[subdf['ori'] == '<', 'fa'].apply(
		    lambda x: str(Seq(str(x)).reverse_complement())
		)
		non_nan_rows = subdf[subdf['ref_s'].notna()]
		seq="".join(subdf['nfa'])
		simi_ref=sum(non_nan_rows['base_count'])
		reflen=new_refe-new_refs+1
		quelen=sum(subdf['base_count'])
		var1=reflen-simi_ref
		var2=quelen-simi_ref
		subsamsim[pos]=[new_refs,new_refe,var1,var2,quelen,seq]
	return (subsamsim,subsam)

		


def process_seq_inter(subsam):
	print(subsam)
	symbols = re.findall(r'[<>]',aldicmultipath[subsam])
	numbers = re.findall(r'\d+', aldicmultipath[subsam])
	env = lmdb.open(dbfile, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)
	with env.begin() as txn:
		end = pd.DataFrame({'fa': [msgpack.unpackb(txn.get(key.encode('utf-8'))) for key in numbers] }, index=numbers)
	end['fa'] = end['fa'].fillna('NA')
	end['ori']=symbols
	end['base_count'] = end['fa'].apply(lambda x: len(x))
	end['pos']=end['base_count'].cumsum()
	end['pos_s']=end['pos']-end['base_count']
	end['ref_s'] = end.index.map(lambda x: node_to_start_dict.get(x))
	end['ref_e']=end['ref_s']+end['base_count']-1
	end['node']=end.index
	end = end.reset_index()
	end['chr']=CHRn
	
	split_cols = subsam.split('@')
	sam=split_cols[0]+"_"+split_cols[1]
	end['sam']=sam
	end['que_chr']=split_cols[2]
	init_s=int(split_cols[3])
	init_e=int(split_cols[4])
	end['pos_s']=end['pos_s']+init_s
	end['pos']=end['pos']+init_s
	out=end[['chr','ref_s','ref_e','que_chr','pos_s','pos','sam','node','ori']]
	name=subsam.split("@")[0]+"_"+subsam.split("@")[1]+"_"+subsam
	if(len(numbers))!=len(set(numbers)):
		pd.DataFrame().to_csv(name+'.dup.log', sep='\t', header=False, index=False)
	out.to_csv(name+'.bed', sep='\t', header=False, index=False)
	return None


split_lists = split_list(Wfile_list, 20)
allCON = defaultdict(dict) 
for sams in range(len(split_lists)):
	samplesim={}
	samlisid=sams
	allPA=[]
	graphvntr=[]
	samlis=split_lists[sams]
	Wfile_list=samlis
	aldicmulti = defaultdict(list)
	with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get("TE_ANCHOR_THREADS", "1"))) as executor:
		futures = {executor.submit(process_file2, file): file for file in Wfile_list}
		for future in concurrent.futures.as_completed(futures):
			result = future.result()
			for key, value in result.items():
				aldicmulti[key] = value
	
	chrpathsam=aldicmulti.keys()
	aldicmultipath=defaultdict(list)
	with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get("TE_ANCHOR_THREADS", "1"))) as executor:
		futures = {executor.submit(process_file3, file): file for file in Wfile_list}
		for future in concurrent.futures.as_completed(futures):
			result = future.result()
			for key, value in result.items():
				aldicmultipath[key] = value
	with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get("TE_ANCHOR_THREADS", "1"))) as executor:
		futures = {executor.submit(process_seq_inter, file): file for file in aldicmultipath.keys()}
		for future in concurrent.futures.as_completed(futures):
			future.result() 

