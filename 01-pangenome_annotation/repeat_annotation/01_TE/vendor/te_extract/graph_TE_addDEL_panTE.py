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
import pyranges as pr
import msgpack
##/share/home/zhanglab/user/maoyafei/project/ENDVNTR
#####一次运行50个haplotype 200G 20 core

## less -S /share/home/project/zhanglab/APG/Graph/MC/CHM13-APGp1-HPRCp1-HGSVCp3/CHM13-APGp1-HPRCp1-HGSVCp3/CHM13-APGp1-HPRCp1-HGSVCp3_MC.vcf.gz  |cut -f 1-9 >1_9.all.vcf
# bedtools intersect -a <(cat /dssg/home/acct-clsmyf/clsmyf-user1/allW/vntrpri.bed |cut -f 1-3)  -b /dssg/home/acct-clsmyf/clsmyf-user1/allW/CHM13.chr1.Wallposend.tsv -wb|less -S |cut -f7>vntrinter.node
# for file in *.csv; do
#  	new_filename="${file%.csv}.txt"
#   	awk 'OFS="\t"{print $7, $4,$5,$1,$2}' "$file" |tail -n +2 >$new_filename
# done

parser = argparse.ArgumentParser(description='Pan-VNTR')
parser.add_argument('--CHR', help='chromsome')
# parser.add_argument('--T2Tpos', help='segment of T2T')
# parser.add_argument('--s', help='reruns')
parser.add_argument('--r', help='reference path')
# parser.add_argument('--e', help='rerune')
parser.add_argument('--w', help='W path')
# parser.add_argument('--db', help='region db path')
parser.add_argument('--p', help='number of processes')
parser.add_argument('--samples', required=True, help='Same three-column sample TSV as Snakemake sam_lis; column 2 matches cor_name.bed column 1')
parser.add_argument('--dup', required=True, help='Duplication mask TSV: path ID, chromosome/contig, start, end')
parser.add_argument('--dup-coordinates', choices=['contig', 'path'], default='contig',
                    help='contig: absolute contig coordinates (CN1); path: offsets in the W path (legacy)')
parser.add_argument('--force-recompute', action='store_true', help='Recompute batches even when existing CSVs are present')
args = parser.parse_args()


fafile=args.r
allWfold=args.w
CHRn=args.CHR


# fafile="/home/jmhan/project/HPRC_v2/run_decom/data/FA/CHM13.fa"
# allWfold="/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/"
# CHRn="chr17"
T2Tchmpos=allWfold+"spli_reg/"+CHRn+".posCHM.txt"   #"/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/spli_reg/chr17.posCHM.txt"
dbfile= allWfold+"seg_db"  #"/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/seg_db"
# samstart=0
# samend=101
def canonical_dup_key(key):
    parts = key.split('@')
    if len(parts) != 5:
        raise ValueError(f'Invalid duplication path ID: {key}')
    # Legacy IDs are sample_haplotype_sample@haplotype@contig@start@end.
    marker = f'_{parts[1]}_'
    if marker in parts[0]:
        prefix, sample = parts[0].rsplit(marker, 1)
        if prefix == sample:
            parts[0] = sample
    return '@'.join(parts)


def load_dup_mask(filename, coordinates):
    masks = defaultdict(list)
    count = 0
    with open(filename) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            fields = line.split()
            if len(fields) != 4:
                raise ValueError(f'{filename}:{line_number}: expected 4 columns, got {len(fields)}')
            key = canonical_dup_key(fields[0])
            parts = key.split('@')
            start, end = int(fields[2]), int(fields[3])
            if start < 0 or start >= end:
                raise ValueError(f'{filename}:{line_number}: invalid interval {start}, {end}')
            if coordinates == 'contig':
                if fields[1] != parts[2]:
                    raise ValueError(f'{filename}:{line_number}: mask contig differs from path contig')
                path_start, path_end = int(parts[3]), int(parts[4])
                start, end = max(start, path_start), min(end, path_end)
                if start >= end:
                    continue
                start, end = start-path_start, end-path_start
            masks[key].append([fields[1], start, end])
            count += 1
    print(f'[TE_DUP_INPUT] file={filename} coordinates={coordinates} paths={len(masks)} intervals={count}', flush=True)
    if not count and os.path.getsize(filename):
        raise ValueError(f'No usable duplication intervals in {filename}')
    return masks


dup_al_reg = args.dup
dup_al_reg_dict = load_dup_mask(dup_al_reg, args.dup_coordinates)

T2Tpos = pd.read_csv(T2Tchmpos,sep="\t",header=None)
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

import lmdb
env = lmdb.open(dbfile, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)  # 



# with open(args.json, 'rt', encoding='utf-8') as gz_file:
#     fasta_dict = json.load(gz_file)


# vntrnode = pd.read_csv("vntrinter.node",sep="\t",header=None)
# vntrnodelist=list(vntrnode[0])

def select_samples(cor_file, samples_file):
    mapping = pd.read_csv(cor_file, sep='\t', header=None, dtype=str)
    samples = pd.read_csv(samples_file, sep='\t', header=None, dtype=str)
    if mapping.shape[1] < 2 or samples.shape[1] < 3:
        raise ValueError('Expected >=2 columns in cor_name.bed and >=3 columns in sam_lis')
    requested = samples[1]
    if requested.isna().any() or requested.duplicated().any():
        raise ValueError('Sample list contains empty or duplicate haplotype names in column 2')
    counts = mapping[0].value_counts()
    missing = [name for name in requested if counts.get(name, 0) == 0]
    ambiguous = [name for name in requested if counts.get(name, 0) > 1]
    if missing or ambiguous:
        raise ValueError(f'Sample mapping failed: missing={missing}; ambiguous={ambiguous}')
    # Follow the same sample order as Snakemake, including the reference if listed.
    selected = mapping.set_index(0, drop=False).loc[requested.tolist()].reset_index(drop=True)
    if selected[1].isna().any() or selected[1].duplicated().any():
        raise ValueError('Selected samples have empty or duplicate W-path sample keys')
    print(f'[TE_SAMPLES] list={samples_file} selected={len(selected)} '
          f'available={len(mapping)} excluded={len(mapping)-len(selected)}', flush=True)
    return selected


dic = select_samples(allWfold+"/cor_name.bed", args.samples)


directory_path = allWfold+"/Wpath/"
dic['path'] = dic.apply(lambda row: f"{directory_path}{row[0]}/{row[1]}_{CHRn}.W", axis=1)

Wfile_list =list(dic['path'])
# for filename in os.listdir(directory_path):
#     if filename.endswith('.W'):  # Ensure it's a file
#         Wfile_list.append(filename.rstrip('.W'))

###上面这个有点大了，分成五个list运行吧
def split_list(lst, n):
    k, m = divmod(len(lst), n)
    return [lst[i * k + min(i, m):(i + 1) * k + min(i + 1, m)] for i in range(n)]


##test一下
def process_itemsub(item):
	delnode=[]
	i=0
	vntrid=item
	i=i+1
	print(vntrid)
	result_dict = {}
	samall=canpos[vntrid]
	for single_dict in samall:
		result_dict.update(single_dict)
	for sam,wichnode in result_dict.items():
		pa=aldicmultipath[sam]
		pa=pa+"<"
		pos1, pos2 = find_specipos(wichnode[0], pa), find_specipos(wichnode[1], pa)
		corvntrpath=pa[min(min(pos1),min(pos2)):max(max(pos1),max(pos2))]
		numbers = re.findall(r'\d+', corvntrpath)
		delnode.extend(numbers)
	delnode=set(delnode)
	return delnode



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
	




def process_file2(file):
    print(file)
    with open(file, 'r') as f:
        lines = f.readlines()
    local_dict = defaultdict(list)  # 使用局部字典减少锁竞争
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
    local_dict = defaultdict(list)  # 使用局部字典减少锁竞争
    for line in lines:
        line_list = line.strip().split('\t')
        samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
        if samname in chrpathsam:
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
        # if CHR!=CHRn:
        #     continue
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

		

# def process_sample(sampledic):
#     result = find_chr_panew(allnodeset, sampledic)
#     print(result)  # 确保缩进正确
#     return result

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

from collections import Counter

def report_boundary_failure(target_value, start, end, starts, ends, combined, alignments, stage="alignment", mark=None):
    """Save unambiguous per-path boundary evidence without dumping node sequences."""
    import hashlib
    import time
    from pathlib import Path

    columns = [c for c in ['Key', 'Value', 'ori', 'base_count', 'pos_s', 'pos',
                           'T2Tpos', 'T2Tend', 'mark'] if c in combined.columns]
    identifier = hashlib.sha256(target_value.encode()).hexdigest()[:12]
    batch = globals().get('samlisid', 'unknown')
    folder = Path('TE_boundary_diagnostics') / (
        f'{CHRn}_batch{batch}_{os.getpid()}_{identifier}_{time.time_ns()}'
    )
    detail = {
        'chrpathsam': target_value, 'chromosome': CHRn, 'batch': batch,
        'pid': os.getpid(), 'start': str(start), 'end': str(end),
        'S_df_rows': len(starts), 'E_df_rows': len(ends),
        'combined_rows': len(combined), 'columns': columns,
        'stage': stage, 'mark': mark,
        'S_df_definition': 'B: T2Tend == gap_start within mark' if stage == 'deletion_gap' else 'T2Tpos == start',
        'E_df_definition': 'A: T2Tpos == gap_end within mark' if stage == 'deletion_gap' else 'T2Tend == end',
    }
    diagnostic_error = None
    try:
        folder.mkdir(parents=True, exist_ok=False)
        (folder / 'metadata.json').write_text(json.dumps(detail, indent=2, default=str) + '\n')
        starts[columns].to_csv(folder / 'S_df.tsv', sep='\t', index=True)
        ends[columns].to_csv(folder / 'E_df.tsv', sep='\t', index=True)
        alignments.to_csv(folder / 'align_df.tsv', sep='\t', index=True)
        if stage == 'deletion_gap':
            starts[columns].to_csv(folder / 'B_df.tsv', sep='\t', index=True)
            ends[columns].to_csv(folder / 'A_df.tsv', sep='\t', index=True)
        indices = set()
        for index in list(starts.index) + list(ends.index):
            indices.update(range(max(0, int(index)-3), min(len(combined), int(index)+4)))
        combined.loc[sorted(indices), columns].to_csv(folder / 'boundary_neighbors.tsv', sep='\t', index=True)
    except Exception as error:
        diagnostic_error = repr(error)
    message = (
        f'\n[TE_BOUNDARY_ERROR] chrpathsam={target_value} chr={CHRn} batch={batch} '
        f'pid={os.getpid()} stage={stage} mark={mark} start={start} end={end} '
        f'S_df_rows={len(starts)} E_df_rows={len(ends)}\n'
        f'S_df (first 20 rows):\n{starts[columns].head(20).to_string()}\n'
        f'E_df (first 20 rows):\n{ends[columns].head(20).to_string()}\n'
        f'Diagnostics: {folder.resolve()}\n'
    )
    if diagnostic_error:
        message += f'Diagnostic file write failed: {diagnostic_error}\n'
    os.write(2, message.encode('utf-8', errors='replace'))
    raise ValueError(
        f'Non-unique or missing TE boundary: chrpathsam={target_value}; '
        f'chr={CHRn}; batch={batch}; stage={stage}; mark={mark}; start={start}; end={end}; '
        f'S_df_rows={len(starts)}; E_df_rows={len(ends)}; diagnostics={folder.resolve()}'
    )


def process_other_with_diagnostics(target_value):
    import traceback
    try:
        return process_other(target_value)
    except Exception:
        message = (
            f'\n[TE_WORKER_ERROR] chrpathsam={target_value} chr={CHRn} '
            f'batch={globals().get("samlisid", "unknown")} pid={os.getpid()}\n'
            + traceback.format_exc() + '\n'
        )
        os.write(2, message.encode('utf-8', errors='replace'))
        raise


def select_gap_boundaries(target_value, gap, combined, gaps):
    # PyRanges stores Chromosome as strings, while our mark column is integer.
    gap_mark = int(gap['gap_chrom'])
    same_segment = combined['mark'] == gap_mark
    A = combined[same_segment & (combined['T2Tpos'] == gap['gap_end'])]
    B = combined[same_segment & (combined['T2Tend'] == gap['gap_start'])]
    if len(A) != 1 or len(B) != 1:
        report_boundary_failure(target_value, gap['gap_start'], gap['gap_end'],
                                B, A, combined, gaps,
                                stage='deletion_gap', mark=gap_mark)
    return A, B


def process_other(target_value):
	out=[]
	env = lmdb.open(dbfile, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)  # 
	# idd=idd+1
	# print(f"########process {idd}/{len(chrpathsam)}")
	print(target_value)
	df = pd.DataFrame(list(interdict[target_value].items()), columns=['Key', 'Value'])
	insert_list=aldicmulti[target_value]
	pa=aldicmultipath[target_value]
	tar_lis=target_value.split("@")
	dup_sublis=dup_al_reg_dict.get(target_value, [])
	symbols = re.findall(r'[<>]',pa)
	insert_df = pd.DataFrame({'Key': insert_list})
	df_combined = pd.merge(insert_df, df, on='Key', how='left')
	# df_combined['fa'] = list(map(fasta_dict.get, df_combined['Key']))
	with env.begin() as txn:
		df_combined['fa'] = [msgpack.unpackb(txn.get(key.encode('utf-8'))) for key in df_combined['Key']] 
	df_combined['fa'] = df_combined['fa'].fillna('NA')
	df_combined['newfa']=df_combined['fa']
	df_combined['ori'] = symbols
	df_combined['base_count'] = df_combined['fa'].apply(lambda x: len(x))
	df_combined['pos']=df_combined['base_count'].cumsum()
	df_combined['pos_s']=df_combined['pos']-df_combined['base_count']
	df_combined['T2Tpos'] = df_combined['Key'].apply(lambda x: node_to_start_dict.get(x))
	df_combined['T2Tend'] = df_combined['T2Tpos']+df_combined['base_count']
	dellis=[]
	for row in dup_sublis:
		dup_Start=int(row[1])
		dup_End=int(row[2])
		index=df_combined[(df_combined['pos_s']>=dup_Start) & (df_combined['pos']<=dup_End)].index.tolist()
		dellis.extend(index)
	if dup_sublis:
		print(f"[TE_DUP_MASK] chrpathsam={target_value} intervals={len(dup_sublis)} removed_nodes={len(set(dellis))}", flush=True)
	df_combined=df_combined.drop(dellis)
	fa_series = df_combined.loc[df_combined['ori'] == '<', 'fa']
	fa_series = fa_series.apply(lambda x: str(Seq(x).reverse_complement()))
	df_combined.loc[df_combined['ori'] == '<', 'newfa'] = fa_series
	df_clean = df_combined.dropna()
	group_marks = (df_clean.index.to_series().diff() != 1).cumsum()
	df_combined['mark'] = 0
	df_combined.loc[df_clean.index, 'mark'] = group_marks
	df_combined.reset_index(drop=True,inplace=True)
	now=0
	df_mark_nonzero=df_combined[df_combined['mark']!=0] ###1.相同T2Tseg下的deletion位置 大于20bp的搞出来
	x=df_mark_nonzero.iloc[:,[10,8,9]].copy()
	x.columns=['Chromosome','Start','End']
	gr = pr.PyRanges(x)
	merged = gr.merge(slack=20) 
	merged_df = merged.df
	x['Chromosome']=1
	gr = pr.PyRanges(x)
	merged = gr.merge(slack=20) 
	align_df = merged.df
	align_lis=[] ##全部比对好的
	for index,row in align_df.iterrows(): 
		s=row['Start']
		e=row['End']
		S_df=df_combined[(df_combined['T2Tpos']==s)]
		E_df=df_combined[(df_combined['T2Tend']==e)] 
		if len(S_df) != 1 or len(E_df) != 1:
			report_boundary_failure(target_value, s, e, S_df, E_df, df_combined, align_df)
		s_pos=S_df['pos_s'].item()
		e_pos=E_df['pos'].item()
		s_key=S_df['Key'].item()
		e_key=E_df['Key'].item()
		align_lis.append([target_value,CHRn,s,e,s_pos,e_pos,s_key,e_key])

	if len(merged_df)!=0:
		mark_counter = Counter(merged_df['Chromosome'])
		marks_gt_2 = [mark for mark, count in mark_counter.items() if count >= 2]
		merged_df[merged_df['Chromosome'].isin(marks_gt_2)]
		merged_df["gap"] = merged_df.groupby("Chromosome")["Start"].shift(-1) - merged_df["End"]   ###有的染色体不一样！！
		merged_df=merged_df[merged_df['Chromosome'].isin(marks_gt_2)]
		gap_coords = (
			merged_df.assign(
				gap_chrom=merged_df["Chromosome"],
				gap_start=merged_df["End"],
				gap_end=merged_df.groupby("Chromosome")["Start"].shift(-1)
			)
			.dropna(subset=["gap_end"])  # 删除无 gap 的行
			.loc[:, ["gap_chrom", "gap_start", "gap_end"]]  # 只保留坐标列
		)
		for index,gap in gap_coords.iterrows():
			A, B = select_gap_boundaries(target_value, gap, df_combined, gap_coords)
			A_key=A['Key'].item()
			A_sam_s=A['pos_s'].item()
			A_sam_e=A['pos'].item()
			A_end=A['T2Tend'].item()
			A_start=A['T2Tpos'].item()
			B_key=B['Key'].item()
			B_sam_s=B['pos_s'].item()
			B_sam_e=B['pos'].item()
			B_start=B['T2Tpos'].item()
			B_end=B['T2Tend'].item()
			out.append([target_value,gap["gap_start"],gap["gap_end"],A_key,B_key,A_start,A_end,A_sam_s,A_sam_e,B_start,B_end,B_sam_s,B_sam_e,"DEL"])

	df_mark_zero = df_combined[df_combined['mark'] == 0].copy()
	df_mark_zero['cluster'] = (df_mark_zero.index.to_series().diff() != 1).cumsum()
	df2hap=df2hapdf(df_combined,df_mark_zero)
	nan_rows = df2hap[df2hap['Value'].isna()].copy()
	nan_rows.loc[:, 'fa_length'] = nan_rows['newfa_concat'].apply(lambda x: len(x) if pd.notna(x) else 0)
	non_nan_rows = df2hap[~df2hap['Value'].isna()].copy()###*******
	# nanx=nan_rows[nan_rows['fa_length']>5]
	nanx=nan_rows
	fa = pysam.FastaFile(fafile)
	allchrom=fa.references
	for chrom in allchrom:
		if chrom.endswith(CHRn):
			break
	chrlength=fa.get_reference_length(chrom)
	for nanclus in set(nanx['cluster']):
		labe11=False
		label2=False
		# print(nanclus)
		cho=nanx[nanx['cluster']==nanclus]
		keyNod=list(cho['Key'])[0];keyNod1=list(cho['Key'])[-1]
		index1=cho.index[0]
		index2=cho.index[-1]
		now=now+1
		nowins=df2hap.loc[index1]
		insfa=nowins['newfa_concat']
		if index1!=0:
			lefmark=df2hap.loc[index1-1,"Key"]
			lefpos=df2hap.loc[index1-1,"T2Tpos"]
			lefend=df2hap.loc[index1-1,"T2Tend"]
			lefpos_sam=df2hap.loc[index1-1,"pos_s"]
			lefend_sam=df2hap.loc[index1-1,"pos"]
		else:
			lefmark=-1
			lefpos=-1
			lefend=-1
			lefpos_sam=-1
			lefend_sam=-1
		if index2!=len(df2hap)-1:
			rigmark=df2hap.loc[index2+1,"Key"]
			rigpos=df2hap.loc[index2+1,"T2Tpos"]
			rigend=df2hap.loc[index2+1,"T2Tend"]
			rigpos_sam=df2hap.loc[index2+1,"pos_s"]
			rigend_sam=df2hap.loc[index2+1,"pos"]
		else:	
			rigmark=-2
			rigpos=-2
			rigend=-2
			rigpos_sam=-2
			rigend_sam=-2

		if len(insfa)>20 or rigpos-lefend>20 or lefpos-rigend>20:
			out.append([target_value,-1,-1,lefmark,rigmark,lefpos,lefend,lefpos_sam,lefend_sam,rigpos,rigend,rigpos_sam,rigend_sam,insfa])
	return out,align_lis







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
    
    





pro=int(args.p)
if pro < 1:
    raise ValueError('--p must be a positive integer')

split_lists = split_list(Wfile_list, 50)
allCON = defaultdict(dict) 
with open(CHRn+"_time", "a") as file:
	file.write(f"start ##### {datetime.now()} \n")

for sams in range(len(split_lists)): # for samlis in split_lists:
	# if sams <samstart: ###samstart=1说明我要运行split_lists[1]
	# 	continue
	# if sams >samend: ###samstart=1说明我要运行split_lists[1]
	# 	continue
	# Keep original batch indices; empty batches have no records to compute.
	if not split_lists[sams]:
		continue
	samlisid=sams
	if not args.force_recompute and os.path.exists(CHRn+"_"+str(samlisid)+'INSpos.csv') and os.path.exists(CHRn+"_"+str(samlisid)+'ALIGN.csv'):
		continue
	allPA=[]
	graphvntr=[]
	samlis=split_lists[sams]
	Wfile_list=samlis
	aldicmulti = defaultdict(list)
	with concurrent.futures.ProcessPoolExecutor(max_workers=min(pro, len(Wfile_list))) as executor:
		futures = {executor.submit(process_file2, file): file for file in Wfile_list}
		for future in concurrent.futures.as_completed(futures):
			result = future.result()
			for key, value in result.items():
				aldicmulti[key] = value  # 合并结果到主字典
	
	chrpathsam=aldicmulti.keys()
	aldicmultipath=defaultdict(list)
	with concurrent.futures.ProcessPoolExecutor(max_workers=min(pro, len(Wfile_list))) as executor:
		futures = {executor.submit(process_file3, file): file for file in Wfile_list}
		for future in concurrent.futures.as_completed(futures):
			result = future.result()
			for key, value in result.items():
				aldicmultipath[key] = value  # 合并结果到主字典
	
	interdict={} ###存放每个样本与T2Tnode有交集的node以及对应的pos
	for target_value in set(chrpathsam):
		print(target_value)
		interset=allnodeset & set(aldicmulti[target_value]) ### target_value="HG01243_1_JAHEOY010000244.1_3031_869230"
		new_dict = {key: node_to_start_dict.get(key) for key in interset}
		interdict[target_value]=new_dict
	results = []
	if chrpathsam:
		with mp.Pool(processes=min(pro, len(chrpathsam))) as pool:
			results = pool.map(process_other_with_diagnostics, chrpathsam)
			print("OK")
	alignlis=[]
	for align,co in results:
		for res in co:
			graphvntr.append(res)
		for res in align:
			alignlis.append(res)
	with open(CHRn+"_time", "a") as file:
		g = psutil.Process(os.getpid())
		file.write(f"Job ID: {samlisid}/{len(split_lists)} :Memory usage(graph-p): {g.memory_info().rss / 1024 ** 3} GB##### {datetime.now()} \n")
	del aldicmulti
	del aldicmultipath
	del interdict
	graphvntrdf=(pd.DataFrame(graphvntr))
	x=(pd.DataFrame(alignlis))
	allPAdf=(pd.DataFrame(allPA))
	graphvntrdf.to_csv(CHRn+"_"+str(samlisid)+'INSpos.csv', index=True,sep="\t")  # 不保存索引列
	x.to_csv(CHRn+"_"+str(samlisid)+'ALIGN.csv', index=True,sep="\t")  # 不保存索引列
	del allPAdf
	del graphvntrdf
	del allPA
	del graphvntr
	with open(CHRn+"_time", "a") as file:
		g = psutil.Process(os.getpid())
		file.write(f"Job ID: {samlisid}/{len(split_lists)} :Memory usage(end): {g.memory_info().rss / 1024 ** 3} GB##### {datetime.now()} \n")