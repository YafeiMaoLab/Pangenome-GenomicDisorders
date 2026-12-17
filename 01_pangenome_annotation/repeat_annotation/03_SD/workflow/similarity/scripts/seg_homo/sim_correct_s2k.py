import pandas as pd
import re
from Bio.Seq import Seq
import pickle
from kmerhash import kmerhasher, hashes2seq
import json
import multiprocessing as mp
import pysam
from Bio.Seq import MutableSeq


import argparse
parser = argparse.ArgumentParser(description='SD-Sim')
# parser.add_argument('--seg', help='chromsome segment position')
parser.add_argument('--vcf', help='chromsome vcf file')
parser.add_argument('--w', help='chromsome window file')
# parser.add_argument('--o', help='output file')
parser.add_argument('--r', help='reference path')
parser.add_argument('--p', help='processes of running')
# parser.add_argument('--d1', help='inter-seg kmer database')
# parser.add_argument('--d2', help='segment database')
args = parser.parse_args()


def group_columns_by_values(dfa):
    groups = {}
    for col in dfa.columns:
        col_values = tuple(dfa[col])
        if col_values in groups:
            groups[col_values].append(col)
        else:
            groups[col_values] = [col]
    return groups

def kmer_cal(seq,size):
	kmers = [str(seq[i:i+size]) for i in range(len(seq) - size + 1)]
	kmers = list(filter(lambda kmer: 'N' not in kmer, kmers))
	rkmers = [str(seq[i:i+size].reverse_complement()) for i in range(len(seq) - size + 1)]
	rkmers = list(filter(lambda kmer: 'N' not in kmer, rkmers))
	result = [min(kmer1, kmer2, key=lambda x: kmerhasher(x, size)) for kmer1, kmer2 in zip(kmers, rkmers)]
	result= {x.lower() for x in result}
	return(set(result))


def refine_conti(replacements):
    savekey=replacements.keys()
    sal={}
    delal=[]
    for item in savekey:
        #print(item)
        if item in delal:
            continue
        havecor="FASLE"
        valueitem=re.findall(r'([><]\d+)',item)
        for key in savekey:
            if key==item or key in delal:
                continue
            valu1eitem=re.findall(r'([><]\d+)', key)
            if valu1eitem[0]==valueitem[-1]:
                sal[item+"|"+key]=item+"".join(valu1eitem[1:])
                #print(sal)
                delal.extend([key,item])
                havecor="TRUE"
                break
            if valu1eitem[-1]==valueitem[0]:
                sal[key+"|"+item]=key+"".join(valueitem[1:])
                #print(sal)
                delal.extend([key,item])
                havecor="TRUE"
                break
        #print(havecor)
        if havecor=="FASLE":
            sal[item]="".join(valueitem)
    lastsal=sal
    while delal!=[]:
        delal=[]
        lastsal=sal
        sal={}
        for item,itemvalue in lastsal.items():
            #print(item)
            #print(delal)
            havecor="FASLE"
            if item in delal:
                continue
            valueitem=re.findall(r'([><]\d+)',itemvalue)
            for key,keyvalue in lastsal.items():
                if key==item or key in delal:
                    continue
                valu1eitem=re.findall(r'([><]\d+)', keyvalue)
                if valu1eitem[0]==valueitem[-1]:
                    sal[item+"|"+key]=itemvalue+"".join(valu1eitem[1:])
                    delal.extend([key,item])
                    havecor="TRUE"
                    break
                if valu1eitem[-1]==valueitem[0]:
                    sal[key+"|"+item]=keyvalue+"".join(valueitem[1:])
                    delal.extend([key,item])
                    havecor="TRUE"
                    break
            #print(havecor)
            if havecor=="FASLE":
                sal[item]=lastsal[item]
                #print(sal)
    return sal


### 1.segment-fasta file

import lmdb
import msgpack

import os

if os.path.exists("error.log"):
    os.remove("error.log")



#fasta_dict['00000']="NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN"
### 2.file title
header = pd.read_csv("headern", sep="\t", keep_default_na=False, na_values=[], nrows=1)
### 3.vcf file

df = pd.read_csv(args.vcf,sep="\t",header=None,keep_default_na=False,na_values=[],low_memory=False)
df.iloc[:,9:] = df.iloc[:,9:].applymap(str) ###modify过了不然有的是数字有的是字符
COLnum=len(header.columns)
df.columns=header.columns
df['st']=df['POS']
df['char_count'] = df['REF'].str.len()
df['en']=df['st']+df['char_count']-1
df['gene_seq'] = df['REF'] + "," + df['ALT']

def process_line(line):
	# env = lmdb.open(args.d2, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)  #

	allsim={}
	Vscore={}
	cor=[]
	# print(line)
	line_list = line.strip().split('\t')
	CHR=line_list[0]
	wstart=int(line_list[3])
	if wstart==0:
		wstart=1
	wend=int(line_list[4])
	snw=int(line_list[1])
	if snw==0:
		snw=1
	enw=int(line_list[2])
	snw1=min(wstart,snw)
	enw1=max(wend,enw)
	# dfsel=df[(df['st']<wend) & (df['en']>wstart)]
	# dfall=dfsel
	# dfall = dfall.reset_index(drop=True)
	# if len(dfall)!=0:
	# 	snw=min(dfsel['st'])
	# 	enw=max(dfsel['en'])
	# else:
	# 	snw=wstart
	# 	enw=wend
	# snw1=min(wstart,snw)
	# enw1=max(wend,enw)
	FA=args.r
	fa1 = pysam.FastaFile(FA)
	T2Tseq=fa1.fetch(region=CHR + ":" + str(snw1) + "-" + str(enw1))
	name=CHR+":"+str(snw1)+"-"+str(enw1)
	namewin=CHR+":"+str(wstart)+"-"+str(wend)
	dfseltry=df[(df['st']>=snw1) & (df['en']<=enw1)]  ##mod_mi
	samlis=line_list[-1].split(",") ##mod_mi
	dfall=dfseltry
	dfall = dfall.reset_index(drop=True)
	# if len(dfsel)!=len(dfseltry):
	# 	print("Error...",line)
	if dfall.shape[0]==0:
		#FA=args.r
		samplesim={}
		samplesim[('T2TCHM13')]=str(fa1.fetch(region=CHR + ":" + str(wstart) + "-" + str(wend)))
		allsim[namewin]=samplesim
		cor.append([namewin,namewin])
		return allsim,cor,Vscore
	dfa=dfall[samlis] ##mod_mi dfa=dfall.iloc[:,9:COLnum]
	groups=group_columns_by_values(dfa)
	var_segment={}
	for varindex, seq in dfall['gene_seq'].items():
		pathdic={}
		for gtindex, subseq in enumerate(seq.split(",")):
			pathdic[gtindex]=subseq # symbols = re.findall(r'[<>]',path) # numbers = re.findall(r'\d+', path) [symbols,numbers]
		pathdic['.']="DDDDDDDDDDDDDDDDDDDDDDDDDDDD"
		var_segment[varindex]=pathdic
	pos_segment_s={}
	for varindex, seq in dfall['st'].items():
		pos_segment_s[varindex]=seq-snw1

	pos_segment_e={}
	for varindex, seq in dfall['en'].items():
		pos_segment_e[varindex]=seq-snw1

	samplesim={}
	sampleVscore={}
	Conflict=False
	for genotype in groups.keys():
		# print(genotype)
		mutable_seq = MutableSeq(T2Tseq)
		if genotype.count('.')/(len(genotype))>0.5:
			samplesim[tuple(groups[genotype])] = "DDDDDDDDDDDDDDDDDDDDDDDDDDDD"
			with open("error.log", "a") as f:
				print("Error")
				f.write(f"DOT\t{line}")
			continue
		if all(x == '0' for x in genotype):
			samplesim[tuple(groups[genotype])] = T2Tseq
			allen=enw1-snw1+1
			sampleVscore[tuple(groups[genotype])]=[0,0,allen,len(groups[genotype])] ##ref有variants的长度，query对应variants长度，总长度，当前window基因型对应的频率
		else:
			replacements={}
			confli_dic={}
			for varindex, value in enumerate(genotype):
				# print(varindex)
				# print(value)
				# print(replacements)
				if value=='0' or genotype==0 :
					continue
				else:
					S_sub=pos_segment_s[varindex]
					E_sub=pos_segment_e[varindex]
				if value!=0 and value!=".":
					replacements[(S_sub,E_sub)]=var_segment[varindex][int(value)]
					confli_dic[(S_sub,E_sub)]=var_segment[varindex][int(value)]
				if value==".":
					with open("error.log", "a") as f:
						print("Error")
						f.write(f"DOT\t{line}")
					replacements[(S_sub,E_sub)]="D" * (E_sub-S_sub+1)
			### 检查是否有冲突
			# intervals = sorted(replacements.keys(), key=lambda x: x[0])
			intervals = sorted(confli_dic.keys(), key=lambda x: x[0]) ##不存在dot的
			for i in range(len(intervals) - 1):
				current_start, current_end = intervals[i]
				next_start, next_end = intervals[i + 1]
				if current_end >= next_start:
					tem=",".join(groups[genotype])
					Conflict=True
					with open("error.log", "a") as f:
						print("Error")
						f.write(f"CONFLICT\t{tem}\t{line}")
					break
			if Conflict==False:
				sorted_items = sorted(replacements.items(), key=lambda x: x[0][0], reverse=True)
				# difref=0
				difque=0
				setal=[]
				for value in sorted_items:
					refs_sub=value[0][0]
					refe_sub=value[0][1]+1
					# difref=difref+refe_sub-refs_sub
					difque=difque+len(value[1])
					setal.extend(range(refs_sub,refe_sub))
					mutable_seq[refs_sub:refe_sub]=value[1]
				allen=enw1-snw1+1
				samseq=str(mutable_seq)

				samplesim[tuple(groups[genotype])] = samseq
				difref=len(set(setal))
				sampleVscore[tuple(groups[genotype])]=[difref,difque,allen,len(groups[genotype])] ##ref有variants的长度，query对应variants长度，总长度，当前window基因型对应的频率
	samplesim[('T2TCHM13')]=T2Tseq
	allsim[namewin]=samplesim
	Vscore[namewin]=sampleVscore
	cor.append([namewin,name])
	return allsim,cor,Vscore

#with open("chr1.window", 'r') as f:

# with open("new.win.short", 'r') as f:
with open(args.w, 'r') as f:
	lines = f.readlines()

lines=lines[1:]

mp.set_start_method('fork', force=True)  # force=True 避免重复设置错误
with mp.Pool(int(args.p)) as pool:
    res=pool.map(process_line, lines)


# 保存为pickle
with open("results.pkl", "wb") as f:
    pickle.dump(res, f)

print("mi")

# # res = []
# # chunk_size = 5000
# # for i in range(0, len(lines), chunk_size):
# #     with mp.Pool(processes=100) as pool:
# #         res_chunk = pool.map(process_line, lines[i:i+chunk_size])
# #         res.extend(res_chunk)  # 合并结果


# del df
# #del fasta_dict
# del T2Tpos
# ## 5.kmer database

# # with open(args.d1+"inter_seg_kmer.pkl", 'rb') as f:

# 	loaded_set = pickle.load(f)


# def process_item(item):
# 	aldf={}
# 	keys=next(iter(item[0]))
# 	print(keys)
# 	simdf={}
# 	for sample in item[0][keys]:
# 		samseq=item[0][keys][sample]
# 		samkmer=kmer_cal(Seq(samseq),21)
# 		if len(samkmer)!=0:
# 			sim = len(samkmer & loaded_set) / len(samkmer)
# 		else:
# 			sim="."
# 		if sample=="T2TCHM13":
# 			simdf[sample]=sim
# 		else:
# 			for sam in sample:
# 				simdf[sam]=sim
# 	simdf['win']=item[1][0][1]
# 	aldf[keys]=simdf
# 	return aldf

# with mp.Pool(int(args.p)) as pool:
#     results = pool.map(process_item, res)


# merged_dict = {}
# for d in results:
#     merged_dict.update(d)

# simdf=pd.DataFrame(merged_dict)
# simdf_transposed = simdf.transpose()
# simdf_transposed.to_csv(args.o,sep='\t')
# #simdf_transposed.to_csv("chr1.sim",sep='\t')



