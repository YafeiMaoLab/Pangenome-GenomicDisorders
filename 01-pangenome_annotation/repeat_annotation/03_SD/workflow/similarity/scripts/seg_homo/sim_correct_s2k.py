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
parser.add_argument('--vcf', help='chromsome vcf file')
parser.add_argument('--w', help='chromsome window file')
parser.add_argument('--r', help='reference path')
parser.add_argument('--p', help='processes of running')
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
                delal.extend([key,item])
                havecor="TRUE"
                break
            if valu1eitem[-1]==valueitem[0]:
                sal[key+"|"+item]=key+"".join(valueitem[1:])
                delal.extend([key,item])
                havecor="TRUE"
                break
        if havecor=="FASLE":
            sal[item]="".join(valueitem)
    lastsal=sal
    while delal!=[]:
        delal=[]
        lastsal=sal
        sal={}
        for item,itemvalue in lastsal.items():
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
            if havecor=="FASLE":
                sal[item]=lastsal[item]
    return sal



import lmdb
import msgpack

import os

if os.path.exists("error.log"):
    os.remove("error.log")



header = pd.read_csv("headern", sep="\t", keep_default_na=False, na_values=[], nrows=1)

df = pd.read_csv(args.vcf,sep="\t",header=None,keep_default_na=False,na_values=[],low_memory=False)
df.iloc[:,9:] = df.iloc[:,9:].applymap(str)
COLnum=len(header.columns)
df.columns=header.columns
df['st']=df['POS']
df['char_count'] = df['REF'].str.len()
df['en']=df['st']+df['char_count']-1
df['gene_seq'] = df['REF'] + "," + df['ALT']

def process_line(line):

	allsim={}
	Vscore={}
	cor=[]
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
	FA=args.r
	fa1 = pysam.FastaFile(FA)
	T2Tseq=fa1.fetch(region=CHR + ":" + str(snw1) + "-" + str(enw1))
	name=CHR+":"+str(snw1)+"-"+str(enw1)
	namewin=CHR+":"+str(wstart)+"-"+str(wend)
	dfseltry=df[(df['st']>=snw1) & (df['en']<=enw1)]
	samlis=line_list[-1].split(",")
	dfall=dfseltry
	dfall = dfall.reset_index(drop=True)
	if dfall.shape[0]==0:
		samplesim={}
		samplesim[('T2TCHM13')]=str(fa1.fetch(region=CHR + ":" + str(wstart) + "-" + str(wend)))
		allsim[namewin]=samplesim
		cor.append([namewin,namewin])
		return allsim,cor,Vscore
	dfa=dfall[samlis]
	groups=group_columns_by_values(dfa)
	var_segment={}
	for varindex, seq in dfall['gene_seq'].items():
		pathdic={}
		for gtindex, subseq in enumerate(seq.split(",")):
			pathdic[gtindex]=subseq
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
			sampleVscore[tuple(groups[genotype])]=[0,0,allen,len(groups[genotype])]
		else:
			replacements={}
			confli_dic={}
			for varindex, value in enumerate(genotype):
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
			intervals = sorted(confli_dic.keys(), key=lambda x: x[0])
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
				difque=0
				setal=[]
				for value in sorted_items:
					refs_sub=value[0][0]
					refe_sub=value[0][1]+1
					difque=difque+len(value[1])
					setal.extend(range(refs_sub,refe_sub))
					mutable_seq[refs_sub:refe_sub]=value[1]
				allen=enw1-snw1+1
				samseq=str(mutable_seq)

				samplesim[tuple(groups[genotype])] = samseq
				difref=len(set(setal))
				sampleVscore[tuple(groups[genotype])]=[difref,difque,allen,len(groups[genotype])]
	samplesim[('T2TCHM13')]=T2Tseq
	allsim[namewin]=samplesim
	Vscore[namewin]=sampleVscore
	cor.append([namewin,name])
	return allsim,cor,Vscore


with open(args.w, 'r') as f:
	lines = f.readlines()

lines=lines[1:]

mp.set_start_method('fork', force=True)
with mp.Pool(int(args.p)) as pool:
    res=pool.map(process_line, lines)


with open("results.pkl", "wb") as f:
    pickle.dump(res, f)

print("mi")














