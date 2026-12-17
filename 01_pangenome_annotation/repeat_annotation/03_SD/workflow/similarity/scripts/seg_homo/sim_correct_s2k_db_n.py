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
# parser.add_argument('--vcf', help='chromsome vcf file')
# parser.add_argument('--w', help='chromsome window file')
# parser.add_argument('--o', help='output file')
parser.add_argument('--r', help='reference path')
parser.add_argument('--p', help='processes of running')
parser.add_argument('--d1', help='inter-seg kmer database')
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
	kmers = list(filter(lambda kmer: 'D' not in kmer, kmers))
	rkmers = [str(seq[i:i+size].reverse_complement()) for i in range(len(seq) - size + 1)]
	rkmers = list(filter(lambda kmer: 'N' not in kmer, rkmers))
	rkmers = list(filter(lambda kmer: 'D' not in kmer, rkmers))
	result = [min(kmer1, kmer2) for kmer1, kmer2 in zip(kmers, rkmers)]
	return(set(result))

### ref的kmer和对应的SDkmer
# with open("new.win.al", 'r') as f:
# 	lines = f.readlines()


with open(args.d1+"inter_seg_kmer.pkl", 'rb') as f:
	loaded_set = pickle.load(f)

# refkmer={}
# refSDkmer={}
# for line in lines:
# 	print(line)
# 	line_list = line.strip().split('\t')
# 	CHR=line_list[0]
# 	wstart=int(line_list[1])
# 	if wstart==0:
# 		wstart=1
# 	wend=int(line_list[2])
# 	FA=args.r
# 	fa1 = pysam.FastaFile(FA)
# 	T2Tseq=fa1.fetch(region=CHR + ":" + str(wstart) + "-" + str(wend))
# 	name=CHR+":"+str(wstart)+"-"+str(wend)
# 	refkmerset=kmer_cal(Seq(T2Tseq),21)
# 	refkmerSDset=refkmerset & loaded_set
# 	refkmer[name]=refkmerset
# 	refSDkmer[name]=refkmerSDset



import pickle
with open("results.pkl", "rb") as f:
    res = pickle.load(f)
	# for subres in res:
	# 	now=list(subres[0].keys())[0]
	# 	if now=="CHM13#0#chrX:1830001-1831000":
	# 		break
	# for item in res:
	# 	keys=next(iter(item[0]))
	# 	for sample in item[0][keys]:
	# 		samseq=item[0][keys][sample]
	# 		if "D" in samseq and len(set(samseq))!=1:
	# 			print(keys)
	# 			print(sample)
	# 			print(samseq)
	# 			break



## 5.kmer database

# with open(args.d1+"inter_seg_kmer.pkl", 'rb') as f:


def process_item(item):
	keys=next(iter(item[0]))
	print(keys)
	simdf=[]
	winn=item[1][0][0]
	FA=args.r
	fa1 = pysam.FastaFile(FA)
	T2Tseq=fa1.fetch(region=winn).upper()
	refkmerset=kmer_cal(Seq(T2Tseq),21)
	refkmerSDset=refkmerset & loaded_set
	for sample in item[0][keys]:
		if item[2]!={}:
			if sample in item[2][keys].keys():
				divl=item[2][keys][sample]
				# div=1-divl[1]/(divl[2]-divl[0]+divl[1])
				div=1-(divl[1]+divl[0])/(divl[2]+divl[1])
				fre=divl[3]
			else:
				div="."
				fre="."
		else:
			div="."
			fre="."
		samseq=item[0][keys][sample].upper()
		samkmer=kmer_cal(Seq(samseq),21)
		if len(samkmer)!=0:
			samSDkmer=samkmer & loaded_set
			samSDkmer_corref=samSDkmer & refkmerSDset ##一致的SDkmer
			ncor_kmer=samkmer-refkmerset ##不一致的kmer
			ncor_SDkmer=ncor_kmer & loaded_set
			sim = len(samkmer & loaded_set) / len(samkmer)
			if (len(refkmerset)==0):
				sim1="."
			else:
				sim1 = len(samSDkmer_corref) / len(refkmerset)
			if (len(ncor_kmer)==0):
				sim2="."
			else:
				sim2 = len(ncor_SDkmer) / len(ncor_kmer)
			if (len(samSDkmer)==0):
				sim4="."
			else:
				sim4 = len(samSDkmer_corref) / len(samSDkmer)
			sim3= len(samSDkmer) / len(samkmer)
		else:
			sim="."
			sim1="."
			sim2="."
			sim3="."
			sim4="."
		if isinstance(sample, str):
			simdf.append([sample,sim1,sim2,sim3,sim4,item[1][0][1],item[1][0][0],div,fre])
		else:
			for sam in sample:
				simdf.append([sam,sim1,sim2,sim3,sim4,item[1][0][1],item[1][0][0],div,fre])
	return simdf

with mp.Pool(int(args.p)) as pool:
    results = pool.map(process_item, res)


allis=[]
for xx in results:
    allis.extend(xx)

data=pd.DataFrame(allis)
data.to_csv("reg.out_n",sep='\t')




