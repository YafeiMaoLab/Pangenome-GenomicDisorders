import numpy as np
import re
import math
import Levenshtein
import pandas as pd
import pysam
import multiprocessing as mp
import edlib
from collections import defaultdict
import argparse
import os
import subprocess

def motif_sim(submotif,motif_list):
    distances = []
    n = len(motif_list)
    for i in range(n):
        distance = edlib.align(motif_list[i], submotif,mode='global',task="path")['editDistance']
        distances.append(distance/max(len(motif_list[i]), len(submotif)))
    return min(distances)


def expand_motif(result_dict,motif, ref, interval,infector,alllenlist,molis):
	start,end = interval
	seq = (ref[start:(end + 1)]).upper()
	res1 = edlib.align(motif, seq, mode='HW', task="path")
	subseq=seq[res1['locations'][0][0]:(res1['locations'][0][1]+1)]
	minmotif_sim=motif_sim(subseq,molis)
	if minmotif_sim <= infector:	
		res1['locations']=test_intersect(res1['locations'])
		ninterval=[(start + x[0], start + x[1]) for x in res1['locations']]
		alllenlist.append(ninterval)
		_ = [result_dict[ref[x[0]:x[1]+1]].append(x) for x in ninterval]
		intervallist=find_non_continuous_intervals(start,end,ninterval,len(motif))
		for interval in intervallist:
			expand_motif(result_dict,motif, ref, interval,infector,alllenlist,molis)

def test_intersect(lis):
	new_lis=list(range(lis[0][0],lis[0][1]+1))
	new_tup=[(lis[0])]
	for li in range(1,len(lis)):
		ne=list(range(lis[li][0],lis[li][1]+1))
		if len(set(ne)&set(new_lis))/len(set(ne))>=0.7:
			continue
		else:
			new_lis.extend(ne)
			new_tup.append((lis[li]))
	return new_tup


def tuple_process(sorted_tuples,motif_len):
	result_dict = defaultdict(list)
	id=0
	result_dict[id].append(sorted_tuples[0])
	for tupid in range(1,len(sorted_tuples)):
		if abs(sorted_tuples[tupid][0]-sorted_tuples[tupid-1][1])<=math.ceil(motif_len * 0.20):
			result_dict[id].append(sorted_tuples[tupid])
		else:
			id=id+1
			result_dict[id].append(sorted_tuples[tupid])
	return result_dict

def find_non_continuous_intervals(refstart,refend,points,len_motif):
    intervals = []
    if points[0][0]!=refstart:
    	intervals.append((refstart,points[0][0]-1))
    for i in range(1, len(points)):
        if abs(points[i][0] - points[i - 1][1])>len_motif*0.5:
            intervals.append((points[i - 1][1]+1,points[i][0]-1))
    if points[-1][1]!=refend:
    	intervals.append((points[-1][1]+1,refend))
    return intervals



def cal_cn1(alllenlist, motif_len, tolerance, core=None):
    hits = sorted(hit for group in alllenlist for hit in group)
    if not hits:
        return None
    runs = tuple_process(hits, motif_len)
    if core is None:
        best = sorted(integrate_fragmentedmotif(runs, motif_len, tolerance))
    else:
        best = []
        for seed in runs:
            merged = integrate_fragmentedmotif(runs, motif_len, tolerance, seed)
            if len(merged) <= len(best):
                continue
            if merged[0][0] < core[1] and merged[-1][1] >= core[0]:
                best = merged
                if len(best) == len(hits):
                    break
        if not best:
            return None
    return len(best), best[0][0], best[-1][1], best


def process_vamos(store):
    storelistsort=sorted(store,reverse=True)
    m=storelistsort[0]
    havestore=list(range(m[1],m[2]))
    save=[]
    save.append(m)
    for m in storelistsort[1:]:
        now=set(list(range(m[1],m[2]+1)))
        if len(set(havestore) & now)/len(now)>=0.9:
            continue
        else:
            havestore.extend(now)
            save.append(m)
    return save

def integrate_fragmentedmotif(tuplist,motiflen,tolerance,seed=None):
	x=tuplist
	longest_key = seed if seed is not None else max(x, key=lambda k: len(x[k]))
	initlongest_key=longest_key
	nowlen=len(x[longest_key])
	nowlist=[]
	nowlist.extend(x[longest_key])
	nowkey=initlongest_key
	while longest_key + 1 in x:
	    next_start = x[longest_key + 1][0][0]
	    last_end = x[nowkey][-1][1]
	    if (next_start - last_end)/motiflen < min(3,math.ceil(tolerance * nowlen)) and (next_start - last_end)>=0:
	        nowlen=len(nowlist)
	        nowlist.extend(x[longest_key + 1])
	        nowlist=sorted(nowlist)
	        longest_key += 1
	        nowkey=longest_key
	    elif (next_start - last_end)/motiflen >-0.2 and (next_start - last_end)<=0:
	        nowlen=len(nowlist)
	        nowlist.extend(x[longest_key + 1])
	        nowlist=sorted(nowlist)
	        longest_key += 1
	        nowkey=longest_key
	    else:
	        longest_key += 1
	longest_key=initlongest_key
	nowkey=initlongest_key
	while longest_key - 1 in x:
	    before_start = x[longest_key - 1][-1][1]
	    last_end = x[nowkey][0][0]
	    if (last_end  - before_start)/motiflen>-0.2 and (last_end  - before_start)/motiflen<=0:
	        nowlen=len(nowlist)
	        nowlen=nowlist[-1][1]-nowlist[0][0]
	        nowlist.extend(x[longest_key - 1])
	        nowlist=sorted(nowlist)
	        longest_key -= 1
	        nowkey=longest_key
	    elif (last_end  - before_start)/motiflen<min(3,math.ceil(tolerance * nowlen)) and (last_end  - before_start)/motiflen>=0:
	        nowlen=len(nowlist)
	        nowlen=nowlist[-1][1]-nowlist[0][0]
	        nowlist.extend(x[longest_key - 1])
	        nowlist=sorted(nowlist)
	        longest_key -= 1
	        nowkey=longest_key
	    else:
	        longest_key -= 1
	return nowlist






def tuple_process(sorted_tuples,motif_len):
	result_dict = defaultdict(list)
	id=0
	result_dict[id].append(sorted_tuples[0])
	for tupid in range(1,len(sorted_tuples)):
		if abs(sorted_tuples[tupid][0]-sorted_tuples[tupid-1][1])<=math.ceil(motif_len * 0.20):
			result_dict[id].append(sorted_tuples[tupid])
		else:
			id=id+1
			result_dict[id].append(sorted_tuples[tupid])
	return result_dict



def makefasta(input_file,allseq):
	with open(input_file, 'w') as f:
		f.write('>sequence\n')
		f.write(allseq+ '\n')
	from tr_motif import TRF_ARGS
	result = subprocess.run(['trf', input_file, *TRF_ARGS], check=True, text=True, capture_output=True)
	result=result.stdout.split('\n')
	result=[item for item in result[1:] if item]
	return result





