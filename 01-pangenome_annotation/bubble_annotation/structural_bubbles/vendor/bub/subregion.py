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

parser = argparse.ArgumentParser(description='The bubble paths')
parser.add_argument('--pr', help='path region')
parser.add_argument('--threads', help='the threads')
args = parser.parse_args()



subpath=args.pr
# subpath="/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/Wpath/HG02015_1.W"
# subpath="/home/jmhan/COMPLEXFEATURE/09_bubble_only/01_GFA/chr1/chr1:1-2000000.path"
if (not os.path.exists("../Sregional.node")) or os.path.getsize("../Sregional.node") == 0:
    open("path.txt", 'w').close()
    sys.exit(0)

if (not os.path.exists("chrpsam")) or os.path.getsize("chrpsam") == 0:
    open("path.txt", 'w').close()
    sys.exit(0)

sdpa=pd.read_csv("../Sregional.node",sep="\t",header=None)
indexcsv=pd.read_csv("chrpsam",sep="\t",header=None)
indexcsv['item'] = (
    indexcsv[0].astype(str) + ":" +
    indexcsv[1].astype(str) + "-" +
    indexcsv[2].astype(str)
)

group_dict = sdpa.groupby(2)[1].apply(list).to_dict()
index_dict = indexcsv.groupby('item')[6].apply(list).to_dict()



aldicmulti = defaultdict(list)
aldicmultipath=defaultdict(list)
aldicmultinode = defaultdict(list)
aldicmultiori = defaultdict(list)
with open(subpath, 'r') as f:
    lines = f.readlines()





for line in lines:
    line_list = line.strip().split('\t')
    pa=line_list[6]
    samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
    # print(samname)
    nodelist = pa.replace('>', ' ').replace(',', ' ').replace('<', ' ').split()
    nodelistdict = {value: index for index, value in enumerate(nodelist)}
    aldicmulti[samname] = nodelistdict
    aldicmultipath[samname] = pa
    orilis=re.findall(r'[><]',pa)
    nodelis=re.findall(r'\d+', pa)
    aldicmultiori[samname]=orilis
    aldicmultinode[samname]=nodelis


del lines

# chrpathsam=aldicmulti.keys()

def process_item(item):
    chrpathsam=index_dict.get(item, [])
    # chrpathsam=list(indexcsv[indexcsv['item']==item][6])
    print(item)
    alist=[]
    t2tmotiflist=[]
    i=0
    vntrid=item
    i=i+1
    storep=[]
    # print(vntrid)
    vntridcopy_number={}
    result_dict = {}
    allnodesetsub = {str(i) for i in group_dict.get(item, [])}
    # allnodesetsub=list(sdpa[sdpa[2]==item][1])
    # allnodesetsub= set([str(i) for i in allnodesetsub])
    numbers = allnodesetsub
    for sam in chrpathsam:
        # print(sam)
        pa=aldicmultipath[sam]
        samno=aldicmulti[sam]
        end=pd.DataFrame(numbers)
        end.index=numbers
        end['node']=end.index
        end['sampos'] = end['node'].apply(lambda x: samno.get(x))
        no=end.dropna(subset=['sampos'])
        if len(no)==0:
            continue
        fro=min(no['sampos'])
        to=max(no['sampos'])
        ndori=aldicmultiori[sam]
        nd = aldicmultinode[sam]
        sanoden=nd[int(fro):(int(to)+1)]
        nd_ori = pd.DataFrame({'nd': sanoden, 'ndori': ndori[int(fro):(int(to)+1)]})
        nd_ori['ndori'] = nd_ori['ndori'] .replace({'<': '-,', '>': '+,'})
        nd_ori['mer']=nd_ori['nd']+nd_ori['ndori']
        path=''.join(nd_ori['mer'].astype(str))
        if len(set(sanoden)-set(allnodesetsub))==0:
            result_dict[vntrid+"@"+sam]=path
        else:
            with open("errlog", "a") as log_file:
                log_file.write(vntrid+"@"+sam+"PATH ERROR!" + "\n")
                # print("PATH ERROR!")  
    return result_dict

with mp.Pool(processes=int(args.threads)) as pool:
    # print("E")
    results = pool.map(process_item, set(sdpa[2]))


storep=[]
for res in results:
    for key,value in res.items():
        storep.append(['P',key,value,"*"])

pathdf=pd.DataFrame(storep)
print("OK")
pathdf.to_csv("path.txt", sep="\t", index=False, header=False)