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
parser.add_argument('--threads', help='the threads')
parser.add_argument('--gfa', help='the threads')
parser.add_argument('--refnode', help='the threads')
parser.add_argument('--base', help='the threads')
parser.add_argument('--sam', help='the threads')

args = parser.parse_args()
gfa_path = args.gfa ## "/home/jmhan/project/APG_v1/run_decom/run/02_index_construction/del2.bub/my.gfab"
base_dir=args.base
sam_list_file=args.sam


pos = pd.read_csv(args.refnode, sep='\t', header=None) ##"args.refnode  "/home/jmhan/project/APG_v1/run_decom/run/01_preproc/spli_reg/chr13.posCHM.txt"
pos[3]=pos[3].astype(str)
start_dict = dict(zip(pos[3], pos[1]))
end_dict = dict(zip(pos[3], pos[2]))


subpath="insam"
# subpath="/home/jmhan/project/HPRC_v2/run_decom/run/01_preproc/Wpath/HG02015_1.W"
# subpath="/home/jmhan/COMPLEXFEATURE/09_bubble_only/01_GFA/chr1/chr1:1-2000000.path"
if (not os.path.exists("Sregional.node")) or os.path.getsize("Sregional.node") == 0:
    open("path.txt", 'w').close()
    sys.exit(0)

if (not os.path.exists("chrpsam")) or os.path.getsize("chrpsam") == 0:
    open("path.txt", 'w').close()
    sys.exit(0)



import subprocess
def run_gfa(gfa_path, item, CHR, n_s, o_s, n_e, o_e,cut_points):
    S,E=min(n_s,o_s),max(n_e,o_e)
    gfa=f"./GFA/{item}.gfa"
    subprocess.run(["gfabase","sub",gfa_path,f"{CHR}:{S}-{E}","--range","--view","--cutpoints",str(cut_points),"--guess-ranges","-o",gfa],check=True)
    subprocess.run(f"""awk '$1=="S" && /SO:i:/ {{for(i=3;i<=NF;i++) if($i ~ /^SO:i:/) {{split($i,a,":"); print a[3],a[3]+length($3)}}}}' {gfa} | sort -k1,1n > ./GFA/{item}.tes""",shell=True,executable="/bin/bash",check=True)
    subprocess.run(f"""awk -v reg="{item}" 'BEGIN{{OFS="\\t"}}$1=="S"{{print $1,$2,reg}}' {gfa} | sort -k2,2n -u > ./GFA/{item}.n.Sregional.node""",shell=True,executable="/bin/bash",check=True)
    with open(f"./GFA/{item}.tes") as f:
        first=f.readline().split()
        last=first
        for line in f:
            last=line.split()
    return int(first[0]),int(last[1])



def run_bed_intersect(item, CHR, o_s, o_e, sam_list_file, base_dir, out_dir="./GFA"):
    os.makedirs(out_dir, exist_ok=True)
    tem = f"{out_dir}/{item}.chan.tem"
    out = f"{out_dir}/{item}.chrpsam_update"
    for f in (tem, out):
        os.path.exists(f) and os.unlink(f)
    with open(tem, "w") as f:
        f.write(f"{CHR}\t{o_s}\t{o_e}\n")
    cmd = '''
    while read -r x sam y; do
        [[ -z $sam ]] && continue
        b="${4}/01_preproc/Wpath/${sam}/temp"
        [ -f "$b" ] && bedtools intersect -a "$1" -b "$b" -wa -wb >> "$2"
    done < "$3"
    '''
    r = subprocess.run(["bash","-c",cmd,"",tem,out,sam_list_file,base_dir], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"bedtools fail:\n{r.stderr}")
    return out

sdpa=pd.read_csv("./Sregional.node",sep="\t",header=None)
indexcsv=pd.read_csv("chrpsam",sep="\t",header=None)
indexcsv['item'] =indexcsv[3]

group_dict = sdpa.groupby(2)[1].apply(list).to_dict()
index_dict = indexcsv.groupby('item')[7].apply(list).to_dict()

nout = pd.read_csv("./GFA/n_out", sep='\t', header=None) ##"args.refnode


aldicmulti = defaultdict(list)
aldicmultipath=defaultdict(list)
aldicmultinode = defaultdict(list)
aldicmultiori = defaultdict(list)
with open(subpath, 'r') as f:
    chrom_alsam = f.readlines()

for sam_chrom in chrom_alsam:
    subpath1=sam_chrom.strip()
    print(subpath1)
    with open(subpath1, 'r') as f:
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
    vntrid=item
    # print(vntrid)
    allnodesetsub = {str(i) for i in group_dict.get(item, [])}
    # allnodesetsub=list(sdpa[sdpa[2]==item][1])
    # allnodesetsub= set([str(i) for i in allnodesetsub])
    numbers = allnodesetsub
    s_e_row=nout[nout[3]==item]
    o_s=list(s_e_row[1])[0]
    o_e=list(s_e_row[2])[0]
    all_var=True
    pending_sams = chrpathsam.copy()
    attempts = 0
    while all_var:
        attempts += 1
        if attempts > 30:
            raise RuntimeError(f"{item}: graph repair did not converge after 30 passes") 
        result_dict = {}
        while len(pending_sams) > 0:
            sam = pending_sams.pop(0)   # 取出队首样本处理
            print(sam)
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
                n_node=list(set(sanoden)-set(allnodesetsub))
                s_lis=[start_dict[x] for x in n_node if x in start_dict]
                e_lis=[end_dict[x] for x in n_node if x in end_dict]
                
                if len(s_lis)==0:
                    n_s=o_s
                else:
                    n_s=min(start_dict[x] for x in n_node if x in start_dict)
                if len(e_lis)==0:
                    n_e=o_e
                else:
                    n_e=max(end_dict[x] for x in n_node if x in end_dict)
                CHR=list(s_e_row[0])[0]
                inter={}
                cut_points=2
                while cut_points <= 8:
                    n_o_s_e=run_gfa(gfa_path, item, CHR, n_s, o_s, n_e, o_e,cut_points)
                    o_s=n_o_s_e[0]
                    o_e=n_o_s_e[1]
                    run_bed_intersect(item, CHR, o_s, o_e, sam_list_file, base_dir, out_dir="./GFA")
                    indexcsv_n=pd.read_csv(f"./GFA/{item}.chrpsam_update",sep="\t",header=None)
                    pending_sams=list(indexcsv_n[6])
                    cut_points=cut_points+1
                    sdpa_n=pd.read_csv("./GFA/"+item+".n.Sregional.node",sep="\t",header=None)
                    allnodesetsub = {str(i) for i in list(sdpa_n[1])}
                    inter=allnodesetsub & set(n_node)
                    if len(set(inter))==len(set(n_node)):
                        break
                else:
                    raise RuntimeError(f"{item}: unresolved missing graph nodes for {sam} after cutpoints=8")
                numbers = allnodesetsub
                print("updating...")
                break
        if len(pending_sams)==0:
            all_var=False
            storep=[]
            for key,value in result_dict.items():
                storep.append(['P',key,value,"*"])
            pathdf=pd.DataFrame(storep)
            print("OK")
            pathdf.to_csv("./PATH/"+item+".path.dou.bef", sep="\t", index=False, header=False)
    return result_dict

with mp.Pool(processes=int(args.threads)) as pool:
    # print("E")
    results = pool.map(process_item, set(sdpa[2]))


# storep=[]
# for res in results:
#     for key,value in res.items():
#         storep.append(['P',key,value,"*"])

# pathdf=pd.DataFrame(storep)
# print("OK")
# pathdf.to_csv("path.txt", sep="\t", index=False, header=False)