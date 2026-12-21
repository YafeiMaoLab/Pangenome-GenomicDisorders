import pandas as pd
from collections import defaultdict
import lmdb
import re
import msgpack
import warnings
import argparse
import json
import multiprocessing as mp
import pysam
from Bio.Seq import Seq
import edlib
import pandas as pd
import subprocess
import sys
from pyfaidx import Fasta
import warnings
import msgpack

warnings.filterwarnings('ignore')

parser = argparse.ArgumentParser(description='Pan-VNTR-coordi')
parser.add_argument('--CHR', help='chromsome')
parser.add_argument('--CHRp', help='chromsome')
parser.add_argument('--w', help='the fold of W path')
parser.add_argument('--o', help='outputfile')
parser.add_argument('--s', help='sample name')
parser.add_argument('--script', help='script of VNTR calculation')
parser.add_argument('--fapath', help='Fasta path')
args = parser.parse_args()

sys.path.append(args.script)
from vnre_fun_moti import *
allWfold=args.w
CHRn=args.CHR
CHR_val=args.CHRp
ALSAM=pd.read_csv("INSOTHER.al.sam", sep='\t')
ALSAM=list(set(ALSAM['7']))
findpos_cleaned=pd.read_csv("INSOTHER.al.clean", sep='\t')
dbfile= allWfold+"seg_db"


import lmdb
env = lmdb.open(dbfile, map_size=20 * 1024 * 1024 * 1024,create=False,readonly=True, lock=False,max_readers=1000)



all_positions = []
for pos_str in findpos_cleaned['13']:
    positions = [int(x) for x in pos_str.split(',')]
    all_positions.extend(positions)

allpos=list(set(all_positions))
allpos=[str(pos) for pos in allpos]
allWfold=args.w
sam=args.s
dic = pd.read_csv(allWfold+"/cor_name.bed",sep="\t",header=None)
directory_path = allWfold+"/Wpath/"
dic['path'] = dic.apply(lambda row: f"{directory_path}{row[0]}/{row[1]}_{CHRn}.W", axis=1)

Wfile=list(dic[dic[1]==sam]['path'])[0]
samN=list(dic[dic[1]==sam][0])[0]
samdict={}
with open(Wfile, 'r') as f:
    lines = f.readlines()

local_dict = defaultdict(list)
for line in lines:
    line_list = line.strip().split('\t')
    samname=line_list[1]+"@"+line_list[2]+"@"+line_list[3]+"@"+line_list[4]+"@"+line_list[5]
    local_dict[samname] = line_list[6]




keys = ALSAM
local_dict = {k: local_dict[k] for k in keys if k in local_dict}

if local_dict=={}:
    alldflisdf=pd.DataFrame()
    alldflisdf.to_csv(args.o, index=True, sep="\t")
    sys.exit(0)

allist=[]
dic_pos_s={}
dic_pos_e={}

dic_path={}
for key in local_dict.keys():
    print(key)
    value=local_dict[key]
    symbols = re.findall(r'[<>]',value)
    numbers = re.findall(r'\d+', value)
    end = pd.DataFrame()
    end['ori']=symbols
    end['node']=numbers
    with env.begin(write=False) as txn:
        cursor = txn.cursor()
        values = cursor.getmulti([key.encode('utf-8') for key in numbers])
        end['fa'] = [msgpack.unpackb(value[1]) for value in values if value[1] is not None]
    end['fa'] = end['fa'].fillna('NA')
    end['base_count'] = end['fa'].apply(lambda x: len(x))
    end['pos']=end['base_count'].cumsum()
    end['pos_s']=end['pos']-end['base_count']
    filtered_end = end[end['node'].isin(allpos)]
    filtered_end['path']=key
    filtered_end['inis']=filtered_end['path'].str.split('@').str[3].astype(int)
    filtered_end['pos']=filtered_end['inis']+filtered_end['pos']
    filtered_end['pos_s']=filtered_end['inis']+filtered_end['pos_s']
    subdic=filtered_end.set_index('node')['path'].to_dict()
    dic_path.update(subdic)
    allist.append(filtered_end)
    subdic=filtered_end.set_index('node')['pos_s'].to_dict()
    dic_pos_s[key]=subdic
    subdic=filtered_end.set_index('node')['pos'].to_dict()
    dic_pos_e[key]=subdic

df=pd.concat(allist)
segment_positions=list(df['node'])
def check_positions_in_segments(pos_str):
    positions = set(str(x) for x in pos_str.split(','))
    corres_path=list(set([dic_path.get(pos) for pos in positions]))
    issub=positions.issubset(segment_positions)
    if len(corres_path)==1:
        return [issub,corres_path[0]]
    else:
        return [issub, None]


res_series=findpos_cleaned['13'].apply(check_positions_in_segments)
res_df = pd.DataFrame.from_records(res_series.tolist(), columns=['in_segments', 'corres_path'])
findpos_cleaned=pd.concat([findpos_cleaned, res_df], axis=1)

examin=findpos_cleaned[findpos_cleaned['in_segments']==True]
print(examin)
print("yes")
examin['corres_path']=examin['7']
examin['part_chr'] = examin['corres_path'].str.split('@').str[2]
examin['part_hap'] = examin['corres_path'].str.split('@').str[1]
examin['part_sam'] = examin['corres_path'].str.split('@').str[0]
print(examin)
examin['tem']=examin['part_sam']+"_"+examin['part_hap']
examin = examin[examin['tem'] == sam]
examin['chr']=examin['part_sam']+"#"+examin['part_hap']+"#"+examin['part_chr']





import pandas as pd
import pickle
from collections import defaultdict
import glob
import argparse
import pysam
import sys
from collections import Counter
from Bio.Seq import Seq
import warnings
warnings.filterwarnings('ignore')


class ExpandedWindowLimit(Exception):
    pass


def generate_motif_pos(iterid,trans,molis):
    from tr_motif import MOTIF
    motiflen=len(row['5'])
    st=stal-iterid*motiflen-20
    en=enal+iterid*motiflen+20
    if st==0:
        st=st+1
    if st<0:
        st=1
    if en>maxlength:
        en=maxlength
    if en - st + 1 > MOTIF["max_tr_bp"]:
        raise ExpandedWindowLimit(dict(start=int(st), end=int(en),
            window_bp=int(en-st+1), limit_bp=MOTIF["max_tr_bp"],
            round=(iterid+1)//2, direction=trans))
    T2TSeq = fa.fetch(region=row['chr']+":"+str(st)+"-"+str(en))
    ref=T2TSeq.upper()
    if trans==2:
        ref=str(Seq(T2TSeq).reverse_complement())
    storelistn=[]
    motif=cnmotif
    resdict,interval, motiflist, alllenlist = defaultdict(list),(0, len(ref)), [motif], []
    expand_motif(resdict,motif, ref, interval,MOTIF["max_edit_ratio"],alllenlist,molis)
    if alllenlist!=[]:
        lo, hi = row.get('core', (a, b))
        core = (lo-st+1, hi-st+1) if trans == 1 else (en-hi, en-lo)
        cn=cal_cn1(alllenlist,len(motif),MOTIF["gap_tolerance"],core)
        if cn is None:
            return [],st,en-st
        cn=list(cn)
        motiflist=[]
        for mo in cn[3]:
            motiflist.append(ref[mo[0]:(mo[1]+1)])
        cn.append(motiflist)
        storelistn.append(cn)   
    return storelistn,st,en-st






alldflis=[]
print(sam)
FA=args.fapath+samN+".fa"
fa = pysam.FastaFile(FA)
for index,row in examin.iterrows():
    print(examin)
    print(row)
    maxlength=fa.get_reference_length(row['chr'])
    corpath=row['corres_path']
    motiflen=len(row['5'])
    seglis=row['13'].split(",") + [str(row['12'])]
    a=min(pd.Series(seglis).map(dic_pos_s[corpath]))
    b=max(pd.Series(seglis).map(dic_pos_e[corpath]))
    stal=a
    if stal==0:
        stal=1
    enal=b
    ini1=0       
    cnn1="a"   
    for cnmotif in [row['5']]:
        initid = 1
        lastcn = 0
        cncopy = None
        stale = 0
        iternum = 0
        while True:
            iternum += 1
            storelist, st, lena = generate_motif_pos(initid,1,[row['5']])
            initid += 2
            if len(storelist)==0:
                if cncopy is None:
                    if iternum >= 10:
                        break
                    continue
            else:
                candidate = process_vamos(storelist)
                lastcn = candidate[0][0]
                if cncopy is None or lastcn > cncopy[0][0]:
                    cncopy = candidate + [lena, st]
                    stale = 0
                    continue
            stale += 1
            if stale == 3:
                if cncopy[0][0] > ini1:
                    ini1 = cncopy[0][0]
                    cnn1 = cncopy
                break
    ini2=0  
    cnn2="a"        
    for cnmotif in [row['5']]:
        if ini1>10:
            break
        initid = 1
        lastcn = 0
        cncopy = None
        stale = 0
        iternum = 0
        while True:
            iternum += 1
            storelist, st, lena = generate_motif_pos(initid,2,[row['5']])
            initid += 2
            if len(storelist)==0:
                if cncopy is None:
                    if iternum >= 10:
                        break
                    continue
            else:
                candidate = process_vamos(storelist)
                lastcn = candidate[0][0]
                if cncopy is None or lastcn > cncopy[0][0]:
                    cncopy = candidate + [lena, st]
                    stale = 0
                    continue
            stale += 1
            if stale == 3:
                if cncopy[0][0] > ini2:
                    ini2 = cncopy[0][0]
                    cnn2 = cncopy
                break
    if ini2>ini1:
        outmax=cnn2
        trans=2
    else:
        outmax=cnn1
        trans=1
    if ini2==0 and ini1==0:
        poslis=[row[0],0,sam,row['chr'],a,b,row['5'],-1,row['1'],row['2'],row['3'],row['5']]
    else:
        molis=[outmax[0][4]] if not isinstance(outmax[0][4], list) else set(outmax[0][4])
        if outmax[0][2]-outmax[0][1]!=0:
            positions = []
            for start, end in outmax[0][3]:
                positions.extend(range(start, end + 1))
            position_counts = Counter(positions)
            count_one_positions = [pos for pos, count in position_counts.items() if count == 1]
            simindex=len(count_one_positions)/((outmax[0][2]-outmax[0][1])+1)
        else:
            simindex=-1
        if trans==2:
            poslis=[row[0],outmax[0][0],sam,row['chr'],outmax[-1]+outmax[-2]-outmax[0][2],outmax[-1]+outmax[-2]-outmax[0][1],",".join(molis),simindex,row['1'],row['2'],row['3'],row['5']]
        else:
            poslis=[row[0],outmax[0][0],sam,row['chr'],outmax[-1]+outmax[0][1],outmax[-1]+outmax[0][2],",".join(molis),simindex,row['1'],row['2'],row['3'],row['5']]
    alldflis.append(poslis)


alldflisdf=pd.DataFrame(alldflis)
alldflisdf.to_csv(args.o, index=True, sep="\t")

