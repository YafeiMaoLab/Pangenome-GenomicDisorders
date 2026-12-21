import re
import argparse
import pandas as pd
import subprocess
import sys
import warnings
warnings.filterwarnings('ignore')
import itertools
import os









	




parser = argparse.ArgumentParser(description='Pan-SD-idencordinate')
parser.add_argument('--i', help='input file')
parser.add_argument('--S', help='corresponding sample name')
parser.add_argument('--c', help='chromosome')
parser.add_argument('--l', help='foloder list of the corresponding chromosome')
parser.add_argument('--p', help='work folder absolute path')
args = parser.parse_args()




sam=args.S
inputpos=args.i
workdir=args.p
cordir=args.l
CHR=args.c








if not os.path.exists(f"{cordir}/{sam}_{CHR}.csv"):
    print(f"File {cordir}/{sam}_{CHR}.csv does not exist. Exiting normally.")
    sys.exit(0)

with open(f"{cordir}/{sam}_{CHR}.csv", 'r') as f:
    lines = f.readlines()

dfG=pd.DataFrame([line.strip().split('\t') for line in lines])

if dfG.empty:
    print("dfG is empty. Exiting with status 0.")
    pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
    sys.exit(0)

dfG['pos']=dfG[0]+":"+dfG[1]+"-"+dfG[2]


import pandas as pd
import pickle
import io

index_file = inputpos+".idx"

print("Loading index file...")
with open(index_file, 'rb') as idx_f:
    pos_to_offsets = pickle.load(idx_f)





xx=0
candi_seg_dict={}
valid_pairs = set()
for name,pos_set in dfG.groupby(4)['pos']:
    print(name)
    pos_set_lis=(pos_set.tolist())
    all_lines=[]
    with open(f"{workdir}/{sam}_{name.strip()}.bed", 'r') as f:
        lines = f.readlines()
        all_lines.extend([line.strip().split('\t') for line in lines])
    if not all_lines:
        print("all_lines is empty. Exiting with status 0.")
        pd.DataFrame().to_csv(outputfile, sep='\t', index=False)
        sys.exit(0)
    inter_pos=pd.DataFrame(all_lines)
    A=set(inter_pos[7])
    for line in pos_set_lis:
        xx=xx+1
        print(xx)
        if line in candi_seg_dict.keys():
            B=candi_seg_dict[line]
            print("yes")
        else:
            collected_lines = []
            with open(inputpos, 'r') as f:
                offsets = pos_to_offsets.get(line, [])
                for off in offsets:
                    f.seek(off)
                    collected_lines.append(f.readline())
            if not collected_lines:
                continue
            backbone = pd.read_csv(io.StringIO("".join(collected_lines)), sep='\t', header=None) 
            backbone[8]=backbone[8].astype(str)
            B=set(backbone[8])
            candi_seg_dict[line]=B
        intersection = A & B
        if intersection:
            valid_pairs.add((name, line))

dfG = dfG[dfG.apply(lambda row: (row[4], row['pos']) in valid_pairs, axis=1)].reset_index(drop=True)
print(dfG)
dfG.to_csv(f"{cordir}/{sam}_{CHR}.filt.csv", sep='\t', index=False,header=None)
