import argparse
import pandas as pd
import os
import sys
parser = argparse.ArgumentParser(description='The bubble paths')
parser.add_argument('--i', help='path region')
parser.add_argument('--o', help='the threads')
parser.add_argument('--c', help='the threads')
args = parser.parse_args()

if (not os.path.exists(args.c)) or os.path.getsize(args.c) == 0:
    open(args.o, 'w').close()
    sys.exit(0)

indexcsv=pd.read_csv(args.c,sep="\t",header=None)
chrpasm=list(set(indexcsv[3]))



with open(args.i, 'r') as fin, open(args.o, 'w') as fout:
    for line in fin:
        line_list = line.rstrip('\n').split('\t')
        samname = (
            line_list[1] + "@" +
            line_list[2] + "@" +
            line_list[3] + "@" +
            line_list[4] + "@" +
            line_list[5]
        )
        if samname in chrpasm:
            fout.write(line)