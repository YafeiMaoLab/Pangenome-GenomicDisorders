#!/usr/bin/env python3
import argparse

parser=argparse.ArgumentParser()
parser.add_argument("-i","--input",required=True)
parser.add_argument("-o","--output",required=True)
args=parser.parse_args()

def revcomp(seq):
    table=str.maketrans("ACGTNacgtn","TGCANtgcan")
    return seq.translate(table)[::-1]

n=0
with open(args.input) as f,open(args.output,"w") as out:
    for line in f:
        if line.startswith("#"):
            out.write(line)
            continue
        x=line.rstrip("\n").split("\t")
        if len(x)<8:
            continue
        if "INV" not in x[7]:
            continue
        ref=x[3]
        alt=x[4]
        if len(alt)<2:
            continue
        anchor=alt[0]
        query=alt[1:]
        x[4]=anchor+revcomp(query)
        x[7]=x[7].replace("INV=YES","INV=RC")
        out.write("\t".join(x)+"\n")
        n+=1

print("INV records:",n)
print("Output:",args.output)