"""Score legacy graph-refinement shards using a shared read-only k-mer database."""
import argparse
import multiprocessing as mp
import os
from pathlib import Path
import pickle

from Bio.Seq import Seq
import pandas as pd
import pysam


def kmer_cal(seq,size):
    kmers = [str(seq[i:i+size]) for i in range(len(seq) - size + 1)]
    kmers = list(filter(lambda kmer: 'N' not in kmer, kmers))
    kmers = list(filter(lambda kmer: 'D' not in kmer, kmers))
    rkmers = [str(seq[i:i+size].reverse_complement()) for i in range(len(seq) - size + 1)]
    rkmers = list(filter(lambda kmer: 'N' not in kmer, rkmers))
    rkmers = list(filter(lambda kmer: 'D' not in kmer, rkmers))
    result = [min(kmer1, kmer2) for kmer1, kmer2 in zip(kmers, rkmers)]
    return(set(result))


def process_item(item, res, fasta):
    keys=res[item].keys()
    simdf=[]
    sample=item.split("@")[0]+"_"+item.split("@")[1]
    for winn in keys:
        val= res[item][winn]
        CHR="_".join(winn.split("_")[:-2])
        S=winn.split("_")[-2]
        E=winn.split("_")[-1]
        winname=CHR+":"+S+"-"+E
        T2Tseq=fasta.fetch(region=winname).upper()
        refkmerset=kmer_cal(Seq(T2Tseq),21)
        refkmerSDset=refkmerset & loaded_set
        # div=1-divl[1]/(divl[2]-divl[0]+divl[1])
        div=1-(val[3]+val[2])/((val[1]-val[0])+val[3])
        samseq=val[5].upper()
        samkmer=kmer_cal(Seq(samseq),21)
        corres_win=CHR+":"+str(int(val[0]))+"-"+str(int(val[1]))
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
        simdf.append([item,sample,sim1,sim2,sim3,sim4,corres_win,winname,div])
    return simdf


def score_shard(job):
    partition, round_id, reference = job
    suffix = ".reg.out.sub" if round_id == 1 else ".reg.out.sub2"
    target = Path(f"{partition}{suffix}")
    with open(f"{partition}.res{round_id}.pkl", "rb") as stream:
        records = pickle.load(stream)
    data = []
    with pysam.FastaFile(reference) as fasta:
        for item in records:
            data.extend(process_item(item, records, fasta))
    temp = target.with_suffix(target.suffix + ".tmp")
    pd.DataFrame(data).to_csv(temp, sep="\t")
    os.replace(temp, target)
    return partition


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--database", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--round", type=int, choices=(1, 2), required=True)
    parser.add_argument("--threads", type=int, required=True)
    args = parser.parse_args()
    global loaded_set
    with open(args.database, "rb") as stream:
        loaded_set = pickle.load(stream)
    jobs = [(index, args.round, args.reference) for index in range(1, 20)]
    with mp.get_context("fork").Pool(min(len(jobs), args.threads)) as pool:
        for partition in pool.imap_unordered(score_shard, jobs):
            print(f"Scored round {args.round} partition {partition}", flush=True)


if __name__ == "__main__":
    main()
