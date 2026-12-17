import pandas as pd
import pickle
from collections import defaultdict
import glob
import argparse
from tr_motif import MOTIF
import pysam
import sys
from collections import Counter
from Bio.Seq import Seq
import warnings
warnings.filterwarnings('ignore')







parser = argparse.ArgumentParser("integrate pkl file")
# parser.add_argument("-init", "--init", type=str, required=True, help="the init cn file")
parser.add_argument("-i", "--i", type=str, required=True, help="the input file")
parser.add_argument("-o", "--o", type=str, required=True, help="the output file")
parser.add_argument('--script', help='script of VNTR calculation')
parser.add_argument('--fapath', help='VNTR')
parser.add_argument('--w', help='the path of the pair samples')
args = parser.parse_args()


carname=pd.read_csv(args.w+"cor_name.bed",sep="\t",header=None)
cor_dict = dict(zip(carname.iloc[:, 1], carname.iloc[:, 0]))
sys.path.append(args.script) #'/home/jmhan/project/APG/github_final/01_1p36/index_construction/script/intra_seg'
from vntr_fun import *


# initcn=args.init
file_name=args.i
# file_name="0pos.pkl"
initcn="can.VNTR.pos"
T2Tpos = pd.read_csv(initcn,sep="\t",header=None)
T2Tpos.columns=['CHR','S','E','CN','MOTIF']
id_suffix = (T2Tpos.groupby(['CHR', 'S', 'E']).cumcount() + 1).astype(str)
T2Tpos['inde'] = T2Tpos['CHR'] + "_" + T2Tpos['S'].astype(str) + "_" + T2Tpos['E'].astype(str)+"@"+ id_suffix
motifdic=T2Tpos.set_index('inde')['MOTIF'].str.split(",").to_dict()




# def process_pkl(file_name):

print(file_name)
with open(file_name, 'rb') as f:
    results = pickle.load(f)  # 从文件中加载结果


def recount(fa, chrom, lo, hi, core_lo, core_hi, motif):
    """Expand both orientations while keeping the projected core fixed."""
    best = None
    length = fa.get_reference_length(chrom)
    if not 0 <= lo < hi <= length:
        return None
    for reverse in (False, True):
        last = stale = 0
        step = 1
        while True:
            pad = 20 + step*len(motif)
            start, end = max(0,lo-pad), min(length,hi+pad)
            step += 2
            if end - start > MOTIF["max_tr_bp"]:
                return None
            seq = fa.fetch(chrom,start,end).upper()
            core = core_lo-start,core_hi-start
            if reverse:
                seq = str(Seq(seq).reverse_complement())
                core = end-core_hi,end-core_lo
            runs = []
            expand_motif(defaultdict(list),motif,seq,(0,len(seq)),MOTIF['max_edit_ratio'],runs)
            hit = cal_cn1(runs,len(motif),MOTIF['gap_tolerance'],core) if runs else None
            if not hit or hit[0] <= last:
                # After a valid match, allow three rounds without a new maximum.
                stale += 1
                if not last or stale == 3:
                    break
                continue
            stale = 0
            last, a, b, _ = hit
            x,y = (end-b-1,end-a) if reverse else (start+a,start+b+1)
            if best is None or last > best[0]:
                best = last,x+1,y,motif
    return best or (0, lo+1, hi, motif)


from contextlib import ExitStack
import csv
with ExitStack() as stack:
    handles = {}
    writer = csv.writer(stack.enter_context(open(args.o,'w',newline='')),delimiter='\t')
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from anchor_union_region import ANCHOR_FIELDS
    writer.writerow((*range(7), *ANCHOR_FIELDS, "status"))
    for uid, paths in results.items():
        for path, windows in paths.items():
            name,hap,contig,base,_ = path.split('@')
            sample = cor_dict[name+'_'+hap]
            chrom = '#'.join((name,hap,contig))
            if sample not in handles:
                handles[sample] = stack.enter_context(pysam.FastaFile(args.fapath+sample+".fa"))
            for _,lo,hi,_,_,a,b,info in windows:
                for motif in motifdic[uid]:
                    hit = recount(handles[sample],chrom,int(base)+lo,int(base)+hi,
                                  int(base)+a,int(base)+b,motif)
                    if hit:
                        cn,x,y,m = hit
                        status = "called" if cn else "confirmed_absent"
                        writer.writerow((uid,cn,sample,chrom,x,y,m,*info,status))
                    else:
                        writer.writerow((uid,".",sample,chrom,".",".",motif,*info,"invalid_window"))
