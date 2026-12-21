#!/usr/bin/env python3
import os
import sys
from bisect import bisect_left
from collections import defaultdict

IN_DIR="."
OUT_DIR="./large"
SDR=int(sys.argv[1])
MAX_ALIGNED_BRIDGE=100
MAX_QUERY_COVERAGE=0.5

os.makedirs(OUT_DIR,exist_ok=True)

def parse_input(path):
    data=defaultdict(list)
    order=0
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            x=line.rstrip().split()
            if len(x)<9:
                continue
            try:
                chrom=x[0]
                rs=int(float(x[1]))
                re=int(float(x[2]))
                contig=x[3]
                qs=int(float(x[4]))
                qe=int(float(x[5]))
                sample=x[6]
                node=x[7]
                strand=x[8]
            except:
                continue
            order+=1
            data[(sample,contig)].append({"chrom":chrom,"rs":min(rs,re),"re":max(rs,re),"contig":contig,"qs":min(qs,qe),"qe":max(qs,qe),"sample":sample,"node":node,"strand":strand,"order":order})
    return data

def get_ref_gap(a,b):
    return b["rs"]-a["re"],a["re"],b["rs"]

def get_forward_gap(a,b):
    return b["qs"]-a["qe"],a["qe"],b["qs"]

def get_reverse_gap(a,b):
    return a["qs"]-b["qe"],b["qe"],a["qs"]

def get_interval_gap(a,b):
    if a["qe"]<b["qs"]:
        return b["qs"]-a["qe"],a["qe"],b["qs"]
    if b["qe"]<a["qs"]:
        return a["qs"]-b["qe"],b["qe"],a["qs"]
    return 0,max(a["qs"],b["qs"]),min(a["qe"],b["qe"])

def same_reverse_path(a,b):
    return a["strand"]=="<" and b["strand"]=="<" and a["order"]>b["order"]

def same_forward_path(a,b):
    return a["strand"]==">" and b["strand"]==">" and a["order"]<b["order"]

def make_record(typ,a,b,rs,re,qs,qe,size,method):
    return {"type":typ,"chrom":a["chrom"],"rs":min(rs,re),"re":max(rs,re),"contig":a["contig"],"qs":None if qs is None else min(qs,qe),"qe":None if qs is None else max(qs,qe),"sample":a["sample"],"size":int(size),"left_node":a["node"],"right_node":b["node"],"left_strand":a["strand"],"right_strand":b["strand"],"method":method}

def write_record(f,r,coverage=False):
    qs="." if r["qs"] is None else r["qs"]
    qe="." if r["qe"] is None else r["qe"]
    line=f"{r['type']}\t{r['chrom']}\t{r['rs']}\t{r['re']}\t{r['contig']}\t{qs}\t{qe}\t{r['sample']}\t{r['size']}\t{r['left_node']}\t{r['right_node']}\t{r['left_strand']}\t{r['right_strand']}\t{r['method']}"
    if coverage:
        line+=f"\t{r.get('query_covered_bp',0)}\t{r.get('query_coverage',0):.6f}"
    f.write(line+"\n")

def write_ref_record(f,a,b,rs,re,typ,method):
    f.write(f"{a['chrom']}\t{min(rs,re)}\t{max(rs,re)}\t{a['contig']}\t{a['sample']}\t{a['node']}\t{b['node']}\t{a['strand']}\t{b['strand']}\t{typ}\t{method}\n")

def build_index(intervals):
    intervals=sorted((s,e) for s,e in intervals if e>s)
    merged=[]
    for s,e in intervals:
        if not merged or s>merged[-1][1]:
            merged.append([s,e])
        else:
            merged[-1][1]=max(merged[-1][1],e)
    starts=[x[0] for x in merged]
    return merged,starts

def build_ref_index(anchors):
    return build_index([(x["rs"],x["re"]) for x in anchors])

def build_query_index(anchors):
    return build_index([(x["qs"],x["qe"]) for x in anchors])

def interval_coverage(index,start,end):
    if end<=start:
        return 0
    intervals,starts=index
    if not intervals:
        return 0
    i=max(0,bisect_left(starts,start)-1)
    total=0
    while i<len(intervals):
        s,e=intervals[i]
        if s>=end:
            break
        if e>start:
            total+=max(0,min(e,end)-max(s,start))
        i+=1
    return total

def merge_methods(a,b):
    methods=[]
    for x in (a+"+"+b).split("+"):
        if x not in methods:
            methods.append(x)
    return "+".join(methods)

def merge_two(a,b):
    q=[x for x in [a["qs"],a["qe"],b["qs"],b["qe"]] if x is not None]
    return {"type":"SDR","chrom":a["chrom"],"rs":min(a["rs"],b["rs"]),"re":max(a["re"],b["re"]),"contig":a["contig"],"qs":min(q) if q else None,"qe":max(q) if q else None,"sample":a["sample"],"size":0,"left_node":a["left_node"],"right_node":b["right_node"],"left_strand":a["left_strand"],"right_strand":b["right_strand"],"method":merge_methods(a["method"],b["method"])}

def update_size(r):
    ref_len=max(0,r["re"]-r["rs"])
    query_len=0 if r["qs"] is None else max(0,r["qe"]-r["qs"])
    r["size"]=max(ref_len,query_len)
    return r

def merge_sdrs(records,anchors):
    sdrs=[r for r in records if r["type"]=="SDR"]
    others=[r for r in records if r["type"]!="SDR"]
    if not sdrs:
        return others
    sdrs.sort(key=lambda x:(x["rs"],x["re"]))
    ref_index=build_ref_index(anchors)
    result=[]
    current=sdrs[0]
    for nxt in sdrs[1:]:
        bridge_start=current["re"]
        bridge_end=nxt["rs"]
        if bridge_end<=bridge_start:
            result.append(update_size(current))
            current=nxt
            continue
        aligned_bp=interval_coverage(ref_index,bridge_start,bridge_end)
        if aligned_bp<MAX_ALIGNED_BRIDGE:
            current=merge_two(current,nxt)
        else:
            result.append(update_size(current))
            current=nxt
    result.append(update_size(current))
    result.extend(others)
    result.sort(key=lambda x:(x["rs"],x["re"],x["type"]))
    return result

def refine_query_coverage(records,anchors):
    query_index=build_query_index(anchors)
    result=[]
    filtered=0
    for r in records:
        if r["type"]!="SDR" or r["qs"] is None or r["qe"] is None:
            result.append(r)
            continue
        qlen=r["qe"]-r["qs"]
        if qlen<=0:
            r["query_covered_bp"]=0
            r["query_coverage"]=0
            result.append(r)
            continue
        covered=interval_coverage(query_index,r["qs"],r["qe"])
        cov=covered/qlen
        r["query_covered_bp"]=covered
        r["query_coverage"]=cov
        if cov>MAX_QUERY_COVERAGE:
            filtered+=1
            continue
        result.append(r)
    return result,filtered

def detect_group(anchors,ref_file):
    raw=[]
    sv=[]
    stats={"sdr":0,"sv":0,"ref_conflict":0,"query_conflict":0,"strand_switch":0,"switch_sdr":0,"topology_skip":0}
    blocks=sorted(anchors,key=lambda x:(x["rs"],x["re"],x["order"]))
    for i in range(len(blocks)-1):
        a=blocks[i]
        b=blocks[i+1]
        ref_gap,rs,re=get_ref_gap(a,b)
        if ref_gap<0:
            qgap,qs,qe=get_interval_gap(a,b)
            raw.append(make_record("NON_COLLINEAR",a,b,rs,re,qs,qe,abs(ref_gap),"REF_CONFLICT"))
            write_ref_record(ref_file,a,b,rs,re,"NON_COLLINEAR","REF_CONFLICT")
            stats["ref_conflict"]+=1
            continue
        if a["strand"]!=b["strand"]:
            stats["strand_switch"]+=1
            qgap,qs,qe=get_interval_gap(a,b)
            if ref_gap>SDR or qgap>SDR:
                raw.append(make_record("SDR",a,b,rs,re,qs,qe,max(ref_gap,qgap),"STRAND_SWITCH"))
                if ref_gap>SDR:
                    write_ref_record(ref_file,a,b,rs,re,"SDR","STRAND_SWITCH")
                stats["switch_sdr"]+=1
                stats["sdr"]+=1
            continue
        if a["strand"]==">":
            qgap,qs,qe=get_forward_gap(a,b)
            path_ok=same_forward_path(a,b)
        else:
            qgap,qs,qe=get_reverse_gap(a,b)
            path_ok=same_reverse_path(a,b)
        if not path_ok:
            interval_gap,iqs,iqe=get_interval_gap(a,b)
            if interval_gap<=SDR:
                stats["topology_skip"]+=1
                continue
        if qgap<0:
            raw.append(make_record("NON_COLLINEAR",a,b,rs,re,qs,qe,abs(qgap),"QUERY_CONFLICT"))
            if re>rs:
                write_ref_record(ref_file,a,b,rs,re,"NON_COLLINEAR","QUERY_CONFLICT")
            stats["query_conflict"]+=1
            continue
        diff=qgap-ref_gap
        if abs(diff)>SDR:
            typ="INS" if diff>0 else "DEL"
            sv.append(make_record(typ,a,b,rs,re,qs,qe,abs(diff),"SYNTENIC_GAP"))
            stats["sv"]+=1
        if ref_gap>SDR or qgap>SDR:
            raw.append(make_record("SDR",a,b,rs,re,qs,qe,max(ref_gap,qgap),"SYNTENIC_GAP"))
            if ref_gap>SDR:
                write_ref_record(ref_file,a,b,rs,re,"SDR","SYNTENIC_GAP")
            stats["sdr"]+=1
    return raw,sv,stats

header="SVTYPE\tCHR\tREF_START\tREF_END\tCONTIG\tQUERY_START\tQUERY_END\tSAMPLE\tSIZE\tLEFT_NODE\tRIGHT_NODE\tLEFT_STRAND\tRIGHT_STRAND\tMETHOD\n"

raw_path=os.path.join(OUT_DIR,"SDR.raw.tsv")
merged_path=os.path.join(OUT_DIR,"SDR.merged.tsv")
final_path=os.path.join(OUT_DIR,"SDR.tsv")
sv_path=os.path.join(OUT_DIR,"SV.tsv")
ref_path=os.path.join(OUT_DIR,"REF_UNALIGNED.bed")

raw_file=open(raw_path,"w")
merged_file=open(merged_path,"w")
final_file=open(final_path,"w")
sv_file=open(sv_path,"w")
ref_file=open(ref_path,"w")

raw_file.write(header)
merged_file.write(header)
final_file.write(header+"QUERY_COVERED_BP\tQUERY_COVERAGE\n")
sv_file.write(header)
ref_file.write("CHR\tSTART\tEND\tCONTIG\tSAMPLE\tLEFT_NODE\tRIGHT_NODE\tLEFT_STRAND\tRIGHT_STRAND\tTYPE\tMETHOD\n")

total_raw_sdr=0
total_merged_sdr=0
total_final_sdr=0
total_query_filtered=0
total_sv=0
total_ref_conflict=0
total_query_conflict=0
total_strand_switch=0
total_switch_sdr=0
total_topology_skip=0

for chrom in [f"chr{i}" for i in range(1,23)]:
    path=os.path.join(IN_DIR,f"{chrom}.bed")
    if not os.path.exists(path):
        print("Missing:",path)
        continue
    print("Processing:",chrom)
    data=parse_input(path)
    print("Groups:",len(data))
    for n,(key,anchors) in enumerate(data.items(),1):
        if len(anchors)<2:
            continue
        raw,sv,stats=detect_group(anchors,ref_file)
        merged=merge_sdrs(raw,anchors)
        final,n_filtered=refine_query_coverage(merged,anchors)
        for r in raw:
            write_record(raw_file,r)
        for r in merged:
            write_record(merged_file,r)
        for r in final:
            write_record(final_file,r,True)
        for r in sv:
            write_record(sv_file,r)
        total_raw_sdr+=sum(r["type"]=="SDR" for r in raw)
        total_merged_sdr+=sum(r["type"]=="SDR" for r in merged)
        total_final_sdr+=sum(r["type"]=="SDR" for r in final)
        total_query_filtered+=n_filtered
        total_sv+=stats["sv"]
        total_ref_conflict+=stats["ref_conflict"]
        total_query_conflict+=stats["query_conflict"]
        total_strand_switch+=stats["strand_switch"]
        total_switch_sdr+=stats["switch_sdr"]
        total_topology_skip+=stats["topology_skip"]
        if n%100==0:
            print(f"  {n}/{len(data)} groups")
    del data

raw_file.close()
merged_file.close()
final_file.close()
sv_file.close()
ref_file.close()

print()
print("Raw SDR:",total_raw_sdr)
print("After bridge merge:",total_merged_sdr)
print("Bridge merged:",total_raw_sdr-total_merged_sdr)
print("Query coverage filtered:",total_query_filtered)
print("Final SDR:",total_final_sdr)
print("STRAND_SWITCH:",total_strand_switch)
print("STRAND_SWITCH_SDR:",total_switch_sdr)
print("REF_CONFLICT:",total_ref_conflict)
print("QUERY_CONFLICT:",total_query_conflict)
print("Topology artifact skipped:",total_topology_skip)
print("SV:",total_sv)
print("SDR threshold:",SDR,"bp")
print("Aligned REF bridge threshold:",MAX_ALIGNED_BRIDGE,"bp")
print("Max QUERY coverage:",MAX_QUERY_COVERAGE)
print("Raw SDR:",raw_path)
print("Merged SDR:",merged_path)
print("Final refined SDR:",final_path)
print("SV:",sv_path)
print("Reference intervals:",ref_path)