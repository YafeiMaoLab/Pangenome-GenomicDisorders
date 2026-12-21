#!/usr/bin/env python3
import argparse
import os
import sys
import shutil
import subprocess
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

MIN_COV=0.80
MIN_IDENTITY=0.90
SHARED_DIST=500
MIN_RECIP_OVERLAP=0.5
N_SECONDARY=50

def read_dup(path):
    groups=defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            x=line.split()
            if x[0]=="dup_id":
                continue
            if len(x)<14:
                continue
            groups[x[0]].append({
                "dup_id":x[0],
                "copy_id":int(x[1]),
                "sample":x[2],
                "ref_chr":x[3],
                "ref_start":int(x[4]),
                "ref_end":int(x[5]),
                "ref_len":int(x[6]),
                "query_chr":x[7],
                "query_start":int(x[8]),
                "query_end":int(x[9]),
                "query_len":int(x[10]),
                "ref_node_n":int(x[11]),
                "query_node_n":int(x[12]),
                "node_ratio":float(x[13])
            })
    return groups

def filter_dup(groups, min_size):
    passed={}
    unresolved={}
    for dup_id,rows in groups.items():
        if rows[0]["ref_len"]<=min_size:
            continue
        contigs={x["query_chr"] for x in rows}
        if len(contigs)==1:
            passed[dup_id]=rows
        else:
            unresolved[dup_id]=rows
    return passed,unresolved

def read_map(path):
    mapping={}
    with open(path) as f:
        for line in f:
            x=line.split()
            if len(x)>=2:
                mapping[x[1]]=x[0]
    return mapping

def ensure_fai(fa):
    if not os.path.exists(fa+".fai"):
        subprocess.run(["samtools","faidx",fa],check=True)

def load_fai(path):
    lengths={}
    with open(path) as f:
        for line in f:
            x=line.rstrip().split("\t")
            lengths[x[0]]=int(x[1])
    return lengths

def resolve_contig(name,lengths):
    if name in lengths:
        return name
    candidates=[
        name.replace("_Mat_","-Mat_"),
        name.replace("_Pat_","-Pat_"),
        name.replace("-Mat_","_Mat_"),
        name.replace("-Pat_","_Pat_"),
        name.replace("_Mat_","-Mat-"),
        name.replace("_Pat_","-Pat-")
    ]
    for x in candidates:
        if x in lengths:
            return x
    return None

def extract_seq(fa,contig,start,end):
    if end<=start:
        return None
    region=f"{contig}:{start+1}-{end}"
    p=subprocess.run(["samtools","faidx",fa,region],capture_output=True,text=True)
    if p.returncode!=0:
        return None
    seq="".join(x.strip() for x in p.stdout.splitlines() if not x.startswith(">"))
    return seq if seq else None

def write_copy_fasta(groups,fa,outfa):
    ensure_fai(fa)
    lengths=load_fai(fa+".fai")
    written=set()
    with open(outfa,"w") as out:
        for dup_id,rows in groups.items():
            for row in rows:
                contig=resolve_contig(row["query_chr"],lengths)
                if contig is None:
                    continue
                start=max(0,row["query_start"])
                end=min(row["query_end"],lengths[contig])
                seq=extract_seq(fa,contig,start,end)
                if not seq:
                    continue
                name=f"{dup_id}|{row['copy_id']}"
                out.write(f">{name}\n{seq}\n")
                written.add(name)
    return written

def run_minimap(ref,query,paf):
    cmd=[
        "minimap2",
        "-x","asm20",
        "-t","1",
        "--secondary=yes",
        "-N",str(N_SECONDARY),
        ref,
        query
    ]
    with open(paf,"w") as out:
        subprocess.run(cmd,stdout=out,check=True)

def parse_paf(path):
    hits=defaultdict(list)
    with open(path) as f:
        for line in f:
            x=line.split()
            if len(x)<12:
                continue
            qname=x[0]
            qlen=int(x[1])
            qs=int(x[2])
            qe=int(x[3])
            strand=x[4]
            chrom=x[5]
            ts=int(x[7])
            te=int(x[8])
            matches=int(x[9])
            aln_len=int(x[10])
            mapq=int(x[11])
            cov=(qe-qs)/qlen if qlen else 0
            identity=matches/aln_len if aln_len else 0
            tp="."
            for tag in x[12:]:
                if tag.startswith("tp:A:"):
                    tp=tag[5:]
            hits[qname].append({
                "qname":qname,
                "qlen":qlen,
                "qs":qs,
                "qe":qe,
                "strand":strand,
                "chrom":chrom,
                "start":ts,
                "end":te,
                "matches":matches,
                "aln_len":aln_len,
                "mapq":mapq,
                "coverage":cov,
                "identity":identity,
                "tp":tp
            })
    return hits

def valid_hit(hit):
    return hit["coverage"]>=MIN_COV and hit["identity"]>=MIN_IDENTITY

def interval_distance(a_start,a_end,b_start,b_end):
    if a_end<b_start:
        return b_start-a_end
    if b_end<a_start:
        return a_start-b_end
    return 0

def hits_same_locus(a,b):
    if a["chrom"]!=b["chrom"]:
        return False
    if abs(a["start"]-b["start"])>SHARED_DIST:
        return False
    if abs(a["end"]-b["end"])>SHARED_DIST:
        return False
    return True

def cluster_hits(all_hits):
    clusters=[]
    for hit in sorted(all_hits,key=lambda x:(x["chrom"],x["start"],x["end"])):
        placed=False
        for cluster in clusters:
            if hits_same_locus(cluster[0],hit):
                cluster.append(hit)
                placed=True
                break
        if not placed:
            clusters.append([hit])
    return clusters

def find_shared_loci(dup_id,rows,hits,min_copies):
    copy_names=[f"{dup_id}|{x['copy_id']}" for x in rows]
    valid_by_copy={}
    for name in copy_names:
        valid_by_copy[name]=[h for h in hits.get(name,[]) if valid_hit(h)]
    all_hits=[]
    for name in copy_names:
        all_hits.extend(valid_by_copy[name])
    clusters=cluster_hits(all_hits)
    shared=[]
    for cluster in clusters:
        support={h["qname"] for h in cluster}
        if len(support)<min_copies:
            continue
        selected={}
        for h in cluster:
            old=selected.get(h["qname"])
            if old is None or (h["coverage"],h["identity"],h["aln_len"])>(old["coverage"],old["identity"],old["aln_len"]):
                selected[h["qname"]]=h
        if len(selected)<min_copies:
            continue
        hs=list(selected.values())
        shared.append({
            "chrom":hs[0]["chrom"],
            "start":min(h["start"] for h in hs),
            "end":max(h["end"] for h in hs),
            "copy_hits":selected,
            "min_identity":min(h["identity"] for h in hs),
            "min_coverage":min(h["coverage"] for h in hs)
        })
    return shared

def choose_shared_locus(row,shared):
    candidates=[]
    for locus in shared:
        if locus["chrom"]!=row["ref_chr"]:
            continue
        d=interval_distance(row["ref_start"],row["ref_end"],locus["start"],locus["end"])
        candidates.append((d,-locus["min_identity"],-locus["min_coverage"],locus))
    if not candidates:
        return None
    candidates.sort(key=lambda x:(x[0],x[1],x[2]))
    return candidates[0][-1]

def write_hits(path,groups,hits,selected_loci,min_copies):
    with open(path,"w") as out:
        out.write("dup_id\tcopy_id\tqname\tref_chr\tref_start\tref_end\tstrand\tidentity\tcoverage\tmapq\ttp\tvalid\tshared\tselected\n")
        for dup_id,rows in groups.items():
            shared=find_shared_loci(dup_id,rows,hits,min_copies)
            selected=selected_loci.get(dup_id)
            for row in rows:
                qname=f"{dup_id}|{row['copy_id']}"
                for h in hits.get(qname,[]):
                    is_shared=0
                    is_selected=0
                    for locus in shared:
                        if any(sh is h for sh in locus["copy_hits"].values()):
                            is_shared=1
                    if selected is not None and any(sh is h for sh in selected["copy_hits"].values()):
                        is_selected=1
                    out.write(f"{dup_id}\t{row['copy_id']}\t{qname}\t{h['chrom']}\t{h['start']}\t{h['end']}\t{h['strand']}\t{h['identity']:.6f}\t{h['coverage']:.6f}\t{h['mapq']}\t{h['tp']}\t{int(valid_hit(h))}\t{is_shared}\t{is_selected}\n")

def discover_copies(groups, fa, ref, sample_dir):
    import pysam
    import tempfile
    discovered = {}
    failed = {}
    with pysam.FastaFile(fa) as assembly, pysam.FastaFile(ref) as reference, \
            tempfile.TemporaryDirectory(dir=sample_dir) as temp, \
            open(os.path.join(sample_dir, "local_hits.tsv"), "w") as audit:
        audit.write("dup_id\tcontig\tstart\tend\tstrand\tref_coverage\tidentity\tselected\n")
        lengths = dict(zip(assembly.references, assembly.lengths))
        target = os.path.join(temp, "regions.fa")
        probe = os.path.join(temp, "reference.fa")
        for dup_id, rows in groups.items():
            first = rows[0]
            contig = resolve_contig(first["query_chr"], lengths)
            if not contig:
                failed[dup_id] = "SEQ_EXTRACT_FAIL"
                continue
            seq = reference.fetch(first["ref_chr"], first["ref_start"], first["ref_end"])
            if not seq or len(seq) != first["ref_end"] - first["ref_start"]:
                raise ValueError(f"Invalid DUP reference interval: {dup_id}")
            with open(probe, "w") as dest:
                dest.write(">probe\n" + seq + "\n")
            with open(target, "w") as dest:
                for i, row in enumerate(rows):
                    a,b = row["query_start"],row["query_end"]
                    if not 0 <= a < b <= lengths[contig]:
                        raise ValueError(f"Invalid DUP query interval: {dup_id}")
                    dest.write(f">{i}\n{assembly.fetch(contig,a,b)}\n")
            result = subprocess.run(["minimap2","-x","asm20","-t","1","-c","-P",
                                     target,probe], capture_output=True, text=True)
            if result.returncode:
                raise RuntimeError(f"{dup_id}: {result.stderr}")
            candidates = []
            for line in result.stdout.splitlines():
                f = line.split("\t")
                row = rows[int(f[5])]
                start = row["query_start"] + int(f[7])
                end = row["query_start"] + int(f[8])
                coverage = (int(f[3])-int(f[2])) / len(seq)
                identity = int(f[9]) / max(1,int(f[10]))
                candidates.append((end, start, coverage, identity, f[4]))
            copies = []
            last_end = -1
            for end,start,cov,ident,strand in sorted(candidates,key=lambda x:(x[0],-x[2],-x[3],x[1])):
                keep = start >= last_end and end > start and cov >= MIN_COV and ident >= MIN_IDENTITY
                audit.write(f"{dup_id}\t{contig}\t{start}\t{end}\t{strand}\t{cov:.6f}\t{ident:.6f}\t{int(keep)}\n")
                if keep:
                    copies.append(dict(first,copy_id=len(copies)+1,query_chr=contig,
                                       query_start=start,query_end=end,query_len=end-start))
                    last_end = end
            if copies:
                discovered[dup_id] = copies
            else:
                failed[dup_id] = "NO_LOCAL_HIT"
    return discovered, failed


def realign_sample(args):
    sample,coarse,fa,ref,tmpdir,min_copies=args
    sample_dir=os.path.join(tmpdir,sample)
    os.makedirs(sample_dir,exist_ok=True)
    query_fa=os.path.join(sample_dir,"copies.fa")
    paf=os.path.join(sample_dir,"copies.paf")
    refined_file=os.path.join(sample_dir,"refined.tsv")
    hits_file=os.path.join(sample_dir,"refined_hits.tsv")
    groups,failed=discover_copies(coarse,fa,ref,sample_dir)
    written=write_copy_fasta(groups,fa,query_fa)
    refined={}
    if written:
        run_minimap(ref,query_fa,paf)
        hits=parse_paf(paf)
    else:
        hits={}
    selected_loci={}
    for dup_id,rows in groups.items():
        expected={f"{dup_id}|{x['copy_id']}" for x in rows}
        if not expected.issubset(written):
            failed[dup_id]="SEQ_EXTRACT_FAIL"
            continue
        if len(rows) < min_copies:
            failed[dup_id]="TOO_FEW_COPIES"
            continue
        shared=find_shared_loci(dup_id,rows,hits,min_copies)
        if not shared:
            failed[dup_id]="REALIGN_FAIL"
            continue
        locus=choose_shared_locus(rows[0],shared)
        if locus is None:
            failed[dup_id]="NO_REF_LOCUS"
            continue
        rows = [row for row in rows if f"{dup_id}|{row['copy_id']}" in locus["copy_hits"]]
        selected_loci[dup_id]=locus
        refined[dup_id]={
            "dup_id":dup_id,
            "sample":sample,
            "ref_chr":rows[0]["ref_chr"],
            "ref_start":rows[0]["ref_start"],
            "ref_end":rows[0]["ref_end"],
            "ref_len":rows[0]["ref_len"],
            "shared_chr":locus["chrom"],
            "shared_start":locus["start"],
            "shared_end":locus["end"],
            "n_shared_loci":len(shared),
            "n_copy":len(rows),
            "min_identity":locus["min_identity"],
            "min_coverage":locus["min_coverage"],
            "rows":rows
        }
    write_hits(hits_file,groups,hits,selected_loci,min_copies)
    with open(refined_file,"w") as out:
        out.write("sample\tref_chr\tref_start\tref_end\tref_len\tshared_chr\tshared_start\tshared_end\tn_copy\tn_shared_loci\tmin_identity\tmin_coverage\tstatus\tdup_id\n")
        for dup_id,x in refined.items():
            out.write(f"{sample}\t{x['ref_chr']}\t{x['ref_start']}\t{x['ref_end']}\t{x['ref_len']}\t{x['shared_chr']}\t{x['shared_start']}\t{x['shared_end']}\t{x['n_copy']}\t{x['n_shared_loci']}\t{x['min_identity']:.6f}\t{x['min_coverage']:.6f}\tPASS\t{dup_id}\n")
        for dup_id,status in failed.items():
            x=coarse[dup_id][0]
            out.write(f"{sample}\t{x['ref_chr']}\t{x['ref_start']}\t{x['ref_end']}\t{x['ref_len']}\t.\t.\t.\t.\t0\t.\t.\t{status}\t{dup_id}\n")
    return sample,refined,failed

def reciprocal_overlap_coords(a_start,a_end,b_start,b_end):
    overlap=max(0,min(a_end,b_end)-max(a_start,b_start))
    len_a=a_end-a_start
    len_b=b_end-b_start
    if len_a<=0 or len_b<=0:
        return 0
    return min(overlap/len_a,overlap/len_b)

def event_match(a,b):
    if a["shared_chr"]!=b["shared_chr"]:
        return False
    return reciprocal_overlap_coords(
        a["shared_start"],a["shared_end"],
        b["shared_start"],b["shared_end"]
    )>=MIN_RECIP_OVERLAP

def merge_events(events):
    events=sorted(events,key=lambda x:(x["shared_chr"],x["shared_start"],x["shared_end"]))
    n=len(events)
    parent=list(range(n))
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]]
            x=parent[x]
        return x
    def union(a,b):
        a=find(a)
        b=find(b)
        if a!=b:
            parent[b]=a
    for i in range(n):
        for j in range(i+1,n):
            if events[j]["shared_chr"]!=events[i]["shared_chr"]:
                break
            if events[j]["shared_start"]>=events[i]["shared_end"]:
                break
            if event_match(events[i],events[j]):
                union(i,j)
    groups=defaultdict(list)
    for i,x in enumerate(events):
        groups[find(i)].append(x)
    clusters=[]
    for members in groups.values():
        start=min(x["shared_start"] for x in members)
        end=max(x["shared_end"] for x in members)
        rep=max(members,key=lambda x:x["shared_end"]-x["shared_start"])
        clusters.append({
            "rep":rep,
            "members":members,
            "chrom":rep["shared_chr"],
            "start":start,
            "end":end
        })
    clusters.sort(key=lambda x:(x["chrom"],x["start"],x["end"]))
    return clusters

def candidate_overlap_cluster(row,cluster):
    if row["ref_chr"]!=cluster["chrom"]:
        return False
    return reciprocal_overlap_coords(
        row["ref_start"],row["ref_end"],
        cluster["start"],cluster["end"]
    )>=MIN_RECIP_OVERLAP

def attach_uncertain(clusters,candidates):
    attached=defaultdict(list)
    unattached=[]
    for dup_id,rows,status in candidates:
        row=rows[0]
        best=None
        best_overlap=0
        for i,cluster in enumerate(clusters):
            if row["ref_chr"]!=cluster["chrom"]:
                continue
            ov=reciprocal_overlap_coords(
                row["ref_start"],row["ref_end"],
                cluster["start"],cluster["end"]
            )
            if ov>=MIN_RECIP_OVERLAP and ov>best_overlap:
                best=i
                best_overlap=ov
        if best is None:
            unattached.append((dup_id,rows,status))
        else:
            attached[best].append((dup_id,rows,status))
    return attached,unattached

def write_filtered(path,passed,unresolved):
    with open(path,"w") as out:
        out.write("dup_id\tcopy_id\tsample\tref_chr\tref_start\tref_end\tref_len\tquery_chr\tquery_start\tquery_end\tquery_len\tstatus\n")
        for dup_id,rows in passed.items():
            for x in rows:
                out.write(f"{dup_id}\t{x['copy_id']}\t{x['sample']}\t{x['ref_chr']}\t{x['ref_start']}\t{x['ref_end']}\t{x['ref_len']}\t{x['query_chr']}\t{x['query_start']}\t{x['query_end']}\t{x['query_len']}\tCANDIDATE\n")
        for dup_id,rows in unresolved.items():
            for x in rows:
                out.write(f"{dup_id}\t{x['copy_id']}\t{x['sample']}\t{x['ref_chr']}\t{x['ref_start']}\t{x['ref_end']}\t{x['ref_len']}\t{x['query_chr']}\t{x['query_start']}\t{x['query_end']}\t{x['query_len']}\tMULTI_CONTIG\n")

def write_all_refined(path,refined,failed,passed):
    with open(path,"w") as out:
        out.write("sample\tref_chr\tref_start\tref_end\tref_len\tshared_chr\tshared_start\tshared_end\tn_copy\tn_shared_loci\tmin_identity\tmin_coverage\tstatus\tdup_id\n")
        for sample,groups in refined.items():
            for dup_id,x in groups.items():
                out.write(f"{sample}\t{x['ref_chr']}\t{x['ref_start']}\t{x['ref_end']}\t{x['ref_len']}\t{x['shared_chr']}\t{x['shared_start']}\t{x['shared_end']}\t{x['n_copy']}\t{x['n_shared_loci']}\t{x['min_identity']:.6f}\t{x['min_coverage']:.6f}\tPASS\t{dup_id}\n")
        for sample,groups in failed.items():
            for dup_id,status in groups.items():
                x=passed[dup_id][0]
                out.write(f"{sample}\t{x['ref_chr']}\t{x['ref_start']}\t{x['ref_end']}\t{x['ref_len']}\t.\t.\t.\t.\t0\t.\t.\t{status}\t{dup_id}\n")

def write_final(prefix,clusters,attached,samples):
    matrix_file=prefix+".matrix.tsv"
    bed_file=prefix+".samples.bed"
    detail_file=prefix+".details.tsv"
    with open(matrix_file,"w") as matrix,open(bed_file,"w") as bed,open(detail_file,"w") as detail:
        matrix.write("#CHROM\tSTART\tEND\tID\tREF_LEN\tAC\tAN\tAF\t"+"\t".join(samples)+"\n")
        bed.write("sample\tquery_chr\tquery_start\tquery_end\tpan_dup_id\tcopy_id\tref_chr\tref_start\tref_end\n")
        detail.write("pan_dup_id\tsample\tGT\tNCOPY\tstatus\tref_chr\tref_start\tref_end\n")
        for i,cluster in enumerate(clusters):
            pan_id=f"PanDUP{i+1}"
            gt={s:"0" for s in samples}
            status={s:"ABSENT" for s in samples}
            member_by_sample=defaultdict(list)
            for x in cluster["members"]:
                member_by_sample[x["sample"]].append(x)
                gt[x["sample"]]="1"
                status[x["sample"]]="PASS"
            for dup_id,rows,st in attached.get(i,[]):
                sample=rows[0]["sample"]
                if gt[sample]!="1":
                    gt[sample]="."
                    status[sample]=st
            ac=sum(gt[s]=="1" for s in samples)
            an=sum(gt[s]!="." for s in samples)
            af=ac/an if an else 0
            ref_len=cluster["end"]-cluster["start"]
            matrix.write(f"{cluster['chrom']}\t{cluster['start']}\t{cluster['end']}\t{pan_id}\t{ref_len}\t{ac}\t{an}\t{af:.6f}\t"+"\t".join(gt[s] for s in samples)+"\n")
            for sample in samples:
                if gt[sample]=="1":
                    xs=member_by_sample[sample]
                    rows=[]
                    seen=set()
                    for x in xs:
                        for row in x["rows"]:
                            key=(row["query_chr"],row["query_start"],row["query_end"])
                            if key not in seen:
                                seen.add(key)
                                rows.append(row)
                    detail.write(f"{pan_id}\t{sample}\t1\t{len(rows)}\tPASS\t{cluster['chrom']}\t{cluster['start']}\t{cluster['end']}\n")
                    for copy_id,row in enumerate(sorted(rows,key=lambda x:(x["query_chr"],x["query_start"],x["query_end"])),1):
                        bed.write(f"{sample}\t{row['query_chr']}\t{row['query_start']}\t{row['query_end']}\t{pan_id}\t{copy_id}\t{cluster['chrom']}\t{cluster['start']}\t{cluster['end']}\n")
                elif gt[sample]==".":
                    detail.write(f"{pan_id}\t{sample}\t.\t.\t{status[sample]}\t{cluster['chrom']}\t{cluster['start']}\t{cluster['end']}\n")
                else:
                    detail.write(f"{pan_id}\t{sample}\t0\t0\tABSENT\t{cluster['chrom']}\t{cluster['start']}\t{cluster['end']}\n")

def main():
    parser = argparse.ArgumentParser()
    for name in ("table","fa_dir","mapping","reference","prefix"):
        parser.add_argument(name)
    for name in ("jobs","min_size","min_copies"):
        parser.add_argument(name,type=int)
    args = parser.parse_args()
    print(f"dup_min_coverage={MIN_COV} dup_min_identity={MIN_IDENTITY} "
          f"dup_shared_dist={SHARED_DIST} dup_min_recip_overlap={MIN_RECIP_OVERLAP}")
    input_file,fa_dir,map_file,ref = map(os.path.expanduser,
        (args.table,args.fa_dir,args.mapping,args.reference))
    prefix,n_jobs = args.prefix,args.jobs
    if shutil.which("samtools") is None:
        sys.exit("samtools not found")
    if shutil.which("minimap2") is None:
        sys.exit("minimap2 not found")
    ensure_fai(ref)
    groups=read_dup(input_file)
    min_size, min_copies = args.min_size, args.min_copies
    print(f"DUP thresholds: ref_len > {min_size}, copies >= {min_copies}")
    passed,unresolved=filter_dup(groups,min_size)
    print(f"Input DUP: {len(groups)}")
    print(f"Realign candidates: {len(passed)}")
    print(f"MULTI_CONTIG: {len(unresolved)}")
    write_filtered(prefix+".filtered.tsv",passed,unresolved)
    mapping=read_map(map_file)
    input_samples={rows[0]["sample"] for rows in groups.values()}
    samples=sorted(input_samples)
    by_sample=defaultdict(dict)
    for dup_id,rows in passed.items():
        by_sample[rows[0]["sample"]][dup_id]=rows
    tmpdir=prefix+".tmp"
    os.makedirs(tmpdir,exist_ok=True)
    jobs=[]
    prefailed=defaultdict(dict)
    for sample,dup_groups in by_sample.items():
        if sample not in mapping:
            print(f"WARNING no mapping: {sample}")
            for dup_id in dup_groups:
                prefailed[sample][dup_id]="NO_FASTA_MAP"
            continue
        fa=os.path.join(fa_dir,mapping[sample]+".fa")
        if not os.path.exists(fa):
            print(f"WARNING no FASTA: {fa}")
            for dup_id in dup_groups:
                prefailed[sample][dup_id]="NO_FASTA"
            continue
        jobs.append((sample,dup_groups,fa,ref,tmpdir,min_copies))
    refined={}
    failed=defaultdict(dict)
    for sample,x in prefailed.items():
        failed[sample].update(x)
    with ProcessPoolExecutor(max_workers=n_jobs) as pool:
        futures=[pool.submit(realign_sample,x) for x in jobs]
        for future in as_completed(futures):
            sample,result,fail=future.result()
            refined[sample]=result
            failed[sample].update(fail)
            print(f"DONE {sample}: PASS={len(result)} FAIL={len(fail)}")
    write_all_refined(prefix+".refined.tsv",refined,failed,passed)
    events=[]
    for sample,x in refined.items():
        events.extend(x.values())
    clusters=merge_events(events)
    uncertain=[]
    for dup_id,rows in unresolved.items():
        uncertain.append((dup_id,rows,"MULTI_CONTIG"))
    for sample,x in failed.items():
        for dup_id,st in x.items():
            uncertain.append((dup_id,passed[dup_id],st))
    attached,unattached=attach_uncertain(clusters,uncertain)
    write_final(prefix,clusters,attached,samples)
    with open(prefix+".unresolved.tsv","w") as out:
        out.write("dup_id\tsample\tref_chr\tref_start\tref_end\tref_len\tstatus\n")
        for dup_id,rows,status in unattached:
            x=rows[0]
            out.write(f"{dup_id}\t{x['sample']}\t{x['ref_chr']}\t{x['ref_start']}\t{x['ref_end']}\t{x['ref_len']}\t{status}\n")
    print(f"Validated sample DUP: {len(events)}")
    print(f"PanDUP after reciprocal-overlap merge: {len(clusters)}")
    print(f"Unattached uncertain candidates: {len(unattached)}")

if __name__=="__main__":
    main()