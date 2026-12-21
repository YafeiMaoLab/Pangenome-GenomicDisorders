from pathlib import Path
import csv

BASE = Path(workflow.basedir)
OUT = Path(config["output_dir"]).resolve()
CAND = Path(config["dup_candidates_dir"]).resolve()
FA = Path(config["assembly_fasta_dir"]).resolve()
with open(config["samples"]) as f:
    KEYS = {r["sample"]: r["genome"]+"_"+r["haplotype"]
            for r in csv.DictReader(f,delimiter="\t") if r["role"] != "reference"}
if not KEYS:
    raise ValueError("No non-reference samples in samples.tsv")
PYTHON = config.get("python","python3")
SAMTOOLS = config.get("samtools","samtools")
REPEATMASKER = config.get("repeatmasker","RepeatMasker")
SCRIPT = str(BASE / "te_dup.py")
DUP = str(OUT / "{sample}")

rule all:
    input:
        str(OUT / "dup.TE"),
        str(OUT / "dup.tem.al.END.add"),
        str(OUT / "dup.tem.al.END.in")

rule extract_dup_sequences:
    input:
        dup=str(CAND / "{sample}.all_dup_regions.tsv"),
        fasta=str(FA / "{sample}.fa"),
        fai=str(FA / "{sample}.fa.fai"),
        script=SCRIPT
    output: fasta=DUP+"/dup.fa", mapping=DUP+"/regions.tsv"
    params: key=lambda w: KEYS[w.sample]
    shell:
        "{PYTHON:q} {input.script:q} extract --candidates {input.dup:q} --fasta {input.fasta:q} "
        "--key {params.key:q} --mapping {output.mapping:q} --samtools {SAMTOOLS:q} --output {output.fasta:q}"

rule repeatmasker_dup:
    input: DUP+"/dup.fa"
    output: DUP+"/dup.fa.out"
    log: DUP+"/repeatmasker.log"
    params: outdir=lambda w: str(OUT/w.sample)
    threads: 4
    shell:
        """
        if [ -s {input:q} ]; then
          {REPEATMASKER:q} -e rmblast -species human -pa $(( ( {threads} + 3 ) / 4 )) -dir {params.outdir:q} {input:q} > {log:q} 2>&1
          if [ ! -f {output:q} ]; then
            if grep -qi 'no repetitive sequences' {log:q}; then touch {output:q}; else exit 1; fi
          fi
        else
          touch {output:q}
          echo 'No DUP candidates' > {log:q}
        fi
        """

rule dup_te_by_sample:
    input: rm=DUP+"/dup.fa.out", mapping=DUP+"/regions.tsv", script=SCRIPT
    output: DUP+"/dup.TE"
    shell:
        "{PYTHON:q} {input.script:q} convert --rm {input.rm:q} --mapping {input.mapping:q} --output {output:q}"

rule merge_dup_te:
    input: expand(DUP+"/dup.TE",sample=list(KEYS))
    output: str(OUT/"dup.TE")
    run:
        with open(output[0],"w") as dst:
            index = 0
            for path in input:
                with open(path) as src:
                    ids = {}
                    for line in src:
                        fields = line.rstrip("\n").split("\t")
                        if fields[9] not in ids:
                            index += 1
                            ids[fields[9]] = index
                        print(*fields[:9],ids[fields[9]],sep="\t",file=dst)

WPATH = Path(config["wpath_dir"]).resolve()
CHROMS = config["chromosomes"]

rule dup_masks_by_sample:
    input:
        regions=DUP+"/regions.tsv",
        walks=lambda w: [str(WPATH/w.sample/(KEYS[w.sample]+"_"+c+".W")) for c in CHROMS],
        script=str(BASE/"dup_masks.sh")
    output:
        add=DUP+"/dup.tem.al.END.add",
        parent=DUP+"/dup.tem.al.END.in"
    params: key=lambda w: KEYS[w.sample]
    shell:
        "bash {input.script:q} {params.key:q} {input.regions:q} {output.add:q} {output.parent:q} {input.walks:q}"

rule merge_dup_masks:
    input:
        add=expand(DUP+"/dup.tem.al.END.add",sample=list(KEYS)),
        parent=expand(DUP+"/dup.tem.al.END.in",sample=list(KEYS))
    output:
        add=str(OUT/"dup.tem.al.END.add"),
        parent=str(OUT/"dup.tem.al.END.in")
    shell:
        "LC_ALL=C sort -u {input.add:q} > {output.add:q}; "
        "LC_ALL=C sort -u {input.parent:q} > {output.parent:q}"
