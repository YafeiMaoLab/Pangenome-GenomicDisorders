from pathlib import Path
import sys

PAR, MEM, MODEL = config["parallel"], config["memory"], config["model"]
ROOT = Path(config["pipeline_source"])
L = config["native_ref"]
OUT = L["output"]
CHROMS = config["candidates"]["chromosomes"]
PYTHON = sys.executable
COUNTING_DIR = str(ROOT / "repeat_counting") + "/"

rule all:
    input:
        expand(OUT + "/calls/{chrom}", chrom=CHROMS), expand(OUT + "/candidates/{chrom}", chrom=CHROMS),
        expand(OUT + "/.complete/ref.{chrom}.ok", chrom=CHROMS),
        expand(OUT + "/.complete/candidates.{chrom}.ok", chrom=CHROMS)

rule ref_native:
    input:
        graph=L.get("shared_index") or OUT + "/index",
        seeds=lambda w: L["seeds"].format(chrom=w.chrom),
        locate=str(ROOT / "repeat_counting/graph_VNTRend_onlypkl.py"),
        counter=str(ROOT / "repeat_counting/ref_extend.py"),
        locator=str(ROOT / "anchor_union_region.py"), motif_counter=str(ROOT / "repeat_counting/vntr_fun.py")
    output: calls=directory(OUT + "/calls/{chrom}"), done=touch(OUT + "/.complete/ref.{chrom}.ok")
    threads: PAR["ref_threads"]
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    params: model=MODEL
    shell:
        """
        export PANVNTR_MOTIF={params.model:q}
        graph=$(realpath {input.graph:q})
        mkdir -p {output.calls:q}
        cp {input.seeds:q} {output.calls:q}/can.VNTR.pos
        cd {output.calls:q}
        if [ ! -s can.VNTR.pos ]; then exit 0; fi
        PANVNTR_REF_THREADS={threads} OPENBLAS_NUM_THREADS=1 {PYTHON:q} {input.locate:q} --script {COUNTING_DIR:q} --w "$graph/" --CHR {wildcards.chrom:q}
        {PYTHON:q} -c 'import pickle, glob; [print(p) for p in sorted(glob.glob("*pos.pkl")) if pickle.load(open(p, "rb"))]' > nonempty_shards.list
        while IFS= read -r shard; do
            [ -n "$shard" ] || continue
            OPENBLAS_NUM_THREADS=1 {PYTHON:q} {input.counter:q} --i "$shard" --o "${{shard%.pkl}}.csv" --script {COUNTING_DIR:q} --w "$graph/" --fapath "$graph/FA/"
        done < nonempty_shards.list
        """

rule candidates_native:
    input:
        graph=L.get("shared_index") or OUT + "/index",
        fasta=config["candidates"]["reference_fasta"],
        mask=config["candidates"]["reference_mask"],
        anchors=config["pairwise"]["anchors"],
        script=str(ROOT / "repeat_counting/graph_VNTR_other.py"),
        export=str(ROOT / "export_native_candidates.py")
    output:
        candidates=directory(OUT + "/candidates/{chrom}"),
        scan=directory(OUT + "/candidate_scan/{chrom}"),
        done=touch(OUT + "/.complete/candidates.{chrom}.ok")
    log: OUT + "/logs/candidates.{chrom}.log"
    params:
        model=MODEL,
        fasta_chrom=lambda w: L.get("reference_contigs", {}).get(w.chrom, w.chrom)
    threads: PAR["candidate_threads"]
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    shell:
        """
        export PANVNTR_MOTIF={params.model:q}
        graph=$(realpath {input.graph:q})
        fasta=$(realpath {input.fasta:q})
        mask=$(realpath {input.mask:q})
        mkdir -p {output.candidates:q} {output.scan:q} "$(dirname {log:q})"
        exec > {log:q} 2>&1
        set -x
        (
            cd {output.scan:q}
            awk 'BEGIN{{OFS="\t"}} FILENAME==ARGV[1] {{if ($1=="{wildcards.chrom}") {{s[++n]=$2; e[n]=$3}}; next}} {{for(i=1;i<=n;i++) if ($2-1<e[i] && $3>s[i]) {{print $4; break}}}}' "$mask" "$graph/spli_reg/{wildcards.chrom}.posCHM.txt" > sat.reg
            OPENBLAS_NUM_THREADS=1 {PYTHON:q} {input.script:q} --script {COUNTING_DIR:q} --w "$graph/" --r "$fasta" --CHR {wildcards.chrom:q} --CHRp {params.fasta_chrom:q} --p {threads}
        )
        {PYTHON:q} {input.export:q} --source {output.scan:q} --anchors {input.anchors:q} --output {output.candidates:q} --chrom {wildcards.chrom:q} --reference-mask {input.mask:q}
        """
