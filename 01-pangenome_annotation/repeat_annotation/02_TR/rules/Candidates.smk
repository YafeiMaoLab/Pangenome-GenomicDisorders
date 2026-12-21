import sys
from pathlib import Path

PAR, MEM, MODEL = config["parallel"], config["memory"], config["model"]
ROOT = Path(config["pipeline_source"])
C = config["candidates"]
PYTHON = config.get("python", sys.executable)
OUT = C["output"]
CHROMS = C["chromosomes"]
if not CHROMS or "chrY" in CHROMS:
    raise ValueError("Provide chromosomes with chrY excluded")
COUNTING_DIR = str(ROOT / "repeat_counting")
TRF = C.get("trf", "trf")

rule all:
    input:
        expand(OUT + "/Other/{chrom}/reference.tsv", chrom=CHROMS),
        expand(OUT + "/INS/{chrom}/catalog", chrom=CHROMS),
        expand(OUT + "/INS/{chrom}/targets", chrom=CHROMS)

rule other_catalog:
    input:
        records=lambda w: C["other_records"].format(chrom=w.chrom),
        annotation=C["reference_annotation"],
        script=str(ROOT / "integrate.py")
    output:
        catalog=OUT + "/Other/{chrom}/catalog.tsv"
    params:
        model=MODEL,
        directory=lambda w: OUT + "/Other/" + w.chrom
    threads: PAR["motif_threads"]
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    shell:
        "export PANVNTR_MOTIF={params.model:q}; "
        "{PYTHON:q} {input.script:q} --input {input.records:q} --annotation {input.annotation:q} "
        "--chrom {wildcards.chrom:q} --outdir {params.directory:q} --workers {threads}"

rule other_reference_cn:
    input:
        catalog=rules.other_catalog.output.catalog,
        fasta=C["reference_fasta"],
        fai=C["reference_fasta"] + ".fai",
        script=str(ROOT / "recount_other_reference.py")
    output:
        OUT + "/Other/{chrom}/reference.tsv"
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    params: model=MODEL
    shell:
        "export PANVNTR_MOTIF={params.model:q}; "
        "{PYTHON:q} {input.script:q} --catalog {input.catalog:q} --fasta {input.fasta:q} --legacy {COUNTING_DIR:q} --output {output:q}"

rule ins_localize:
    input:
        records=lambda w: C["ins_records"].format(chrom=w.chrom),
        samples=C["samples"],
        script=str(ROOT / "locate_ins_motifs.py")
    output:
        OUT + "/INS/{chrom}/localized/localized_records.tsv"
    params:
        model=MODEL,
        directory=lambda w: OUT + "/INS/" + w.chrom + "/localized"
    threads: PAR["motif_threads"]
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    shell:
        "export PANVNTR_MOTIF={params.model:q}; "
        "{PYTHON:q} {input.script:q} --records {input.records:q} --samples {input.samples:q} "
        "--outdir {params.directory:q} --workers {threads} --trf {TRF:q}"

rule ins_filter:
    input:
        records=rules.ins_localize.output[0],
        reference=C["reference_mask"],
        masks=C["sample_masks"],
        provenance=lambda w: C["ins_prepared"].format(chrom=w.chrom),
        script=str(ROOT / "filter_ins_regions.py")
    output:
        OUT + "/INS/{chrom}/retained.tsv"
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    shell:
        "PANVNTR_REFERENCE_MASK={input.reference:q} PANVNTR_SAMPLE_MASKS={input.masks:q} "
        "{PYTHON:q} {input.script:q} --input {input.records:q} "
        "--prepared {input.provenance:q} --output {output:q}"

rule ins_catalog:
    input:
        records=rules.ins_filter.output[0],
        script=str(ROOT / "build_ins_node_catalog.py")
    output:
        directory(OUT + "/INS/{chrom}/catalog")
    params:
        model=MODEL,
        prefix=lambda w: f"INS::{w.chrom}"
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    shell:
        "export PANVNTR_MOTIF={params.model:q}; "
        "{PYTHON:q} {input.script:q} --records {input.records:q} --outdir {output:q} --id-prefix {params.prefix:q}"

rule ins_targets:
    input:
        catalog=rules.ins_catalog.output[0],
        samples=C["samples"],
        pairs=C["pair_root"],
        beds=C["bed_root"],
        script=str(ROOT / "prepare_ins_targets.py")
    output:
        directory(OUT + "/INS/{chrom}/targets")
    resources: tr_chrom=1, mem_mb=MEM["chrom_mb"]
    shell:
        "{PYTHON:q} {input.script:q} --catalog {input.catalog:q}/catalog.tsv --samples {input.samples:q} "
        "--pair-root {input.pairs:q} --bed-root {input.beds:q} --output {output:q}/all.tsv --partition-dir {output:q}/samples"
