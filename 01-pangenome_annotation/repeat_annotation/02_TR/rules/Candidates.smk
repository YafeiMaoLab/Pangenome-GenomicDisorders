"""Integrate native REF/Other/INS evidence without changing pairwise semantics."""
import sys
from pathlib import Path

ROOT = Path(config["pipeline_source"])
C = config["candidates"]
PYTHON = config.get("python", sys.executable)
OUT = C["output"]
COHORT = C["cohort"]
CHROMS = C["chromosomes"]
if not CHROMS or "chrY" in CHROMS:
    raise ValueError("Provide chromosomes with chrY excluded")
LEGACY = str(ROOT / "legacy")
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
        directory=lambda w: OUT + "/Other/" + w.chrom
    threads: 4
    shell:
        "{PYTHON:q} {input.script:q} --input {input.records:q} --annotation {input.annotation:q} "
        "--chrom {wildcards.chrom:q} --cohort {COHORT:q} --outdir {params.directory:q} --workers {threads}"

rule other_reference_cn:
    input:
        catalog=rules.other_catalog.output.catalog,
        fasta=C["reference_fasta"],
        fai=C["reference_fasta"] + ".fai",
        script=str(ROOT / "recount_other_reference.py")
    output:
        OUT + "/Other/{chrom}/reference.tsv"
    shell:
        "{PYTHON:q} {input.script:q} --catalog {input.catalog:q} --fasta {input.fasta:q} --legacy {LEGACY:q} --output {output:q}"

rule ins_localize:
    input:
        records=lambda w: C["ins_records"].format(chrom=w.chrom),
        samples=C["samples"],
        script=str(ROOT / "locate_ins_motifs.py")
    output:
        OUT + "/INS/{chrom}/localized/localized_records.tsv"
    params:
        directory=lambda w: OUT + "/INS/" + w.chrom + "/localized"
    threads: 4
    shell:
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
    shell:
        "PANVNTR_REFERENCE_MASK={input.reference:q} PANVNTR_SAMPLE_MASKS={input.masks:q} "
        "{PYTHON:q} {input.script:q} --cohort {COHORT:q} --input {input.records:q} "
        "--prepared {input.provenance:q} --output {output:q}"

rule ins_catalog:
    input:
        records=rules.ins_filter.output[0],
        script=str(ROOT / "build_ins_node_catalog.py")
    output:
        directory(OUT + "/INS/{chrom}/catalog")
    params:
        prefix=lambda w: f"INS::{COHORT}::{w.chrom}"
    shell:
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
    shell:
        "{PYTHON:q} {input.script:q} --catalog {input.catalog:q}/catalog.tsv --samples {input.samples:q} "
        "--pair-root {input.pairs:q} --bed-root {input.beds:q} --output {output:q}/all.tsv --partition-dir {output:q}/samples"
