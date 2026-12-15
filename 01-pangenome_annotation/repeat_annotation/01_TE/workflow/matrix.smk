from pathlib import Path

ROOT = Path(workflow.basedir).resolve().parent
OUT = Path(config["matrix_output_dir"]).resolve()
COHORT = config.get("cohort", "HPRC")
PYTHON = config.get("python", "python3")
WORKERS = int(config.get("matrix_workers", 4))
DEST = OUT / COHORT

rule all:
    input: str(DEST / "complete.json"), str(DEST / f"{COHORT}.all_TE.AF.tsv.gz")

rule build_matrices:
    input:
        spec=config["nonref_spec"],
        upstream=config["nonref_complete"],
        script=str(ROOT/"scripts/legacy_matrix.py")
    output:
        complete=str(DEST/"complete.json"),
        ref=str(DEST/f"{COHORT}.reference.matrix.tsv.gz"),
        nonref=str(DEST/f"{COHORT}.nonreference.matrix.tsv.gz"),
        merged=str(DEST/f"{COHORT}.all_TE.matrix.tsv.gz")
    threads: WORKERS
    shell:
        "{PYTHON:q} {input.script:q} --spec {input.spec:q} --cohorts {COHORT:q} --out-dir {OUT:q} --workers {threads}"

rule matrix_af:
    input: rules.build_matrices.output.merged
    output: str(DEST/f"{COHORT}.all_TE.AF.tsv.gz")
    shell:
        r"""
        gzip -dc {input:q} | awk -F '\t' 'BEGIN{{OFS="\t"}}
        NR==1{{n=NF; print "ID","N_present","N_called","AF"; next}}
        NF!=n{{exit 1}}
        {{p=0; c=0
          for(i=2;i<=NF;i++){{
            if($i=="1"){{p++;c++}}
            else if($i=="-1")c++
            else if($i!=".")exit 1
          }}
          print $1,p,c,c?p/c:"."
        }}' | gzip -c > {output:q}
        """
