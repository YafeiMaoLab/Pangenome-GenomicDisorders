"""Run shared preprocessing and expose its outputs in the SD work directory."""
from combine_regional_graphs import combine_graphs
from bubble_preprocess import write_windows

SHARED = C["shared_preprocess"]
REGIONS = SHARED["chromosomes"]
SHARED_CHROMS = list(REGIONS)
SHARED_ROOT = Path(SHARED["workflow"]).resolve().parent
SHARED_RAW = Path(OUT) / "regional_inputs"
SHARED_OUT = Path(OUT) / "shared_preprocess"
SHARED_PRE = SHARED_OUT / "preprocess/01_preproc"
SHARED_SD = Path(DISCOVERY["config"]["candi_dir"]).resolve() / "01_preproc"
SHARED_ANCHORS = Path(DISCOVERY["config"]["graph_anchor"]).resolve()
SHARED_READY = str(SHARED_SD / "shared.ready")
SHARED_PAIR_MANIFEST = str(SHARED_OUT / "pairwise/pairwise.complete.json")
BUBBLE_SIM_INPUTS = [SHARED_READY]
BUBBLE_FILES = [SHARED_READY]

rule combine_sd_regions:
    input:
        graphs=[r["gfa"] for r in REGIONS.values()],
        vcfs=[r["vcf"] for r in REGIONS.values()],
        regions=[r["bed"] for r in REGIONS.values()],
        samples=[r["samples"] for r in REGIONS.values()],
        code=SCRIPT + "/combine_regional_graphs.py"
    output:
        graph=str(SHARED_RAW/"graph.gfa"),
        vcf=str(SHARED_RAW/"variants.vcf.gz"),
        bed=str(SHARED_RAW/"targets.bed"),
        samples=str(SHARED_RAW/"samples.tsv"),
        chromosomes=str(SHARED_RAW/"chromosomes.tsv")
    params:
        chromosomes=SHARED_CHROMS
    run:
        from driver import discovery_environment
        samples = Path(input.samples[0]).read_bytes()
        if any(Path(p).read_bytes() != samples for p in input.samples[1:]):
            raise ValueError("Regional sample tables differ")
        Path(output.samples).write_bytes(samples)
        Path(output.bed).write_text("".join(Path(p).read_text().rstrip() + "\n" for p in input.regions))
        Path(output.chromosomes).write_text("chrom\tvcf_chrom\n" + "".join(
            f"{chrom}\t{chrom}\n" for chrom in params.chromosomes
        ))
        subprocess.run(["bcftools", "concat", "-Oz", "-o", output.vcf, *input.vcfs],
                       env=discovery_environment(C), check=True)
        combine_graphs(input.graphs, output.graph)

rule shared_sd_preprocess:
    input:
        graph=rules.combine_sd_regions.output.graph,
        vcf=rules.combine_sd_regions.output.vcf,
        bed=rules.combine_sd_regions.output.bed,
        samples=rules.combine_sd_regions.output.samples,
        chromosomes=rules.combine_sd_regions.output.chromosomes,
        workflow=str(SHARED_ROOT / "Snakefile"),
        code=[str(p) for folder in ("scripts", "rules", "vendor")
              for p in (SHARED_ROOT / folder).rglob("*") if p.is_file() and p.suffix in (".py", ".smk")]
    output: ready=SHARED_READY, pairs=SHARED_PAIR_MANIFEST
    threads: workflow.cores
    log: OUT + "/logs/shared_preprocess.log"
    run:
        from driver import discovery_environment
        work = SHARED_OUT / "snakemake_work"
        work.mkdir(parents=True, exist_ok=True)
        config_path = work / "inputs.json"
        config_path.write_text(json.dumps(dict(
            input_mode="raw", dataset=C["cohort"], output_dir=str(SHARED_OUT),
            reference=SHARED["reference"],
            inputs=dict(graph_gfa=input.graph, vcf=input.vcf, samples=input.samples,
                        chromosomes=input.chromosomes, regions_bed=input.bed),
            execution=dict(python=PY),
        )))
        with open(log[0], "w") as stream:
            subprocess.run([SNK, "-s", input.workflow, "sd_inputs", "--configfile", str(config_path),
                            "--cores", str(threads), "--rerun-incomplete", *job_thread_args(C)],
                           cwd=work, env=discovery_environment(C), stdout=stream,
                           stderr=subprocess.STDOUT, check=True)
        links = {SHARED_SD/name: SHARED_PRE/name for name in
                 ("cor_name.bed", "Wpath", "seg_db", "spli_reg", "conti_path")}
        for chrom in SHARED_CHROMS:
            for name in ("geno.vcf", "reg.vcf", "reg.vcfcor", "headern"):
                relative = Path("spli_vcf") / chrom / name
                links[SHARED_SD / relative] = SHARED_PRE / relative
            for bed in (SHARED_OUT / "graph_anchor" / chrom).glob("*.bed"):
                target = SHARED_ANCHORS / bed.name
                if target in links:
                    raise ValueError(f"Anchor appears on multiple reference chromosomes: {bed.name}")
                links[target] = bed
        for target, source in links.items():
            if not source.exists():
                raise FileNotFoundError(source)
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.is_symlink() and target.resolve() == source.resolve():
                continue
            target.symlink_to(source, target_is_directory=source.is_dir())
        split = SHARED_SD / "spli_win"
        split.mkdir(exist_ok=True)
        window = SHARED_PRE / "cor_window.bed"
        write_windows({chrom: window for chrom in SHARED_CHROMS},
                      {chrom: split / f"{chrom}_cor_window.bed" for chrom in SHARED_CHROMS},
                      SHARED_SD / "cor_window.bed", split / "split.OK")
        Path(output.ready).touch()
