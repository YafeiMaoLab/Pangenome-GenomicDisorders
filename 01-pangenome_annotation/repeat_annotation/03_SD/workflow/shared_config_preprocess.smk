"""Call graph_preparation from the SD workflow, then expose legacy input paths."""
from shared_preprocessing import run_shared, shared_products

SHARED_PLAN = C["shared_plan"]
SHARED_OUT = Path(SHARED_PLAN["output_dir"])
SHARED_PRE = SHARED_OUT / "preprocess/01_preproc"
SHARED_SD = Path(DISCOVERY.get("config", {}).get("candi_dir", OUT + "/sd_work")) / "01_preproc"
SHARED_ANCHORS = Path(DISCOVERY.get("config", {}).get("graph_anchor", OUT + "/sd_work/graph_anchor"))
SHARED_READY = str(Path(OUT) / "shared.ready")
SHARED_PAIR_MANIFEST = str(SHARED_OUT / "pairwise/pairwise.complete.json")
SHARED_SD_PRODUCTS = shared_products(SHARED_PLAN) + [SHARED_PAIR_MANIFEST]
BUBBLE_SIM_INPUTS = [SHARED_READY]
BUBBLE_FILES = [SHARED_READY]

rule shared_sd_config_preprocess:
    input:
        sources=C["shared_dependencies"],
        adapter=SCRIPT + "/shared_preprocessing.py"
    output:
        products=[] if C.get("shared_output_dir") else SHARED_SD_PRODUCTS,
        annotations=[DISCOVERY["config"][key] for key in C.get("compressed_annotations", {})],
        ready=SHARED_READY,
        samples=OUT + "/shared.samples.tsv"
    threads: workflow.cores
    log: OUT + "/logs/shared_preprocess.log"
    run:
        from driver import discovery_environment
        if C.get("shared_preprocess_config"):
            run_shared(C["shared_preprocess_config"], C["shared_workflow"], SHARED_OUT, "all",
                   threads, log[0], executable=SNK, env=discovery_environment(C),
                   extra_args=job_thread_args(C))
        if C.get("link_assemblies"):
            dest = Path(DISCOVERY["config"]["data_dir"]) / "FA"
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists() and not dest.is_symlink():
                dest.symlink_to(C["fasta_dir"], target_is_directory=True)
            if dest.resolve() != Path(C["fasta_dir"]).resolve():
                raise ValueError(f"Assembly directory conflicts with {dest}")
        import gzip, shutil
        for key, source in C.get("compressed_annotations", {}).items():
            with gzip.open(source, "rb") as src, open(DISCOVERY["config"][key], "wb") as dst:
                shutil.copyfileobj(src, dst)
        links = {SHARED_SD / name: SHARED_PRE / name for name in
                 ("cor_name.bed", "Wpath", "seg_db", "spli_reg", "conti_path")}
        for row in SHARED_PLAN["chromosomes"]:
            chrom = row["chrom"]
            for name in ("geno.vcf", "reg.vcf", "reg.vcfcor", "headern"):
                path = Path("spli_vcf") / chrom / name
                links[SHARED_SD / path] = SHARED_PRE / path
            for bed in (SHARED_OUT / "graph_anchor" / chrom).glob("*.bed"):
                target = SHARED_ANCHORS / bed.name
                if target in links:
                    raise ValueError("Anchor name repeated across chromosomes: " + bed.name)
                links[target] = bed
        for target, source in links.items():
            if not source.exists():
                raise FileNotFoundError(source)
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.is_symlink() and target.resolve() == source.resolve():
                continue
            if target.exists() or target.is_symlink():
                raise ValueError("Refusing to replace existing SD adapter input: " + str(target))
            target.symlink_to(source, target_is_directory=source.is_dir())
        Path(output.samples).parent.mkdir(parents=True, exist_ok=True)
        Path(output.samples).write_text("".join(
            f"{s['individual']}\t{s['sample']}\t{'reference' if s['role']=='reference' else '.'}\n"
            for s in SHARED_PLAN["samples"]))
        Path(output.ready).touch()
