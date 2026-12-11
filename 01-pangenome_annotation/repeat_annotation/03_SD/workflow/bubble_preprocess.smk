from bubble_preprocess import write_vcf, write_windows

BUBBLE = C["bubble_preprocess"]
BUBBLE_CHROMS = list(BUBBLE["chromosomes"])
PREPROC = str(Path(BUBBLE["workdir"]).resolve() / "01_preproc")
BUBBLE_CODE = SCRIPT + "/bubble_preprocess.py"
GENO = PREPROC + "/spli_vcf/{bubble_chr}/geno.vcf"
REG = PREPROC + "/spli_vcf/{bubble_chr}/reg.vcf"
COORDS = PREPROC + "/spli_vcf/{bubble_chr}/reg.vcfcor"
HEADER = PREPROC + "/spli_vcf/{bubble_chr}/headern"
SPLIT_WINDOWS = PREPROC + "/spli_win/{bubble_chr}_cor_window.bed"
WINDOWS_READY = PREPROC + "/spli_win/split.OK"
BUBBLE_FILES = expand([GENO, REG, COORDS, HEADER, SPLIT_WINDOWS], bubble_chr=BUBBLE_CHROMS)
BUBBLE_FILES += [WINDOWS_READY, PREPROC + "/cor_window.bed"]

rule bubble_genotypes:
    input:
        vcf=lambda w: BUBBLE["chromosomes"][w.bubble_chr]["vcf"],
        names=BUBBLE["cor_name"],
        code=BUBBLE_CODE
    output: geno=GENO, reg=REG, coordinates=COORDS, header=HEADER
    wildcard_constraints:
        bubble_chr="|".join(re.escape(chrom) for chrom in BUBBLE_CHROMS)
    run:
        write_vcf(input.vcf, wildcards.bubble_chr, input.names, output.geno,
                  output.reg, output.coordinates, output.header)

rule bubble_windows:
    input:
        windows=[BUBBLE["chromosomes"][chrom]["windows"] for chrom in BUBBLE_CHROMS],
        code=BUBBLE_CODE
    output:
        split=expand(SPLIT_WINDOWS, bubble_chr=BUBBLE_CHROMS),
        combined=PREPROC + "/cor_window.bed",
        ready=WINDOWS_READY
    run:
        write_windows(dict(zip(BUBBLE_CHROMS, input.windows)),
                      dict(zip(BUBBLE_CHROMS, output.split)), output.combined, output.ready)

if BUBBLE.get("graph_preproc"):
    GRAPH_PREPROC = Path(BUBBLE["graph_preproc"]).resolve()
    GRAPH_DIRS = ["Wpath", "seg_db", "spli_reg", "conti_path"]
    GRAPH_READY = PREPROC + "/bubble_graph.ready"
    BUBBLE_FILES.append(GRAPH_READY)

    rule bubble_graph_inputs:
        input:
            names=BUBBLE["cor_name"],
            db=str(GRAPH_PREPROC / "seg_db/data.mdb"),
            regions=expand(str(GRAPH_PREPROC / "spli_reg/{chr}.posCHM.txt"), chr=BUBBLE_CHROMS),
            split=str(GRAPH_PREPROC / "spli_reg/gene_reg_csv_split.OK"),
            directories=[str(GRAPH_PREPROC / name) for name in GRAPH_DIRS]
        output: touch(GRAPH_READY)
        run:
            links = {name: GRAPH_PREPROC / name for name in GRAPH_DIRS}
            links["cor_name.bed"] = Path(input.names).resolve()
            for name, source in links.items():
                destination = Path(PREPROC) / name
                if destination.is_symlink() and destination.resolve() == source.resolve():
                    continue
                destination.symlink_to(source, target_is_directory=source.is_dir())

BUBBLE_SIM_INPUTS = list(BUBBLE_FILES)

if BUBBLE.get("anchors"):
    ANCHORS = BUBBLE["anchors"]
    ANCHOR_ROOT = Path(ANCHORS.get("preproc", BUBBLE.get("graph_preproc", ""))).resolve()
    ANCHOR_OUTPUT = str(Path(ANCHORS["output"]).resolve())
    ANCHOR_MARKER = ANCHOR_OUTPUT + "/{anchor_chr}.sam_anchor.OK"
    ANCHOR_FILES = expand(ANCHOR_MARKER, anchor_chr=BUBBLE_CHROMS)
    BUBBLE_FILES += ANCHOR_FILES
    if DISCOVERY.get("enabled") and Path(DISCOVERY["config"]["graph_anchor"]).resolve() != Path(ANCHOR_OUTPUT):
        raise ValueError("discovery.config.graph_anchor must equal bubble_preprocess.anchors.output")

    def anchor_rows():
        return {
            fields[0]: fields
            for fields in (line.split("\t") for line in
                           (ANCHOR_ROOT / "cor_name.bed").read_text().splitlines() if line.strip())
        }

    def anchor_paths(w):
        rows = anchor_rows()
        return [
            str(ANCHOR_ROOT / "Wpath" / sample / (rows[sample][1] + "_" + w.anchor_chr + ".W"))
            for sample in SAMPLES
        ]

    if ANCHORS.get("existing"):
        def existing_anchor_beds(w):
            root = Path(ANCHORS["existing"]).resolve()
            files = []
            for path in anchor_paths(w):
                with open(path) as stream:
                    for line in stream:
                        _, individual, hap, contig, start, end, _ = line.split("\t", 6)
                        walk = "@".join([individual, hap, contig, start, end])
                        files.append(str(root / f"{individual}_{hap}_{walk}.bed"))
            return sorted(set(files))

        rule bubble_reuse_anchors:
            input:
                paths=anchor_paths,
                beds=existing_anchor_beds
            output: touch(ANCHOR_MARKER)
            wildcard_constraints:
                anchor_chr="|".join(re.escape(chrom) for chrom in BUBBLE_CHROMS)
            run:
                if not input.beds:
                    raise ValueError(f"No anchor BED files for {wildcards.anchor_chr}")
                for bed in map(Path, input.beds):
                    target = Path(ANCHOR_OUTPUT) / bed.name
                    if target.is_symlink() and target.resolve() == bed:
                        continue
                    target.symlink_to(bed)
    else:
        rule bubble_graph_anchors:
            input:
                script=ANCHORS["script"],
                names=str(ANCHOR_ROOT / "cor_name.bed"),
                paths=anchor_paths,
                ref=str(ANCHOR_ROOT / "spli_reg/{anchor_chr}.posCHM.txt"),
                db=str(ANCHOR_ROOT / "seg_db/data.mdb")
            output: touch(ANCHOR_MARKER)
            wildcard_constraints:
                anchor_chr="|".join(re.escape(chrom) for chrom in BUBBLE_CHROMS)
            params: samples=SAMPLES
            threads: min(workflow.cores, C.get("max_job_threads", workflow.cores))
            run:
                import tempfile
                with tempfile.TemporaryDirectory(dir=ANCHOR_OUTPUT) as work:
                    stage = Path(work) / "preproc"
                    stage.mkdir()
                    rows = anchor_rows()
                    (stage / "cor_name.bed").write_text(
                        "".join("\t".join(rows[sample]) + "\n" for sample in params.samples)
                    )
                    for name in ("Wpath", "spli_reg", "seg_db"):
                        (stage / name).symlink_to(ANCHOR_ROOT / name, target_is_directory=True)
                    subprocess.run(
                        [PY, str(Path(input.script).resolve()), "--w", str(stage) + "/",
                         "--CHR", wildcards.anchor_chr],
                        cwd=work, check=True
                    )
                    beds = list(Path(work).glob("*.bed"))
                    if not beds:
                        raise ValueError(f"No anchor BED files for {wildcards.anchor_chr}")
                    for bed in beds:
                        bed.replace(Path(ANCHOR_OUTPUT) / bed.name)

rule bubble_preprocess:
    input: BUBBLE_FILES
