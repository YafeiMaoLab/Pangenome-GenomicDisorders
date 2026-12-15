rule prepare_inputs:
    input:
        data=input_files(CFG),
        window_script=str(SCRIPTS / "generate_windows.py")
    output:
        manifest=PREPARED,
        samples=STAGED["samples"], names=STAGED["names"], windows=STAGED["windows"],
        candidates=STAGED["candidates"], centromeres=STAGED["centromeres"],
        regions=STAGED["regions"], wpaths=STAGED["wpaths"],
        nodes=STAGED["nodes"], vcfs=STAGED["vcfs"]
    params:
        configuration=lambda wc: json.dumps({k:v for k,v in CFG.items() if k not in ("threads","execution","package")},sort_keys=True)
    run:
        prepare(CFG)

rule prepare_graph:
    input:
        source=CFG["inputs"].get("graph_gfab") or CFG["inputs"]["graph_gfa"],
        validated=[RAW_SPEC] if CFG["input_mode"]=="raw" else []
    output:
        GFAB_FILE
    run:
        import subprocess
        Path(output[0]).parent.mkdir(parents=True,exist_ok=True)
        if CFG["inputs"].get("graph_gfab"):
            link(input.source,output[0])
        else:
            subprocess.run([GFABASE_BIN,"load","-o",output[0],input.source],check=True)

rule split_chrom2_bub:
    input:
        windows=STAGED["windows"]
    output:
        BUB_DIR + "/{chr}/{chr}_cor_window.bed"
    params:
        graph_chr=lambda wc: REF_PANSN + "#" + wc.chr
    shell:
        r"""
        mkdir -p $(dirname {output:q})
        awk -v chrom={params.graph_chr:q} '$1==chrom' {input.windows:q} > {output:q}
        test -s {output:q}
        """

rule gene_seq_bub:
    input:
        windows=rules.split_chrom2_bub.output,
        graph=GFAB_FILE,
        script=BUB_SCRIPT + "/para.sh"
    output:
        BUB_DIR + "/{chr}/WGS_bubble_APG.txt"
    params:
        work=lambda wc: str(Path(BUB_DIR)/wc.chr)
    shell:
        r"""
        cd {params.work:q}
        bash {input.script:q} {input.windows:q} {input.graph:q} {REF_PANSN:q}
        test -f {output:q}
        """
