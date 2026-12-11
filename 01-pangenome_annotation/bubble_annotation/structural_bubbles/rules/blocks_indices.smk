def branch_source(wc):
    return str(Path(BUB_DIR if wc.branch=="main" else REFINE_DIR)/wc.chr)

def branch_inputs(wc):
    root = branch_source(wc)
    return [root+"/4.process_dup.OK",root+"/STA.END",root+"/lar.STA"]

rule calculate_indices:
    input:
        source=branch_inputs,
        centromeres=cen_mask,
        runner=str(SCRIPTS/("run_chain250_last.py" if P["block_algorithm"]=="chain250" else "run_legacy_last.py")),
        block=str(SCRIPTS/"para_pa_n_sub_filter_refine_chain250.py") if P["block_algorithm"]=="chain250" else BUB_SCRIPT+"/para_pa_n_sub_filter_refine.py",
        summary=PROCESS_SCRIPT+"/06.sum_refine.py"
    output:
        done=OUT+"/blocks/{branch}/{chr}/done.OK",
        summary=OUT+"/blocks/{branch}/{chr}/summ.txt",
        regions=OUT+"/blocks/{branch}/{chr}/regions.tsv",
        manifest=OUT+"/blocks/{branch}/{chr}/manifest.json",
        issues=OUT+"/blocks/{branch}/{chr}/issues.tsv"
    params:
        source=branch_source,
        work=lambda wc: OUT+"/blocks/"+wc.branch+"/"+wc.chr,
        extra=("--span "+str(P["max_chain_span"])) if P["block_algorithm"]=="chain250" else "--summary-script "+shlex.quote(PROCESS_SCRIPT+"/06.sum_refine.py")
    log:
        OUT+"/logs/blocks/{branch}/{chr}.log"
    threads: CFG["threads"]["blocks"]
    shell:
        r"""
        mkdir -p $(dirname {log:q})
        {PYTHON_BIN:q} -u {input.runner:q} \
          --source {params.source:q} --work {params.work:q} \
          --script {input.block:q} --python {PYTHON_BIN:q} \
          --cen {input.centromeres:q} --chr {wildcards.chr:q} \
          --f {BLOCK_F} --s {BLOCK_SIZE} --threads {threads} \
          {params.extra} > {log:q} 2>&1
        """

INDEX_PLAN = dict(dataset=CFG["dataset"],denominator=CFG["index"]["sample_denominator"],
    centromeres=cen_mask,chromosomes=CHROMS,branches=BRANCHES,
    sources=[dict(round=P["block_algorithm"],branch=b,chrom=c,path=OUT+"/blocks/"+b+"/"+c,kind="chain") for b in BRANCHES for c in CHROMS])

rule write_index_plan:
    input:
        prepared=PREPARED
    output:
        OUT+"/indices/plan.json"
    params:
        plan=lambda wc: json.dumps(INDEX_PLAN,sort_keys=True)
    run:
        Path(output[0]).parent.mkdir(parents=True,exist_ok=True)
        Path(output[0]).write_text(params.plan+"\n")

rule merge_main_refine:
    input:
        plan=OUT+"/indices/plan.json",
        done=expand(OUT+"/blocks/{branch}/{chr}/done.OK",branch=BRANCHES,chr=CHROMS),
        summaries=expand(OUT+"/blocks/{branch}/{chr}/summ.txt",branch=BRANCHES,chr=CHROMS),
        regions=expand(OUT+"/blocks/{branch}/{chr}/regions.tsv",branch=BRANCHES,chr=CHROMS),
        centromeres=cen_mask,
        script=str(SCRIPTS/"collect_indices.py")
    output:
        complex=OUT+"/indices/"+CFG["dataset"]+".complex",
        indices=OUT+"/indices/indices.tsv",
        all_indices=OUT+"/indices/indices.all_rounds.tsv",
        branch_indices=[OUT+"/indices/indices."+b+".tsv" for b in BRANCHES],
        qualifying=OUT+"/indices/qualifying_windows.tsv",
        completion=OUT+"/indices/input_completion.tsv",
        pending=OUT+"/indices/pending_windows.tsv",
        report=OUT+"/indices/report.json"
    params:
        out=OUT+"/indices"
    shell:
        "{PYTHON_BIN:q} {input.script:q} --plan {input.plan:q} --output {params.out:q}"
