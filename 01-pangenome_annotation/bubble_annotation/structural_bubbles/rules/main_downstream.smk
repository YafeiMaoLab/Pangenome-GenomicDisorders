# Large branch starts from the same expanded GFA used by the small branch.
rule gene_com_spli:
    input:
        done=rules.refine_GFA_expand.output.done,
        grouped=rules.group_reg.output.done,
        refnode=PRE_DIR + "/spli_reg/{chr}.posCHM.txt",
        can=CAN_FILE,
        script=PROCESS_SCRIPT + "/split_large_regions.py"
    output:
        done=BUB_DIR + "/{chr}/spli_lar.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr),
        refprefix=REF_AT
    threads: STAGE3_THREADS
    shell:
        r"""
        cd {params.workdir:q}
        mkdir -p spli_out_PATH
        if [[ -s GFA/Sregional.node ]]; then
        test -s Sregional.node
        test -d PATH
        {PYTHON_BIN:q} {input.script:q} \
            --threads {threads} --refnode {input.refnode:q} \
            --n {params.refprefix:q} --c {wildcards.chr:q} \
            --l {input.can:q} --f {MAIN_SPLIT_F} --pathdir ./PATH/
        fi
        touch {output.done:q}
        """


rule gene_com_pathdoubef:
    input:
        done=rules.gene_com_spli.output.done,
        refnode=PRE_DIR + "/spli_reg/{chr}.posCHM.txt",
        can=CAN_FILE,
        cen=cen_mask,
        script=PROCESS_SCRIPT + "/extend_large_regions.py"
    output:
        sta=BUB_DIR + "/{chr}/lar.STA",
        done=BUB_DIR + "/{chr}/2.init_path_com.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr),
        refprefix=REF_AT
    threads: STAGE3_THREADS
    shell:
        r"""
        cd {params.workdir:q}
        mkdir -p spli_out_PATH filt_out_PATH
        if [[ -s GFA/Sregional.node ]]; then
        {PYTHON_BIN:q} {input.script:q} \
            --threads {threads} --refnode {input.refnode:q} \
            --n {params.refprefix:q} --c {wildcards.chr:q} \
            --l {input.can:q} --f {MAIN_LARGE_F} --cen {input.cen:q} \
            --inipath ./PATH/
        else
            : > lar.STA
        fi
        test -f {output.sta:q}
        touch {output.done:q}
        """


# Join: small STA.END (bub2) + large lar.STA (above).
rule filter_both_branches:
    input:
        small=rules.gene_sm_pathdoubef.output.done,
        sta=rules.gene_sm_pathdoubef.output.sta,
        large=rules.gene_com_pathdoubef.output.done,
        lar=rules.gene_com_pathdoubef.output.sta,
        cen=cen_mask,
        refine=BUB_SCRIPT + "/extract_subgraph_segments.py",
        filter=BUB_SCRIPT + "/filter_region_paths.py"
    output:
        done=BUB_DIR + "/{chr}/3.filter.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr)
    threads: STAGE3_THREADS
    shell:
        r"""
        cd {params.workdir:q}
        test -f STA.END
        test -f lar.STA
        mkdir -p log filt_out_PATH
        for sta in STA.END lar.STA; do
            if [[ -s "$sta" ]]; then
                {PYTHON_BIN:q} {input.refine:q} --threads {threads} \
                    --chr {wildcards.chr:q} --i "$sta"
                {PYTHON_BIN:q} {input.filter:q} --t {threads} \
                    --f {PATH_MERGE} --chr {wildcards.chr:q} \
                    --cen {input.cen:q} --i "$sta"
            fi
        done
        touch {output.done:q}
        """


rule process_dup_path:
    input:
        done=rules.filter_both_branches.output.done,
        cen=cen_mask,
        process=PROCESS_SCRIPT + "/cluster_duplications.py",
        filter=BUB_SCRIPT + "/filter_duplication_paths.py"
    output:
        done=BUB_DIR + "/{chr}/4.process_dup.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr)
    threads: STAGE3_THREADS
    shell:
        r"""
        cd {params.workdir:q}
        if [[ -s STA.END || -s lar.STA ]]; then
        {PYTHON_BIN:q} {input.process:q} --threads {threads} --chr {wildcards.chr:q}
        {PYTHON_BIN:q} {input.filter:q} --t {threads} --f {PATH_MERGE} \
            --chr {wildcards.chr:q} --cen {input.cen:q}
        fi
        touch {output.done:q}
        """


