# Portable interfaces; original main analysis calls retained.
rule refine_bubble:
    input:
        prepared=PREPARED,
        bubble=BUB_DIR + "/{chr}/WGS_bubble_APG.txt",
        can=CAN_FILE,
        script=PROCESS_SCRIPT + "/merge_subgraph_intervals.py"
    output:
        bubble=BUB_DIR + "/{chr}/WGS_bubble_APG_add.txt"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr),
        c=REFINE_C
    threads: REFINE_C
    shell:
        r"""
        cd {params.workdir:q}
        {PYTHON_BIN:q} {input.script:q} \
            --chr {wildcards.chr:q} \
            --c {threads} \
            --bub WGS_bubble_APG.txt \
            --can {input.can:q}

        test -f {output.bubble:q}
        """


# ============================================================
# 2. Extract each regional GFA and generate Sregional.node
# ============================================================

rule extract_region_gfa:
    input:
        bubble=rules.refine_bubble.output.bubble,
        gfab=GFAB_FILE
    output:
        gfa=BUB_DIR + "/{chr}/region_gfa.OK",
        nodes=BUB_DIR + "/{chr}/Sregional.node"
    params:
        gfadir=lambda wc: os.path.join(BUB_DIR,wc.chr,"GFA")
    shell:
        r"""
        mkdir -p {params.gfadir:q}
        : > {output.nodes:q}

        while read -r chrom start end rest; do
            [[ -z "$chrom" || "$chrom" == \#* ]] && continue

            region="${{chrom}}:${{start}}-${{end}}"
            gfa_file={params.gfadir:q}/"$region.gfa"

            {GFABASE_BIN:q} sub {input.gfab:q} "$region" \
                --range \
                --view \
                --cutpoints 1 \
                --guess-ranges \
                -o "$gfa_file"

            awk -F '\t' -v reg="$region" \
                'BEGIN {{OFS="\t"}}
                 $1=="S" {{print $1, $2, reg}}' "$gfa_file" \
                | sort -k2,2n \
                | uniq >> {output.nodes:q}
        done < {input.bubble:q}
        touch {output.gfa:q}
        """


# ============================================================
# 3. Update coordinates from the reference path
#    Keep the original column 8 parser
# ============================================================

rule refine_bubble_coordinates:
    input:
        bubble=rules.refine_bubble.output.bubble,
        gfa=rules.extract_region_gfa.output.gfa
    output:
        bubble=BUB_DIR + "/{chr}/WGS_bubble_APG_add_n.txt"
    params:
        ref=REF_PANSN,
        gfadir=lambda wc: os.path.join(BUB_DIR,wc.chr,"GFA")
    shell:
        r"""
        : > {output.bubble:q}
        while IFS=$'\t' read -r chrom start end rest; do
            [[ -z "$chrom" || "$chrom" == \#* ]] && continue
            region="${{chrom}}:${{start}}-${{end}}"
            gfa_file={params.gfadir:q}/"${{region}}.gfa"
            if [[ ! -s "$gfa_file" ]]; then
                echo "ERROR: GFA file missing or empty: $gfa_file" >&2
                exit 1
            fi
            coords=$(
                awk -F '\t' -v ref={params.ref:q} '
                    index($0, ref "#") {{
                        coord=$8
                        gsub(/,/, "", coord)
                        gsub(/[:-]/, "\t", coord)
                        n=split(coord, a, "\t")
                        if (n<5 || a[4]!~/^[0-9]+$/ || a[5]!~/^[0-9]+$/) next
                        s=a[4]+0
                        e=a[5]+0
                        if (!found || s<min_s) min_s=s
                        if (!found || e>max_e) max_e=e
                        found=1
                    }}
                    END {{
                        if (found) printf "%.0f\t%.0f\n", min_s, max_e
                    }}
                ' "$gfa_file"
            )
            if [[ -z "$coords" ]]; then
                echo "ERROR: Cannot extract reference coordinates: $gfa_file" >&2
                exit 1
            fi
            IFS=$'\t' read -r st1 en1 <<< "$coords"
            if [[ -z "$st1" || -z "$en1" || "$st1" -ge "$en1" ]]; then
                echo "ERROR: Invalid coordinates ($st1, $en1): $gfa_file" >&2
                exit 1
            fi
            printf '%s\t%s\t%s\t%s\t%s\n' \
                "$chrom" "$start" "$end" "$st1" "$en1" \
                >> {output.bubble:q}
        done < {input.bubble:q}
        """
# ============================================================
# 4. Extract paths per chromosome and sample
#    Replace the internal chromosome loop
# ============================================================

rule gene_bub_path2:
    input:
        bubble=rules.refine_bubble.output.bubble,
        nodes=rules.extract_region_gfa.output.nodes,
        names=PRE_DIR + "/cor_name.bed",
        regions=PRE_DIR + "/Wpath/{li}/temp",
        wfile=lambda wc: STAGED_W[(wc.li,wc.chr)],
        script=BUB_SCRIPT + "/extract_region_paths.py"
    output:
        path=BUB_DIR + "/{chr}/{li}/path.txt",
        errors=BUB_DIR + "/{chr}/{li}/errlog"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr, wc.li),
        wpath=lambda wc: os.path.join(PRE_DIR, "Wpath", wc.li)
    threads:
        PATH_THREADS
    shell:
        r"""
        mkdir -p {params.workdir:q}
        cd {params.workdir:q}

        quename_W=$(
            awk -F '\t' -v sample={wildcards.li:q} \
                '$1==sample {{print $2}}' {input.names:q}
        )

        if [[ -z "$quename_W" || "$quename_W" == *$'\n'* ]]; then
            echo "Expected one sample mapping for {wildcards.li}" >&2
            exit 1
        fi

        wfile={params.wpath:q}/"${{quename_W}}_{wildcards.chr}.W"
        test -f "$wfile"

        bedtools intersect \
            -a {input.bubble:q} \
            -b {input.regions:q} \
            -wa -wb > chrpsam

        : > errlog
        {PYTHON_BIN:q} {input.script:q} \
            --pr "$wfile" \
            --threads {threads}

        test -f {output.path:q}
        """


# ============================================================
# 5. Collect sample paths and prepare the VCF
# ============================================================

rule inte_path_chrom_sub:
    input:
        paths=lambda wc: expand(
            BUB_DIR + "/{chr}/{li}/path.txt",
            chr=[wc.chr],
            li=SAMPLES
        ),
        vcf=PRE_DIR + "/spli_vcf/{chr}/{chr}.vcf",
        names=PRE_DIR + "/cor_name.bed"
    output:
        ids=BUB_DIR + "/{chr}/al.ID",
        variants=PRE_DIR + "/spli_vcf/{chr}/tem.end.150",
        done=BUB_DIR + "/{chr}/gene_sim_path.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr)
    shell:
        r"""
        cd {params.workdir:q}
        : > {output.ids:q}

        for path_file in {input.paths:q}; do
            sample_dir=$(dirname "$path_file")
            sample=$(basename "$sample_dir")

            nl -ba "$path_file" \
                | awk -F '\t|@' -v s="$sample" \
                    'BEGIN {{OFS="\t"}}
                     {{print $1, $3, s}}' \
                > "$sample_dir/ID"

            cat "$sample_dir/ID" >> {output.ids:q}
        done

        quename={REF_PANSN:q}

        if [[ -z "$quename" || "$quename" == *$'\n'* ]]; then
            echo "Expected one reference mapping for {refname}" >&2
            exit 1
        fi

        awk -F '\t' -v sam="$quename" \
            'BEGIN {{OFS="\t"}}
             !/^#/ {{
                 m=(length($4)>length($5)) ? length($4) : length($5);
                 if (m>=150)
                     print sam "#" $1, $2, $2+length($4)-1, m
             }}' {input.vcf:q} > {output.variants:q}

        touch {output.done:q}
        """


# ============================================================
# 6. Combine paths
# ============================================================

rule inte_path_chrom_sub2:
    input:
        ids=rules.inte_path_chrom_sub.output.ids,
        variants=rules.inte_path_chrom_sub.output.variants,
        bubble=rules.refine_bubble_coordinates.output.bubble,
        nodes=rules.extract_region_gfa.output.nodes,
        script=str(SCRIPTS / "sim_reg_intte.py")
    output:
        done=BUB_DIR + "/{chr}/gene_sim_path1.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr)
    shell:
        r"""
        cd {params.workdir:q}

        if [[ -s {input.ids:q} ]]; then
            {PYTHON_BIN:q} {input.script:q} \
                --init {input.bubble:q} \
                --vcf {input.variants:q} \
                --CHR {wildcards.chr:q}
        else
            : > "{wildcards.chr}_pathin.path"
            : > del.sim.reg
        fi
        touch {output.done:q}
        """


# ============================================================
# 7. Decompose frequent segments
# ============================================================

rule decom_seg_sub:
    input:
        done=rules.inte_path_chrom_sub2.output.done,
        # Original shared script: BUB_SCRIPT + "/split_paths_by_region.py"
        # Use high_freseg_bucket.py for chr12 and reuse completed results elsewhere
        # Both versions share outputs and OK markers. Script timestamps alone do not trigger reruns
        script=lambda wc: (
            str(SCRIPTS / "high_freseg_bucket.py")
            if wc.chr in BUCKET_CHROMS
            else BUB_SCRIPT + "/split_paths_by_region.py"
        )
    output:
        done=BUB_DIR + "/{chr}/PATH/{chr}_pathin.path_delht.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr),
        pathdir=lambda wc: os.path.join(BUB_DIR, wc.chr, "PATH"),
        p=HIGH_FREQ_P
    shell:
        r"""
        mkdir -p {params.pathdir:q}
        cd {params.pathdir:q}

        path_file={params.workdir:q}/"{wildcards.chr}_pathin.path"

        if [[ -s "$path_file" ]]; then
            {PYTHON_BIN:q} {input.script:q} \
                --i "$path_file" \
                --p {params.p}
        else
            echo "No retained paths: $path_file" >&2
            : > pathin.1k.sim.END.init
        fi

        touch {output.done:q}
        """


# ============================================================
# 8. Filter rare segments
# ============================================================

rule filter_low_fre_L:
    input:
        done=rules.decom_seg_sub.output.done,
        gfa=rules.extract_region_gfa.output.gfa,
        script=str(SCRIPTS / "filter_low_frequency_edges.py")
    output:
        done=BUB_DIR + "/{chr}/{chr}_filt.OK"
    params:
        pathdir=lambda wc: os.path.join(BUB_DIR, wc.chr, "PATH"),
        gfadir=lambda wc: os.path.join(BUB_DIR,wc.chr,"GFA"),
        f=FILTER_F
    threads:
        FILTER_THREADS
    shell:
        r"""
        cd {params.gfadir:q}

        init_file={params.pathdir:q}/pathin.1k.sim.END.init
        test -f "$init_file"

        {PYTHON_BIN:q} {input.script:q} \
            --f {params.f} \
            --i "$init_file" \
            --t {threads} \
            --p {params.pathdir:q}/ \
            --g ./

        touch {output.done:q}
        """


# ============================================================
# 9. Extend the GFA
# ============================================================

rule refine_GFA_expand:
    input:
        done=rules.filter_low_fre_L.output.done,
        bubble=BUB_DIR + "/{chr}/WGS_bubble_APG.txt",
        script=str(SCRIPTS / "expand_filtered_gfa.sh")
    output:
        regions=BUB_DIR + "/{chr}/refine.filt.gfa.reg.sim",
        done=BUB_DIR + "/{chr}/{chr}_filt_expan.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr),
        ref=REF_PANSN
    shell:
        r"""
        cd {params.workdir:q}

        bedtools intersect \
            -a <(cut -f1-5 {input.bubble:q}) \
            -b ./PATH/pathin.1k.sim.END.init \
            -wa -wb \
            | awk '$2>=$7 && $3<=$8' \
            > {output.regions:q}

        cd GFA

        if [[ -s {output.regions:q} ]]; then
            bash {input.script:q} \
                {output.regions:q} \
                {params.ref:q}
        else
            : > WGS_bubble_APG_filt.txt
            : > Sregional.node
        fi
        touch {output.done:q}
        """


# ============================================================
# 10. Group regions
# ============================================================

rule group_reg:
    input:
        done=rules.refine_GFA_expand.output.done,
        script=PROCESS_SCRIPT + "/group_bubble_regions.R"
    output:
        done=BUB_DIR + "/{chr}/group.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr, "GFA")
    shell:
        r"""
        cd {params.workdir:q}

        if [[ -s WGS_bubble_APG_filt.txt ]]; then
            {RSCRIPT_BIN:q} {input.script:q}
        else
            : > WGS_bubble_APG_filt.END
        fi
        touch {output.done:q}
        """


# ============================================================
# 11. Generate final subregion paths
# ============================================================

rule gene_sm_pathdoubef:
    input:
        done=rules.group_reg.output.done,
        refnode=PRE_DIR + "/spli_reg/{chr}.posCHM.txt",
        can=CAN_FILE,
        cen=cen_mask,
        script=PROCESS_SCRIPT + "/extend_regions.py"
    output:
        sta=BUB_DIR + "/{chr}/STA.END",
        done=BUB_DIR + "/{chr}/1.init_path_sm.OK"
    params:
        workdir=lambda wc: os.path.join(BUB_DIR, wc.chr),
        refprefix=REF_AT,
        f=MAIN_SMALL_F
    threads:
        PATH_THREADS
    shell:
        r"""
        cd {params.workdir:q}
        mkdir -p filt_out_PATH

        if [[ -s GFA/Sregional.node ]]; then
        {PYTHON_BIN:q} {input.script:q} \
            --t {threads} \
            --refnode {input.refnode:q} \
            --f {params.f} \
            --n {params.refprefix:q} \
            --c {wildcards.chr:q} \
            --l {input.can:q} \
            --inipath ./PATH/ \
            --cen {input.cen:q}

        else
            : > STA.END
        fi
        test -f {output.sta:q}
        touch {output.done:q}
        """