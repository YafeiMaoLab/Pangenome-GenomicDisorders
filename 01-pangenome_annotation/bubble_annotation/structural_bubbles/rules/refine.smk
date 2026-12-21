# ERROR.AL re-extraction; all dataset inputs supplied by common.smk.
rule repair_collect_path_errors:
    input:
        samples=repair_sam_list,
        main_paths=expand(repair_MAIN + "/{chr}/{sample}/path.txt", chr="{chr}", sample=repair_lines),
        logs=lambda wc: [str(p) for sample in repair_lines
                         if (p := Path(repair_MAIN) / wc.chr / sample / "errlog").is_file()]
    output:
        repair_REPAIR + "/{chr}/ERROR.AL"
    run:
        regions = set()
        prefix = REF_PANSN + "#" + wildcards.chr + ":"
        for sample in repair_lines:
            log = Path(repair_MAIN) / wildcards.chr / sample / "errlog"
            if log.is_file():
                for line in log.read_text(errors="replace").splitlines():
                    region = line.partition("@")[0]
                    if line.endswith("PATH ERROR!") and region.startswith(prefix) and (not repair_REPAIR_REGIONS or region in repair_REPAIR_REGIONS):
                        regions.add(region)
        Path(output[0]).write_text("".join(region + "\n" for region in sorted(regions)))

rule repair_re_gene_S_node: ##10 hours
    input:
        rules.repair_collect_path_errors.output
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/gene_path.OK"
    shell:
        '''
        mkdir -p "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/GFA"
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/GFA"
        cat {input:q} |tr ":" "\\t" |tr "-" "\\t" |bedtools sort |bedtools merge |awk '{{print $1":"$2"-"$3}}' >in
        [ -f n_out ] && rm n_out
        [ -f ../Sregional.node ] && rm ../Sregional.node
        if [[ -s in ]]; then
        while read -r name; do
          {GFABASE_BIN:q} sub  {repair_GFAB_FILE} $name --range --view --cutpoints 1 --guess-ranges -o $name.gfa
          cat $name.gfa |awk '$1=="S"'  |grep SO |cut -f 3,6 |sed 's/SO\\:i\\://g' |awk 'OFS="\\t"{{print $2,$2+length($1)}}' |sort -k1,1n > $name.tes
          S=$(head -n 1 "$name.tes" | cut -f1)
          E=$(tail -n 1 "$name.tes" | cut -f2)
          CHR=$(echo $name |tr ":" "\\t" |cut -f1)
          {GFABASE_BIN:q} sub  {repair_GFAB_FILE} $CHR":"$S"-"$E --range --view --cutpoints 1 --guess-ranges -o $name.gfa
          cat $name.gfa |awk '$1=="S"'  |grep SO |cut -f 3,6 |sed 's/SO\\:i\\://g' |awk 'OFS="\\t"{{print $2,$2+length($1)}}' |sort -k1,1n > $name.tes
          S=$(head -n 1 "$name.tes" | cut -f1)
          E=$(tail -n 1 "$name.tes" | cut -f2)
          cat $name.gfa  |awk '$1=="S"'  |cut -f 1-2 |awk  -v  reg=$name 'OFS="\\t"{{print $1,$2,reg}}' |sort -k2,2n |uniq >>../Sregional.node
          echo -e "$CHR\t$S\t$E\t$name" >>n_out
        done < in
        fi
        touch ../gene_path.OK
        '''


## Iterate over the regions until all samples are included
rule repair_gene_chrom_vali:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/gene_path.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/01.refine.Snode.in.OK"
    shell:
        '''
        cd {repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/
        [ -f chrpsam ] && rm chrpsam
        [ -f insam ] && rm insam
        if [[ -s ./GFA/n_out ]]; then
        for sam in {repair_lines}; do
        bedtools intersect -a ./GFA/n_out -b {repair_base_dir}01_preproc/Wpath/${{sam}}/temp -wa -wb >>chrpsam
        quename_W=$(cat {repair_base_dir}01_preproc/cor_name.bed |awk -v sam="$sam" '$1==sam {{print $2}}')
        echo {repair_base_dir}01_preproc/Wpath/${{sam}}/${{quename_W}}_{wildcards.chr}.W  >>insam
        done
        fi
        touch 01.refine.Snode.in.OK
        '''


## Iterate over the regions until all samples are included
rule repair_gene_chrom_vali2:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/01.refine.Snode.in.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/02.refine.Snode.in.OK"
    threads: repair_REPAIR_THREADS
    shell:
        '''
        cd {repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/
        mkdir -p {repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/PATH
        if [[ -s ./GFA/n_out ]]; then
        test -s chrpsam
        {PYTHON_BIN:q} {repair_REPAIR_SUBREGION} --threads {threads} --gfa "{repair_GFAB_FILE}" --refnode "{repair_base_dir}01_preproc/spli_reg/{wildcards.chr}.posCHM.txt" --base {repair_base_dir} --sam "{repair_sam_list}"  ####--pr ./graph/2M/reg.path
        fi
        touch 02.refine.Snode.in.OK
        '''




## Update Sregional.node and report actual boundaries
rule repair_gene_chrom_update:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/02.refine.Snode.in.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/03.updata.OK"
    shell:
        '''
        cd {repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/GFA
        [ -f n_out_update ] && rm n_out_update
        if [[ -s in ]]; then
        while read -r name; do
          cat $name.gfa |awk '$1=="S"'  |grep SO |cut -f 3,6 |sed 's/SO\\:i\\://g' |awk 'OFS="\\t"{{print $2,$2+length($1)}}' |sort -k1,1n > $name.tes
          S=$(head -n 1 "$name.tes" | cut -f1)
          E=$(tail -n 1 "$name.tes" | cut -f2)
          CHR=$(echo $name |tr ":" "\\t" |cut -f1)
          echo -e "$CHR\\t$S\\t$E\\t$name" >>n_out_update
        done < in
        cat n_out_update |{PYTHON_BIN:q} {repair_LEGACY}/filt_other_reg.py >n_out_update_filt
        [ -f chrpsam_update ] && rm chrpsam_update
        for sam in {repair_lines}; do
        bedtools intersect -a n_out_update_filt -b {repair_base_dir}01_preproc/Wpath/${{sam}}/temp -wa -wb >>chrpsam_update
        done
        fi

        touch ../03.updata.OK
        '''




## Generate PATH_n/*path.dou.bef and filter rare edges
rule repair_gene_chrom_update2:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/03.updata.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/04.updata.OK"
    threads: repair_REPAIR_THREADS
    shell:
        '''
        mkdir -p {repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/PATH_n
        cd {repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/PATH
        if [[ -s ../GFA/n_out_update_filt ]]; then
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/regions/split_refined_paths.py --p {threads}
        cd {repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/GFA
        {PYTHON_BIN:q} {repair_EDGE_FILTER} --f {repair_FILTER_F} --i ../PATH/pathin.1k.sim.END.init  --t {threads} --p ../PATH_n/ --g ./
        fi
        touch ../04.updata.OK
        '''



rule repair_refine_GFA_expand:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/04.updata.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/{chr}_filt_expan.OK"
    shell:
        '''
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/"
        if [[ -s ./GFA/n_out_update_filt ]]; then
        bedtools intersect -a <(cat "{repair_base_dir}02_index_construction/bub/{wildcards.chr}/WGS_bubble_APG.txt" |cut -f 1-5) -b ./GFA/n_out_update_filt  -wa -wb |awk '$2>=$7 && $3<=$8' | awk '!key[$1"\\t"$2"\\t"$3] {{print; key[$1"\\t"$2"\\t"$3]=1}}' >tem
        cat tem |cut -f 1-6 >lef
        cat tem |cut -f 9  |tr ":" "\\t" |cut -f2 |tr "-" "\\t"  >rig
        paste lef rig >tem
        chrom=$(head -n 1 lef |cut -f1)
        cat {repair_cen_mask} | awk '$1=="{wildcards.chr}"'|awk -v chr=$chrom 'OFS="\\t"{{print chr,$2,$3}}' >sat
        bedtools coverage -a tem -b sat |awk '$12!=1'   |cut -f 1-8 >refine.filt.gfa.reg.sim
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/GFA"
        ## Select the configured reference genome and haplotype.
        bash {repair_EXPAND_GFA} ../refine.filt.gfa.reg.sim  {REF_PANSN}
        fi
        touch "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/{wildcards.chr}_filt_expan.OK"
        '''


rule repair_gene_sm_pathdoubef:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/{chr}_filt_expan.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/1.init_path_sm.OK",
        repair_base_dir + "02_index_construction/bub_refine/{chr}/STA.END"
    threads: repair_REPAIR_THREADS
    shell:
        '''
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/"
        mkdir -p filt_out_PATH
        if [[ -s refine.filt.gfa.reg.sim ]]; then
            test -s GFA/Sregional.node || {{ echo "Missing GFA/Sregional.node for nonempty repair windows" >&2; exit 1; }}
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/regions/extend_regions.py --t {threads}  --refnode "{repair_base_dir}01_preproc/spli_reg/{wildcards.chr}.posCHM.txt" --f {REFINE_SMALL_F} --n "{REF_AT}" --c {wildcards.chr} --l "{repair_base_dir}01_preproc/conti_path/al.can.pos.ori" --inipath "./PATH_n/" --cen {repair_cen_mask}
        else
            : > STA.END
        fi
        touch  1.init_path_sm.OK
        '''


rule repair_gene_com_spli:  ###Use low frequencies when splitting
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/{chr}_filt_expan.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/spli_lar.OK"
    threads: repair_REPAIR_THREADS
    shell:
        '''
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/"
        mkdir -p spli_out_PATH
        if [[ -s refine.filt.gfa.reg.sim ]]; then
            test -s GFA/Sregional.node || {{ echo "Missing GFA/Sregional.node for nonempty repair windows" >&2; exit 1; }}
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/regions/split_large_regions.py \
        --threads {threads} \
        --refnode {repair_base_dir}/01_preproc/spli_reg/{wildcards.chr}.posCHM.txt \
        --n "{REF_AT}" \
        --c {wildcards.chr} \
        --l {repair_base_dir}01_preproc/conti_path/al.can.pos.ori \
        --f {REFINE_SPLIT_F} \
        --pathdir "./PATH_n/"
        fi
        touch  spli_lar.OK
        '''





rule repair_gene_com_pathdoubef:  ###Use low frequencies when splitting
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/spli_lar.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/2.init_path_com.OK",
        repair_base_dir + "02_index_construction/bub_refine/{chr}/lar.STA"
    threads: repair_REPAIR_THREADS
    shell:
        '''
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/"
        mkdir -p spli_out_PATH
        if [[ -s refine.filt.gfa.reg.sim && -n $(find spli_out_PATH -maxdepth 1 -type f -print -quit) ]]; then
            {PYTHON_BIN:q} {repair_BUB_SCRIPT}/regions/extend_large_regions.py \
            --threads {threads} \
            --refnode {repair_base_dir}/01_preproc/spli_reg/{wildcards.chr}.posCHM.txt \
            --n "{REF_AT}" \
            --c {wildcards.chr} \
            --l {repair_base_dir}01_preproc/conti_path/al.can.pos.ori \
            --f {REFINE_LARGE_F} \
            --cen {repair_cen_mask} \
            --inipath "./PATH_n/"
        else
            : > lar.STA
        fi
        touch  2.init_path_com.OK
        '''






rule repair_filter_both_branches:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/2.init_path_com.OK",
        repair_base_dir + "02_index_construction/bub_refine/{chr}/1.init_path_sm.OK"
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/3.filter.OK"
    threads: repair_REPAIR_THREADS
    shell:
        '''
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/"
        mkdir -p log
        if [[ -s ./lar.STA ]]; then
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/extract_subgraph_segments.py --threads {threads} --chr  {wildcards.chr} --i lar.STA
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/filter_region_paths.py --t {threads} --f {PATH_MERGE} --chr  {wildcards.chr} --cen {repair_cen_mask} --i lar.STA
        fi
        if [[ -s ./STA.END ]]; then
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/extract_subgraph_segments.py --threads {threads} --chr  {wildcards.chr} --i STA.END
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/filter_region_paths.py --t {threads} --f {PATH_MERGE} --chr  {wildcards.chr} --cen {repair_cen_mask} --i STA.END
        fi
        touch  3.filter.OK
        '''

####process dup

rule repair_process_dup_path:
    input:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/3.filter.OK",
    output:
        repair_base_dir + "02_index_construction/bub_refine/{chr}/4.process_dup.OK"
    threads: repair_REPAIR_THREADS
    shell:
        '''
        cd "{repair_base_dir}02_index_construction/bub_refine/{wildcards.chr}/"
        if [[ -s STA.END || -s lar.STA ]]; then
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/regions/cluster_duplications.py  --t {threads} --chr {wildcards.chr}  && \
        {PYTHON_BIN:q} {repair_BUB_SCRIPT}/filter_duplication_paths.py --f {PATH_MERGE} --t {threads} --chr {wildcards.chr}  --cen {repair_cen_mask}
        fi
        touch  4.process_dup.OK
        '''




