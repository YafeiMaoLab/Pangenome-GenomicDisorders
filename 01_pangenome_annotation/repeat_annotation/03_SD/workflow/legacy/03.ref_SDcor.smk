sd_aligner = workflow.basedir + "/../scripts/refine_alignment.py"
graph_anchor=config["graph_anchor"]
import os, re
candi_dir=config['candi_dir'] ###之前complex region decomposition对应的结果
base_dir=config['base_dir']
script_dir=config['script_dir']
data_dir=config['data_dir']
pro_name=config['name']
# VCF=data_dir+pro_name+".vcf"
VCF=config["vcf"]
GFA=config["gfa"]


# BED=data_dir+name+".bed" 
sam_list=config["sample_list"]


import pandas as pd
samdf = pd.read_csv(sam_list,sep="\t",header=None)
refname=list(samdf[samdf[2]=="reference"][1])[0]
samname=list(samdf[samdf[2]!="reference"][1])
name=list(samdf[1])
lines = name
ref_fa=data_dir+"FA/"+refname+".fa"
reffai=pd.read_csv(ref_fa+'.fai',sep="\t",header=None)
split_cols = reffai[0].str.split('#', expand=True)
allchrom=[chrom for chrom in list(split_cols[2]) if chrom not in ['chrY', 'chrM', 'NC_012920.1']]
if config.get("chromosomes"):
    allchrom = [chrom for chrom in allchrom if chrom in config["chromosomes"]]



# repeatmasker="/home/jmhan/PANSDEND/000_SD_sim/2k/T2TSD/asm_repeatmasker.out.bed" ## /home/jmhan/PANSDEND/000_SD_sim/2k/T2TSD/asm_repeatmasker.out.bed
split_dir = os.path.join(base_dir, "02_refSD/ref_cor/filt/split/minimapsplit")
minimap_dir = os.path.join(base_dir, "02_refSD/ref_cor/filt/split/minimapspnow")
allclus_dir = os.path.join(base_dir, "02_refSD/ref_cor/filt/split/endfilt")
fasta_file1=ref_fa
fasta_file2=ref_fa

# rule all:
#     input:
#         f"{base_dir}02_refSD/ref_cor/para_gene.OK",
#         f"{base_dir}/02_refSD/ref_cor/filt/split/check.OK"


rule all:
    input:
        expand("{base_dir}02_refSD/ref_cor/chrom_split.OK",base_dir=base_dir),
        expand(os.path.join(split_dir, "part_{i}"), i=["{:03d}".format(i) for i in range(1, 851)]),
        f"{base_dir}/02_refSD/ref_cor/filt/split/check.OK"



# rule spli_chromosom:
#     input:
#         f"{base_dir}prepro.OK"
#     output:
#         expand("{base_dir}02_refSD/ref_cor/chr_split/{chr}/split.OK",base_dir=base_dir, chr=allchrom)
#     shell:
#         """
#         for chrom in {allchrom}; do
#             chrval=$(cat "{candi_dir}01_preproc/chr_pair.lis.END" |grep "$chrom$" |cut -f2)
#             samtools faidx "{base_dir}01_intersim/refNmask.fa" "$chrval" > "{base_dir}/02_refSD/ref_cor/chr_split/$chrom/refNmask.$chrom.fa"
#             awk -v chr="$chrval" '$1==chr' "{base_dir}01_intersim/input.rev" > "{base_dir}/02_refSD/ref_cor/chr_split/$chrom/input.$chrom.rev"
#             touch "{base_dir}/02_refSD/ref_cor/chr_split/$chrom/split.OK"
#         done
        
#         """



### generate windows
rule gene_windows:
    input:
        f"{base_dir}prepro.OK"
    output:
        "{base_dir}02_refSD/ref_cor/para_gene.OK"
    shell:
        """
        cd "{base_dir}02_refSD/ref_cor/"
        python {script_dir}/ref_SD/SD_cordi/scripts/simcountnew.py -fa "{base_dir}01_intersim/refNmask.fa"   -i "{base_dir}01_intersim/input.rev" ## 1 cores
        python {script_dir}/ref_SD/SD_cordi/scripts/writxt.py ## 30 cores
        touch para_gene.OK
        """

### generate windows
### generate windows
rule gene_windows2:
    input:
        rules.gene_windows.output
    output:
        "{base_dir}02_refSD/ref_cor/para_gene2.OK"
    shell:
        """
        cd "{base_dir}02_refSD/ref_cor/"
        python {script_dir}/nonref_SD/scripts/para_kmer_wri_n.py --s {script_dir}/nonref_SD/scripts/filtpair.r
        touch para_gene2.OK
        """



rule group:
    threads: workflow.cores
    input:
        rules.gene_windows2.output
    output:
        "{base_dir}02_refSD/ref_cor/chrom_split.OK"
    shell:
        '''
        cd {base_dir}/02_refSD/ref_cor
        [ -f beforegroup.txt ] && rm beforegroup.txt
        ln -s filt/beforegroup.txt ./
        Rscript {script_dir}/ref_SD/SD_cordi/scripts/1.group.r {base_dir}02_refSD/ref_cor/filt/split/ {base_dir}02_refSD/ref_cor/
        cd {base_dir}02_refSD/ref_cor/filt/split/
        python {script_dir}/ref_SD/SD_cordi/scripts/gene_chr_para.py -b {base_dir}/02_refSD/ref_cor/filt/split/  -t {threads}  -s  {script_dir}/ref_SD/SD_cordi/scripts//group1_parallel.r
        cd {base_dir}/02_refSD/ref_cor
        touch chrom_split.OK
        '''

rule splitcombine_clusters:
    input:
        f"{base_dir}02_refSD/ref_cor/chrom_split.OK"
    output:
        expand(os.path.join(split_dir, "part_{i}"), i=["{:03d}".format(i) for i in range(1, 851)])
    shell:
        """
            cat {base_dir}/02_refSD/ref_cor/filt/split/allclus |grep -v "chrY" >tem
            split -n l/850 tem --numeric-suffixes=1 --suffix-length=0 {split_dir}/part_
        """

rule expand_thereshold:
    input:
        allclus = os.path.join(split_dir, "part_{i}")
    output:
        addre = os.path.join(split_dir, "part_{i}.addre.txt"),
        minimapbefore = os.path.join(split_dir, "part_{i}.minimapbefore")
    shell:
        """
        if [ ! -s {input.allclus} ]; then
            echo "输入文件 {input.allclus} 为空，跳过处理"
            touch {output.addre}
            touch {output.minimapbefore}
            exit 0
        fi
        cat <(nl {input.allclus}) | awk 'OFS="\\t"{{print $2,$3,$4,$5,$6,$7,$1}}' > {split_dir}/part_{wildcards.i}.left.end
        cat <(nl {input.allclus}) | awk 'OFS="\\t"{{print $5,$6,$7,$1}}' > {split_dir}/part_{wildcards.i}.right.end

        bedtools intersect -a {split_dir}/part_{wildcards.i}.left.end -b "{base_dir}/01_intersim/rm_trf_cut1M.bed" -v > {split_dir}/part_{wildcards.i}.leftno.inter
        bedtools intersect -a {split_dir}/part_{wildcards.i}.left.end -b "{base_dir}/01_intersim/rm_trf_cut1M.bed" -wa -wb > {split_dir}/part_{wildcards.i}.left_iner_rmtrf.txt
        bedtools intersect -a {split_dir}/part_{wildcards.i}.right.end -b "{base_dir}/01_intersim/rm_trf_cut1M.bed" -v > {split_dir}/part_{wildcards.i}.rightno.inter
        bedtools intersect -a {split_dir}/part_{wildcards.i}.right.end -b "{base_dir}/01_intersim/rm_trf_cut1M.bed" -wa -wb > {split_dir}/part_{wildcards.i}.right_iner_rmtrf.txt

        Rscript {script_dir}/ref_SD/SD_cordi/scripts/run.r {split_dir}/part_{wildcards.i}.left_iner_rmtrf.txt {split_dir}/part_{wildcards.i}.right_iner_rmtrf.txt {output.addre} {split_dir}/part_{wildcards.i}.leftno.inter {split_dir}/part_{wildcards.i}.rightno.inter

        less -S {output.addre} | cut -f2-7 > {output.minimapbefore}
        """

rule combine_thereshold:
    input:
        expand(os.path.join(split_dir, "part_{i}.minimapbefore"), i=["{:03d}".format(i) for i in range(1, 851)])
    output:
        os.path.join(split_dir, "minimapbefore"),
    shell:
        """
        find {split_dir} -name "part_*minimapbefore" -exec cat {{}} + > {output}
        """


rule splitminimap:
    input:
        A=rules.combine_thereshold.output,
        B=f"{base_dir}01_intersim/rm_trf.bed"
    output:
        expand(os.path.join(minimap_dir, "lar_{m}"), m=["{:03d}".format(i) for i in range(1, 101)]),
        expand(os.path.join(minimap_dir, "mini_{j}"), j=["{:03d}".format(j) for j in range(1, 301)])
    shell:
        """
            cd {minimap_dir}
            cat {input.A}  |awk '$3-$2>=500000' >{minimap_dir}/large
            bedtools coverage -a {minimap_dir}/large -b {base_dir}/01_intersim/rm_trf.bed   >y 
            less -S y |sort -k10,10n |less -S |awk '{{print $0,$9-$8}}' |less -S  |less -S |sort -k2,2n |less -S |awk '!($1==$4 && $2<=$6 && $3>=$5 && $10>=0.98)'|cut -f 1-6 >{minimap_dir}/newlarge 
            cat {input.A}  |awk '$3-$2<500000' >{minimap_dir}/sm
            bedtools coverage -a {minimap_dir}/sm -b {base_dir}/01_intersim/rm_trf.bed  >y 
            less -S y |sort -k10,10n |less -S |awk '{{print $0,$9-$8}}' |less -S  |less -S |sort -k2,2n |less -S |awk '!($1==$4 && $2<=$6 && $3>=$5 && $10>=0.98)'|cut -f 1-6 >{minimap_dir}/newsm
            split -n l/100 {minimap_dir}/newlarge --numeric-suffixes=1 --suffix-length=0 {minimap_dir}/lar_
            split -n l/300 {minimap_dir}/newsm --numeric-suffixes=1 --suffix-length=0 {minimap_dir}/mini_
        """
rule minimap2:
    threads: workflow.cores
    input:
        allmini = os.path.join(minimap_dir, "lar_{m}"),
        fa1=fasta_file1,
        fa2=fasta_file2
    output:
        paf1 = os.path.join(minimap_dir, "lar_{m}.inter.paf"),
        paf2 = os.path.join(minimap_dir, "lar_{m}.other.paf"),
    shell:
        """
        cd {minimap_dir}
        prefix=$(basename {input.allmini})
        less -S {input.allmini} |awk '$1==$4 && $2<=$6 && $3>=$5' >{minimap_dir}/$prefix.inter ||true
        if [ -s "{minimap_dir}/$prefix.inter" ]; then
            Rscript {script_dir}/ref_SD/SD_cordi/scripts/interprocess.r {minimap_dir}/$prefix.inter
            less -S {minimap_dir}/$prefix.inter |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' |sort |uniq > {minimap_dir}/$prefix.inter.bed ||true
            grep -vFf {minimap_dir}/$prefix.inter {input.allmini} |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' |sort |uniq > {minimap_dir}/$prefix.other.bed ||true
        else
            cat {input.allmini} |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' |sort |uniq > {minimap_dir}/$prefix.other.bed ||true
        fi
        
        
        less -S {minimap_dir}/$prefix.other.bed |cut -f 1-3 |sort |uniq >{minimap_dir}/$prefix.left ||true
        if [ ! -s "{minimap_dir}/$prefix.other.bed" ]; then
            touch {output.paf2}
        else
            while IFS=$'\\t' read -r col1 col2 col3
            do
                awk -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' {minimap_dir}/$prefix.other.bed > {minimap_dir}/$prefix.right
                samtools faidx {input.fa2} "$col1:$col2-$col3" >$prefix.A.fa
                meryl count k=15 output ${{prefix}}_DB $prefix.A.fa
                meryl print greater-than distinct=0.9998 ${{prefix}}_DB > ${{prefix}}_repetitive_k15.txt
                samtools faidx {input.fa1} $(cat {minimap_dir}/$prefix.right |awk '{{print $4":"$5"-"$6}}') >$prefix.B.fa
                python {sd_aligner:q} winnowmap $prefix.A.fa $prefix.B.fa -k 15  -W ${{prefix}}_repetitive_k15.txt  -c --eqx  -A 5 -B 4 -O 40 -E 1   -s 1000   -t {threads} >> {output.paf2}
                #minimap2 -c --eqx <(samtools faidx {input.fa2} "$col1:$col2-$col3") <(samtools faidx {input.fa1} $(cat {minimap_dir}/$prefix.right |awk '{{print $4":"$5"-"$6}}'))   -A 5 -B 4 -O 40 -E 1 -s 1000 -t 12 >> {output.paf2}
            done < {minimap_dir}/$prefix.left
        fi

        less -S {minimap_dir}/$prefix.inter.bed |cut -f 1-3 |sort |uniq >{minimap_dir}/${{prefix}}.left
        if [ ! -s "{minimap_dir}/$prefix.inter.bed" ]; then
            touch {output.paf1}
        else
            while IFS=$'\\t' read -r col1 col2 col3
            do
            awk -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' {minimap_dir}/$prefix.inter.bed > {minimap_dir}/$prefix.right
            samtools faidx {input.fa2} "$col1:$col2-$col3" >$prefix.A.fa
            meryl count k=15 output ${{prefix}}_DB ${{prefix}}.A.fa
            meryl print greater-than distinct=0.9998 ${{prefix}}_DB > ${{prefix}}_repetitive_k15.txt
            samtools faidx {input.fa1} $(cat {minimap_dir}/${{prefix}}.right |awk '{{print $4":"$5"-"$6}}') >$prefix.B.fa
            python {sd_aligner:q} winnowmap $prefix.A.fa $prefix.B.fa -k 15  -W ${{prefix}}_repetitive_k15.txt  -c --eqx  -A 5 -B 4 -O 40 -E 1   -s 1000   -t {threads} -r 1000,1000 -P >> {output.paf1}   
            #minimap2 -c --eqx <(samtools faidx {input.fa2} "$col1:$col2-$col3")  <(samtools faidx {input.fa1} $(cat {minimap_dir}/$prefix.right |awk '{{print $4":"$5"-"$6}}'))  -A 5 -B 4 -O 40 -E 1 -s 1000 -t 12 -r 1000,1000 -P >> {output.paf1}
            done < {minimap_dir}/$prefix.left
        fi

       
        """

rule minimap:
    threads: workflow.cores
    input:
        allmini = os.path.join(minimap_dir, "mini_{j}"),
        fa1=fasta_file1,
        fa2=fasta_file2
    output:
        paf1 = os.path.join(minimap_dir, "mini_{j}.inter.paf"),
        paf2 = os.path.join(minimap_dir, "mini_{j}.other.paf"),
    shell:
        """
        prefix=$(basename {input.allmini})
        less -S {input.allmini} |awk '$1==$4 && $2<=$6 && $3>=$5' >{minimap_dir}/$prefix.inter ||true
        echo "C"
        if [ -s "{minimap_dir}/$prefix.inter" ]; then
            Rscript {script_dir}/ref_SD/SD_cordi/scripts/interprocess.r {minimap_dir}/$prefix.inter
            echo "X"
            less -S {minimap_dir}/$prefix.inter |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' |sort |uniq > {minimap_dir}/$prefix.inter.bed ||true
            grep -vFf {minimap_dir}/$prefix.inter {input.allmini} |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' |sort |uniq > {minimap_dir}/$prefix.other.bed ||true
            echo "Y"
        else
            cat {input.allmini} |sort -k1,1 -k2,2n -k3,3n  | awk 'OFS="\\t" {{print $1,$2+1,$3,$4,$5+1,$6}}' |sort |uniq > {minimap_dir}/$prefix.other.bed ||true
        fi
        
        
        echo "A"

        if [ ! -s "{minimap_dir}/$prefix.other.bed" ]; then
            touch {output.paf2}
        else
            less -S {minimap_dir}/$prefix.other.bed |cut -f 1-3 |sort |uniq >{minimap_dir}/$prefix.left
            while IFS=$'\\t' read -r col1 col2 col3
            do
                awk -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' {minimap_dir}/$prefix.other.bed > {minimap_dir}/$prefix.right
                python {sd_aligner:q} minimap2  <(samtools faidx {input.fa2} "$col1:$col2-$col3") <(samtools faidx {input.fa1} $(cat {minimap_dir}/$prefix.right |awk '{{print $4":"$5"-"$6}}'))  -c --eqx -A 5 -B 4 -O 40 -E 1 -s 1000 -t {threads} >> {output.paf2}
            done < {minimap_dir}/$prefix.left
        fi
        echo "B"
        less -S {minimap_dir}/$prefix.inter.bed |cut -f 1-3 |sort |uniq >{minimap_dir}/$prefix.left
        if [ ! -s "{minimap_dir}/$prefix.inter.bed" ]; then
            touch {output.paf1}
        else
        while IFS=$'\\t' read -r col1 col2 col3
        do
            awk -v col1="$col1" -v col2="$col2" -v col3="$col3" '$1==col1 && $2==col2 && $3==col3' {minimap_dir}/$prefix.inter.bed > {minimap_dir}/$prefix.right
            python {sd_aligner:q} minimap2  <(samtools faidx {input.fa2} "$col1:$col2-$col3")  <(samtools faidx {input.fa1} $(cat {minimap_dir}/$prefix.right |awk '{{print $4":"$5"-"$6}}')) -c --eqx -A 5 -B 4 -O 40 -E 1 -s 1000 -t {threads} -r 1000,1000 -P >> {output.paf1}
        done < {minimap_dir}/$prefix.left
        fi
        """



rule combine_minimap_REF:
    input:
        expand(os.path.join(minimap_dir, "lar_{m}.inter.paf"), m=["{:03d}".format(i) for i in range(1, 101)]),
        expand(os.path.join(minimap_dir, "mini_{j}.inter.paf"), j=["{:03d}".format(j) for j in range(1, 301)])
    output:
        os.path.join(minimap_dir, "other.sd"),
    threads: 1 
    shell:
        """
        cd {base_dir}/02_refSD/ref_cor/filt/split
        find {minimap_dir} -name "*.paf" -exec cat {{}} + > {minimap_dir}/repea_mini
        python {script_dir}/ref_SD/SD_cordi/scripts/cigar_call.py  --paf  {minimap_dir}/repea_mini  --o  {minimap_dir}/all1.end.statistics
        bash {script_dir}/ref_SD/SD_cordi/scripts/endfilt.sh {base_dir}/01_intersim/RM.bed {base_dir}/01_intersim/rm_trf.bed {minimap_dir}/all1.end.statistics {output}

        """

rule process_combine_minimap:
    input:
        expand(os.path.join(minimap_dir, "lar_{m}.inter.paf"), m=["{:03d}".format(i) for i in range(1, 101)]),
        expand(os.path.join(minimap_dir, "mini_{j}.inter.paf"), j=["{:03d}".format(j) for j in range(1, 301)])
    output:
        os.path.join(minimap_dir, "1.txt"),
        os.path.join(minimap_dir, "2.txt")
    threads: 1 
    shell:
        """
        find {minimap_dir} -name "*.other.paf" -exec cat {{}} + > {minimap_dir}/otherrepea_mini
        python {script_dir}/ref_SD/SD_cordi/scripts/cigar_call.py  --paf  {minimap_dir}/otherrepea_mini  --o  {minimap_dir}/all1.end.statisticsn
        awk '$11>1000 && $10>=0.85 && $10<0.9 && $11<100000 {{print $0}}' {minimap_dir}/all1.end.statisticsn > {output[0]}
        awk '$11<1000 && $10>=0.8 && $11>800 {{print $0}}' {minimap_dir}/all1.end.statisticsn  > {output[1]}
       
        """

rule split_files1:
    input:
        source=os.path.join(minimap_dir, "1.txt"),
        script=workflow.basedir + "/../scripts/split_ref_candidates.py"
    output:
        expand("{minimap_dir}/data1/part1_{d1}", d1=["{:03d}".format(i) for i in range(1, 501)],minimap_dir=minimap_dir)
    shell: "python {input.script:q} {input.source:q} {output:q}"

rule split_files2:
    input:
        source=os.path.join(minimap_dir, "2.txt"),
        script=workflow.basedir + "/../scripts/split_ref_candidates.py"
    output:
        expand("{minimap_dir}/data2/part2_{d2}", d2=["{:02d}".format(i) for i in range(1, 51)],minimap_dir=minimap_dir)
    shell: "python {input.script:q} {input.source:q} {output:q}"

rule run_refine1:
    input:
        "{minimap_dir}/data1/part1_{d1}"
    output:
        "{minimap_dir}/res/part1_{d1}.txt"
    shell:
        "python {script_dir}/ref_SD/SD_cordi/scripts/refine1.py  --i {input} --o {output} --fa {ref_fa} --aligner {sd_aligner:q}"

rule run_refine2:
    input:
        "{minimap_dir}/data2/part2_{d2}"
    output:
        "{minimap_dir}/res/part2_{d2}.txt"
    shell:
        "python {script_dir}/ref_SD/SD_cordi/scripts/refine1.py   --i {input} --o {output} --fa {ref_fa} --aligner {sd_aligner:q}"


rule check_al_gene:
    input:
        expand("{minimap_dir}/res/part2_{d2}.txt", d2=["{:02d}".format(i) for i in range(1, 51)],minimap_dir=minimap_dir),
        expand("{minimap_dir}/res/part1_{d1}.txt", d1=["{:03d}".format(i) for i in range(1, 501)],minimap_dir=minimap_dir),
        os.path.join(minimap_dir, "other.sd")
    output:
        f"{base_dir}/02_refSD/ref_cor/filt/split/check.OK"
    shell:
        '''
        cd {base_dir}/02_refSD/ref_cor/filt/split
        touch {output}
        '''

