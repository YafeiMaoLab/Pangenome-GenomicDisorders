RAW_ROOT = OUT + "/preprocess"
RAW_PRE = RAW_ROOT + "/01_preproc"
RAW_SPEC = RAW_ROOT + "/raw_config.json"
RAW_SCRIPTS = str(PACKAGE/"vendor/preproc")
RAW_IO = str(SCRIPTS/"raw_preprocessing.py")
RAW_SAMPLE = {r["sample"]:r for r in CFG["samples"]}
RAW_REF = next(r["w_name"] for r in CFG["samples"] if r["role"]=="reference")
BCFTOOLS = CFG["execution"]["bcftools"]

rule validate_raw_inputs:
    input:
        source_files(CFG)
    output:
        spec=RAW_SPEC,
        names=RAW_PRE+"/cor_name.bed"
    params:
        configuration=lambda wc: json.dumps({k:v for k,v in CFG.items() if k not in ("threads","execution","package")},sort_keys=True)
    run:
        write_raw_spec(CFG)

rule extract_graph_walks:
    input:
        spec=RAW_SPEC,
        graph=CFG["raw_inputs"]["graph_gfa"],
        script=RAW_IO
    output:
        nodes=RAW_PRE+"/reg.json",
        lengths=RAW_PRE+"/reference.lengths.tsv",
        report=RAW_PRE+"/graph_extract.json",
        walks=[RAW_PRE+"/Wpath/"+r["w_name"]+".W" for r in CFG["samples"]]
    shell:
        "{PYTHON_BIN:q} {input.script:q} extract --config {input.spec:q}"

rule reference_node_coordinates:
    input:
        nodes=RAW_PRE+"/reg.json",
        walk=RAW_PRE+"/Wpath/"+RAW_REF+".W",
        spec=RAW_SPEC,
        script=RAW_SCRIPTS+"/gene_reg.py",
        csv_script=RAW_IO
    output:
        text=RAW_PRE+"/reg.posCHM.txt",
        csv=RAW_PRE+"/reg.posCHM.csv"
    shell:
        r"""
        cd {RAW_PRE:q}
        {PYTHON_BIN:q} {input.script:q} --REFw {input.walk:q}
        {PYTHON_BIN:q} {input.csv_script:q} reference-csv --config {input.spec:q}
        """

rule raw_reference_per_chromosome:
    input:
        coords=RAW_PRE+"/reg.posCHM.txt",
        spec=RAW_SPEC,
        script=RAW_IO
    output:
        RAW_PRE+"/spli_reg/{chr}.posCHM.txt"
    shell:
        "{PYTHON_BIN:q} {input.script:q} split-reference --config {input.spec:q} --chrom {wildcards.chr:q} --output {output:q}"

rule generate_raw_windows:
    input:
        lengths=RAW_PRE+"/reference.lengths.tsv",
        spec=RAW_SPEC,
        regions=[CFG["raw_inputs"]["regions_bed"]] if CFG["raw_inputs"].get("regions_bed") else [],
        script=RAW_IO
    output:
        RAW_PRE+"/cor_window.bed"
    shell:
        "{PYTHON_BIN:q} {input.script:q} windows --config {input.spec:q} --output {output:q}"

rule align_raw_walks:
    input:
        query=lambda wc: RAW_PRE+"/Wpath/"+RAW_SAMPLE[wc.li]["w_name"]+".W",
        reference=RAW_PRE+"/Wpath/"+RAW_REF+".W",
        coords=RAW_PRE+"/reg.posCHM.txt",
        spec=RAW_SPEC,
        align=RAW_SCRIPTS+"/align_W.py",
        positions=RAW_SCRIPTS+"/align_W.pos.py"
    output:
        pairs=RAW_PRE+"/conti_path/{li}.pairs.tsv",
        unmatched=RAW_PRE+"/conti_path/{li}.unmatched.tsv",
        positions=RAW_PRE+"/conti_path/{li}.positions.tsv"
    params:
        name=lambda wc: RAW_SAMPLE[wc.li]["w_name"],
        work=lambda wc: RAW_PRE+"/alignment/"+wc.li,
        paths=RAW_PRE+"/Wpath/"
    threads: CFG["threads"]["preprocess_alignment"]
    resources:
        loadW=1
    run:
        import subprocess
        Path(params.work).mkdir(parents=True,exist_ok=True)
        Path(output.pairs).parent.mkdir(parents=True,exist_ok=True)
        subprocess.run([PYTHON_BIN,input.align,"--sam",params.name,"--p",params.paths,"--r",RAW_REF],cwd=params.work,check=True)
        pos=Path(params.work)/(params.name+"_REFcor.pos")
        pairs=Path(params.work)/(params.name+"_REFcor.list")
        if pairs.stat().st_size:
            subprocess.run([PYTHON_BIN,input.positions,"--sam",params.name,"--p",params.paths,"--r",RAW_REF,"--reg",input.coords,"--threads",str(threads)],cwd=params.work,check=True)
        else:
            pos.write_text("REFSAM\tREF_CHR\tREF_s\tREF_e\tSAM\tSAM_CHR\tSAM_s\tSAM_e\tQUE_REFS\tQUE_REFE\tREF_path\tSAM_path\n")
        # Stable named outputs alongside the exact filenames expected by original aggregation.
        shutil.copy2(pairs,output.pairs)
        shutil.copy2(Path(params.work)/(params.name+"_NOalign.list"),output.unmatched)
        shutil.copy2(pos,output.positions)

rule raw_alignment_names:
    input:
        lambda wc: RAW_PRE+"/conti_path/"+next(r["sample"] for r in CFG["samples"] if r["w_name"]==wc.name)+".positions.tsv"
    output:
        RAW_PRE+"/conti_path/{name}_REFcor.pos"
    wildcard_constraints:
        name="(?:"+"|".join(re.escape(r["w_name"]) for r in CFG["samples"])+")"
    run:
        shutil.copy2(input[0],output[0])

rule raw_sample_regions:
    input:
        positions=lambda wc: RAW_PRE+"/conti_path/"+RAW_SAMPLE[wc.li]["w_name"]+"_REFcor.pos",
        spec=RAW_SPEC,
        script=RAW_IO
    output:
        temp=RAW_PRE+"/Wpath/{li}/temp",
        by_chrom=[RAW_PRE+"/Wpath/{li}/"+c+".chrpsam" for c in CHROMS]
    shell:
        "{PYTHON_BIN:q} {input.script:q} regions --config {input.spec:q} --sample {wildcards.li:q}"

rule raw_split_sample_walks:
    input:
        regions=RAW_PRE+"/Wpath/{li}/{chr}.chrpsam",
        original=lambda wc: RAW_PRE+"/Wpath/"+RAW_SAMPLE[wc.li]["w_name"]+".W",
        script=RAW_SCRIPTS+"/spli_W.py"
    output:
        RAW_PRE+"/Wpath/{li}/{chr}.W"
    params:
        legacy=lambda wc: RAW_PRE+"/Wpath/"+wc.li+"/"+RAW_SAMPLE[wc.li]["w_name"]+"_"+wc.chr+".W"
    shell:
        r"""
        {PYTHON_BIN:q} {input.script:q} --i {input.original:q} --o {output:q} --c {input.regions:q}
        """

# Adapter source paths explicitly require canonical W files. Each corresponds to
# the rule above; expose them as actual tracked outputs rather than side effects.
rule raw_canonical_walks:
    input:
        RAW_PRE+"/Wpath/{li}/{chr}.W"
    output:
        RAW_PRE+"/Wpath/{li}/{name}_{chr}.W"
    wildcard_constraints:
        name="(?:"+"|".join(re.escape(r["w_name"]) for r in CFG["samples"])+")"
    run:
        if wildcards.name!=RAW_SAMPLE[wildcards.li]["w_name"]:
            raise ValueError("Sample and W genome/haplotype prefix do not match")
        shutil.copy2(input[0],output[0])

rule collect_raw_candidates:
    input:
        positions=[RAW_PRE+"/conti_path/"+r["w_name"]+"_REFcor.pos" for r in CFG["samples"]],
        walks=[RAW_PRE+"/Wpath/"+r["sample"]+"/"+r["w_name"]+"_"+c+".W" for r in CFG["samples"] for c in CHROMS],
        names=RAW_PRE+"/cor_name.bed",
        script=str(SCRIPTS/"collect_candidates.py")
    output:
        allsampos=RAW_PRE+"/conti_path/allsampos.tes",
        candidates=RAW_PRE+"/conti_path/al.can.pos",
        orientations=RAW_PRE+"/conti_path/al.can.pos.ori"
    threads: CFG["threads"]["preprocess_orientation"]
    shell:
        "{PYTHON_BIN:q} {input.script:q} --base {RAW_ROOT:q} --threads {threads}"

rule index_raw_vcf:
    input:
        vcf=CFG["raw_inputs"]["vcf"],
        spec=RAW_SPEC
    output:
        vcf=RAW_PRE+"/vcf/input.vcf.gz",
        index=RAW_PRE+"/vcf/input.vcf.gz.csi"
    shell:
        r"""
        mkdir -p $(dirname {output.vcf:q})
        {BCFTOOLS:q} view -Oz -o {output.vcf:q} {input.vcf:q}
        {BCFTOOLS:q} index -f {output.vcf:q}
        """

rule split_raw_vcf:
    input:
        vcf=RAW_PRE+"/vcf/input.vcf.gz",
        index=RAW_PRE+"/vcf/input.vcf.gz.csi"
    output:
        RAW_PRE+"/spli_vcf/{chr}/{chr}.vcf"
    params:
        contig=lambda wc: next(r["vcf_chrom"] for r in CFG["chromosomes"] if r["chrom"]==wc.chr)
    run:
        import subprocess
        out=Path(output[0]);out.parent.mkdir(parents=True,exist_ok=True)
        selected=out.with_suffix('.selected.vcf')
        mapping=out.with_suffix('.rename.tsv')
        mapping.write_text(params.contig+"\t"+wildcards.chr+"\n")
        subprocess.run([BCFTOOLS,"view","-r",params.contig,"-Ov","-o",str(selected),input.vcf],check=True)
        subprocess.run([BCFTOOLS,"annotate","--rename-chrs",str(mapping),"-Ov","-o",str(out),str(selected)],check=True)
