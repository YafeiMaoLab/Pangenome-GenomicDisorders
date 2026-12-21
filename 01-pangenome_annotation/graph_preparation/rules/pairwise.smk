PAIR_OUT = Path(OUT) / "pairwise"
PAIR_SCRIPTS = PACKAGE / "scripts/pairwise"
PAIR_CHROMS = CHROMS
PAIR_REGIONS = PRE + "/conti_path/al.can.pos"
PAIR_ANCHOR = OUT + "/graph_anchor/{chr}"
PAIR_CHUNK = 1000000
PAIR_CC = "cc"

rule pairwise_inputs:
    input: str(PAIR_OUT / "pairwise.complete.json")

rule build_pair_program:
    input: str(PAIR_SCRIPTS / "{program}.c")
    output: str(PAIR_OUT / "bin/{program}")
    wildcard_constraints: program="find_region_pairs|merge_region_pair_coords"
    shell: "{PAIR_CC:q} -O3 -std=gnu11 {input:q} -o {output:q}"

rule find_region_pairs:
    input:
        program=str(PAIR_OUT/"bin/find_region_pairs"),
        regions=PAIR_REGIONS,
        anchors=lambda w: PAIR_ANCHOR.format(chr=w.chr)
    output: str(PAIR_OUT/"chrom/{chr}.region_pairs.tsv")
    params: tmp=str(PAIR_OUT/"chrom")
    shell: "{input.program:q} {input.regions:q} {input.anchors:q} {wildcards.chr:q} {output:q} {params.tmp:q} {PAIR_CHUNK} 100"

rule merge_region_pair_coords:
    input:
        program=str(PAIR_OUT/"bin/merge_region_pair_coords"),
        pairs=str(PAIR_OUT/"chrom/{chr}.region_pairs.tsv"),
        anchors=lambda w: PAIR_ANCHOR.format(chr=w.chr)
    output: str(PAIR_OUT/"chrom/{chr}.region_pairs.coords.tsv")
    params: tmp=str(PAIR_OUT/"chrom")
    shell: "{input.program:q} {input.pairs:q} {input.anchors:q} {output:q} {params.tmp:q} {PAIR_CHUNK}"

rule split_directional_pairs:
    input:
        table=expand(str(PAIR_OUT/"chrom/{chr}.region_pairs.coords.tsv"),chr=PAIR_CHROMS),
        script=str(PAIR_SCRIPTS/"split_pairs.sh")
    output: directory(str(PAIR_OUT/"region_pairs_by_sample"))
    shell: "bash {input.script:q} {output:q} {input.table:q}"

rule complete_pairwise:
    input: str(PAIR_OUT/"region_pairs_by_sample")
    output: str(PAIR_OUT/"pairwise.complete.json")
    run:
        import json
        files = sorted(p.name for p in Path(input[0]).glob("*.tsv"))
        Path(output[0]).write_text(json.dumps({"samples": files}, indent=2)+"\n")
