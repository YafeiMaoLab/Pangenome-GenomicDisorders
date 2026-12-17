import os
import re
import json
import shutil
import shlex

OUT = CFG["output_dir"]
WORK = OUT + "/work"
base_dir = WORK + "/"
PRE_DIR = WORK + "/01_preproc"
BUB_DIR = WORK + "/02_index_construction/bub"
REFINE_DIR = WORK + "/02_index_construction/bub_refine"
STAGED = staged_files(CFG)
PREPARED = OUT + "/effective_config.json"
CHROMS = [r["chrom"] for r in CFG["chromosomes"]]
SAMPLES = [r["sample"] for r in CFG["samples"]]
SAMPLE_INFO = {r["sample"]:r for r in CFG["samples"]}
lines = SAMPLES
refname = next(r["sample"] for r in CFG["samples"] if r["role"]=="reference")
GRAPH_REF = CFG["reference"]["name"]
REF_HAP = CFG["reference"]["haplotype"]
REF_PANSN = GRAPH_REF + "#" + REF_HAP
REF_AT = GRAPH_REF + "@" + REF_HAP + "@"
GFAB_FILE = WORK + "/graph/graph.gfab"
BUB_SCRIPT = str(PACKAGE / "vendor/bub")
PROCESS_SCRIPT = BUB_SCRIPT + "/process_bubble"
PYTHON_BIN = CFG["execution"]["python"]
RSCRIPT_BIN = CFG["execution"]["Rscript"]
GFABASE_BIN = CFG["execution"]["gfabase"]
CAN_FILE = STAGED["candidates"]
cen_mask = STAGED["centromeres"]
P = CFG["parameters"]
FILTER_F = P["main_edge_frequency"]
MAIN_SMALL_F = P["main_small_frequency"]
MAIN_SPLIT_F = P["main_split_frequency"]
MAIN_LARGE_F = P["main_large_frequency"]
BLOCK_F = P["block_frequency"]
BLOCK_SIZE = P["block_size"]
PATH_MERGE = P["path_merge"]
REFINE_C = P["bubble_refine_c"]
HIGH_FREQ_P = P["high_frequency_p"]
PATH_THREADS = CFG["threads"]["paths"]
FILTER_THREADS = CFG["threads"]["filter"]
STAGE3_THREADS = CFG["threads"]["downstream"]
BUCKET_CHROMS = set(CFG["bucket_chromosomes"])
STAGED_W = {(s["sample"],c):str(Path(PRE_DIR)/"Wpath"/s["sample"]/(s["w_name"]+"_"+c+".W")) for s in CFG["samples"] for c in CHROMS}
BRANCHES = ["main", "refine"] if CFG["refine"]["enabled"] else ["main"]

# Namespaced aliases keep the original ERROR.AL refinement calls readable.
repair_base_dir = base_dir
repair_sam_list = STAGED["samples"]
repair_refname = GRAPH_REF
repair_GFAB_FILE = GFAB_FILE
repair_cen_mask = cen_mask
repair_BUB_SCRIPT = BUB_SCRIPT
repair_LEGACY = str(SCRIPTS)
repair_EDGE_FILTER = str(SCRIPTS/"filter_low_frequency_edges.py")
repair_EXPAND_GFA = str(SCRIPTS/"expand_filtered_gfa.sh")
repair_REPAIR_SUBREGION = str(SCRIPTS/"repair_subregion.py")
repair_FILTER_F = P["refine_edge_frequency"]
REFINE_SMALL_F = P["refine_small_frequency"]
REFINE_SPLIT_F = P["refine_split_frequency"]
REFINE_LARGE_F = P["refine_large_frequency"]
repair_REPAIR_THREADS = CFG["threads"]["refine"]
repair_CHROMS = CHROMS
repair_lines = SAMPLES
repair_REPAIR_REGIONS = set()
repair_REPAIR = REFINE_DIR
repair_MAIN = BUB_DIR

shell.executable("/bin/bash")
# Legacy Python scripts invoke python/gfabase/bedtools as subprocesses. Resolve all
# configured tool directories consistently, rather than patching their algorithms.
tool_dirs = [str(Path(GFABASE_BIN).parent)] if os.path.isabs(GFABASE_BIN) else []
if tool_dirs:
    os.environ["PATH"] = os.pathsep.join(dict.fromkeys(tool_dirs)) + os.pathsep + os.environ.get("PATH", "")

wildcard_constraints:
    chr="(?:" + "|".join(re.escape(c) for c in CHROMS) + ")",
    li="(?:" + "|".join(re.escape(s) for s in SAMPLES) + ")",
    branch="(?:" + "|".join(BRANCHES) + ")"
