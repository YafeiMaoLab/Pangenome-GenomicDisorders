"""Interface to the common graph-preparation workflow; no analysis algorithms."""
import importlib.util
import json
from pathlib import Path
import subprocess
import yaml


def load_shared_spec(configfile, workflow):
    configfile, workflow = Path(configfile).resolve(), Path(workflow).resolve()
    spec = importlib.util.spec_from_file_location("apg_shared_configuration", workflow.parent / "scripts/configuration.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    raw = yaml.safe_load(configfile.read_text())
    cfg = module.load_config(raw, configfile.parent, workflow.parent)
    sources = [str(configfile), str(workflow), *module.source_files(cfg)]
    for folder in ("scripts", "rules", "vendor"):
        sources.extend(str(p) for p in (workflow.parent / folder).rglob("*")
                       if p.is_file() and p.suffix in (".py", ".smk", ".sh", ".c"))
    return cfg, sorted(set(sources))


def shared_products(cfg):
    root = Path(cfg["output_dir"])
    pre = root / "preprocess/01_preproc"
    products = [root / "graph_preprocess.json", root / "preprocess/raw_config.json",
                pre / "reference.lengths.tsv", pre / "cor_name.bed",
                pre / "conti_path/al.can.pos.ori"]
    for sample in cfg["samples"]:
        products.append(Path(sample["regions"]))
        for chrom in cfg["chromosomes"]:
            products.append(Path(sample["w_path"].format(chrom=chrom["chrom"])))
    for chrom in cfg["chromosomes"]:
        products.extend([Path(chrom["ref_nodes"]), Path(chrom["vcf"])])
        products.extend(pre / "spli_vcf" / chrom["chrom"] / name
                        for name in ("geno.vcf", "reg.vcf", "reg.vcfcor", "headern"))
    return list(dict.fromkeys(str(p) for p in products))


def run_shared(configfile, workflow, output_dir, target, cores, logfile,
               executable="snakemake", env=None, extra_args=()):
    work = Path(output_dir) / ".workflow"
    work.mkdir(parents=True, exist_ok=True)
    logfile = Path(logfile)
    logfile.parent.mkdir(parents=True, exist_ok=True)
    command = [executable, "-s", str(workflow), target, "--configfile", str(configfile),
               "--cores", str(cores), "--rerun-incomplete", *extra_args]
    with logfile.open("w") as log:
        subprocess.run(command, cwd=work, env=env, stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    manifest = Path(output_dir) / "graph_preprocess.json"
    if not json.loads(manifest.read_text()).get("coordinate_root"):
        raise ValueError("Shared preprocessing manifest lacks coordinate_root")
