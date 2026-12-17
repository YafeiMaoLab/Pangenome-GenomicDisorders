"""Resolve TR inputs from a completed graph preparation run."""
import json
from pathlib import Path


def resolve_settings(config, config_dir):
    cfg = dict(config)
    allowed = {"shared_output_dir", "output_dir", "tr_parameters"}
    unsupported = set(cfg) - allowed
    if unsupported:
        raise ValueError("TR inputs are inherited from preprocessing; unsupported settings: "
                         + ", ".join(sorted(unsupported)))
    for key in ("shared_output_dir", "output_dir"):
        if not cfg.get(key):
            raise ValueError(f"Set {key} in the TR configuration")
    shared = (config_dir / cfg["shared_output_dir"]).resolve()
    cfg["shared"] = str(shared)
    cfg["output"] = str((config_dir / cfg["output_dir"]).resolve())
    manifest = json.loads((shared / "graph_preprocess.json").read_text())
    raw = manifest["raw_inputs"]
    pre = shared / "preprocess/01_preproc"
    cfg.setdefault("pairwise", str(shared / "pairwise/region_pairs_by_sample"))
    cfg.setdefault("chromosomes", list(dict.fromkeys(r["chrom"] for r in manifest["sample_beds"])))
    cfg.setdefault("reference_mask", raw.get("mask") or raw.get("centromeres"))
    for key in ("assembly_fasta_dir", "reference_trf"):
        cfg.setdefault(key, raw.get(key))
    for key in ("pairwise", "assembly_fasta_dir", "reference_trf", "reference_fasta",
                "reference_mask", "sample_masks", "panel"):
        if cfg.get(key):
            cfg[key] = str((config_dir / cfg[key]).resolve())

    contigs = {}
    aliases = set()
    for line in (pre / "reference.lengths.tsv").read_text().splitlines():
        if not line.strip():
            continue
        name = line.split()[0]
        genome, hap, chrom = name.split("#", 2)
        aliases.add(f"{genome}_{hap}")
        contigs[chrom] = name
    if len(aliases) != 1:
        raise ValueError("Expected one reference haplotype in reference.lengths.tsv")
    alias = aliases.pop()
    if cfg.setdefault("reference_sample", alias) != alias:
        raise ValueError(f"Reference sample must match the graph reference {alias}")
    chroms = cfg["chromosomes"]
    if not isinstance(chroms, list) or not chroms or set(chroms) - contigs.keys():
        raise ValueError("chromosomes must be a nonempty list of graph reference chromosomes")
    cfg["reference_contigs"] = {c: contigs[c] for c in chroms}
    if not cfg.get("reference_fasta"):
        mapping = [line.split() for line in (pre / "cor_name.bed").read_text().splitlines() if line.strip()]
        matches = [row[0] for row in mapping if row[1] == alias]
        if len(matches) != 1:
            raise ValueError(f"Expected one entry for {alias} in cor_name.bed")
        if not cfg.get("assembly_fasta_dir"):
            raise ValueError("Set inputs.assembly_fasta_dir in the preprocessing configuration")
        cfg["reference_fasta"] = str(Path(cfg["assembly_fasta_dir"]) / (matches[0] + ".fa"))
    if not cfg.get("reference_trf"):
        raise ValueError("Set inputs.reference_trf in the preprocessing configuration")
    return cfg


def tr_parameters(config):
    from legacy.tr_motif import DEFAULT_MOTIF, DEFAULT_TRF

    defaults = dict(
        motif=DEFAULT_MOTIF, trf=DEFAULT_TRF,
        overlap=dict(min_fraction=0.5),
        parallel=dict(chrom_parallel=2, ref_threads=20, candidate_threads=8,
                      motif_threads=4, sample_parallel=8, sample_threads=1,
                      batch_size=config.get("batch_size", 5)),
        memory=dict(total_mb=64000, chrom_mb=16000, sample_mb=4000, other_mb=2000))
    options = config.get("tr_parameters", {})
    if not isinstance(options, dict) or options.keys() - defaults.keys():
        raise ValueError("Expected tr_parameters sections: " + ", ".join(defaults))
    result = {}
    for section, base in defaults.items():
        values = options.get(section, {})
        if not isinstance(values, dict) or values.keys() - base.keys():
            raise ValueError(f"Invalid tr_parameters.{section}. Valid keys: {', '.join(base)}")
        result[section] = {**base, **values}
        for key, v in result[section].items():
            if key in ("max_edit_ratio",
                         "gap_tolerance", "min_fraction"):
                valid = type(v) in (int, float) and 0 <= v <= 1
            else:
                valid = type(v) is int and v > 0
            if not valid:
                raise ValueError(f"Invalid tr_parameters.{section}.{key}: {v!r}")
    trf = result["trf"]
    if trf["match_probability"] not in (75, 80) or trf["indel_probability"] > 100:
        raise ValueError("TRF probabilities must be 75 or 80 (match) and 1–100 (indel)")
    if not result["motif"]["min_motif_bp"] <= trf["max_period"] <= 2000:
        raise ValueError("Require min_motif_bp <= max_period <= 2000")
    motif = result["motif"]
    if motif["max_tr_bp"] <= motif["min_motif_bp"]:
        raise ValueError("max_tr_bp must exceed min_motif_bp")
    if motif["max_edit_ratio"] == 1:
        raise ValueError("max_edit_ratio must be below 1")
    return result


def account_single_job(scheduler):
    """Snakemake 9.13.5 can return a single ready job before debiting resources."""
    from snakemake import __version__
    if __version__ != "9.13.5" or scheduler is None:
        return
    select = scheduler.job_selector

    def select_and_charge(jobs):
        available = scheduler.resources["_cores"]
        selected = select(jobs)
        if len(jobs) == 1 and selected and scheduler.resources["_cores"] == available:
            # Only this workflow's scheduler instance. Avoid double charging patched builds.
            scheduler.update_available_resources(selected)
        return selected

    scheduler.job_selector = select_and_charge
