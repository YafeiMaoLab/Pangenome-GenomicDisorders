"""Expose shared Pan-Preprocessing outputs under the legacy VNTR layout."""
import argparse
import csv
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("shared-output", "panel", "output"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--chromosomes", nargs="+", required=True)
    a = p.parse_args()
    root = a.shared_output.resolve(strict=True)
    pre = root / "preprocess/01_preproc"
    out = a.output.resolve()
    if out == root or out.is_relative_to(root):
        p.error("Adapter output must be outside shared-output")
    with a.panel.open() as f:
        samples = list(csv.DictReader(f, delimiter="\t"))
    mapping = {}
    for line in (pre / "cor_name.bed").read_text().splitlines():
        name, alias = line.split()[:2]
        mapping[alias] = name
    def link(dest, source):
        source = source.resolve(strict=True)
        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.is_symlink() and dest.resolve() == source:
            return
        dest.symlink_to(source)
    graph, index = out / "graph_anchor", out / "index"
    graph.mkdir(parents=True, exist_ok=True)
    link(index / "seg_db", pre / "seg_db")
    coordinates = pre / "conti_path"
    if not coordinates.is_dir():
        raise FileNotFoundError(coordinates)
    aliases = {}
    for row in samples:
        alias = row["sample"]
        shared = mapping[alias]
        legacy = row.get("legacy_sample") or alias
        aliases[alias] = legacy
        fasta = Path(row["fasta"])
        link(index / "FA" / (legacy + ".fa"), fasta)
        link(index / "FA" / (legacy + ".fa.fai"), Path(str(fasta) + ".fai"))
        for chrom in a.chromosomes:
            name = f"{alias}_{chrom}.W"
            link(index / "Wpath" / legacy / name, pre / "Wpath" / shared / name)
    (index / "cor_name.bed").write_text("".join(f"{name}\t{alias}\n" for alias, name in aliases.items()))
    for chrom in a.chromosomes:
        link(index / "spli_reg" / (chrom + ".posCHM.txt"), pre / "spli_reg" / (chrom + ".posCHM.txt"))
    paths = {}
    for chrom in a.chromosomes:
        for source in sorted((root / "graph_anchor" / chrom).glob("*.bed")):
            key = source.stem.split("@")
            if len(key) != 5 or "_" not in key[0]:
                raise ValueError(f"Unexpected shared anchor filename: {source.name}")
            prefix = key[0]
            # Legacy filenames repeat the genome: <genome>_<hap>_<genome>@<hap>@...
            marker = "_" + key[1] + "_"
            length = (len(prefix) - len(marker)) // 2
            genome = prefix[:length]
            alias = genome + "_" + key[1] if prefix == genome + marker + genome else None
            if alias not in aliases:
                continue
            region = source.stem[len(alias) + 1:]
            if source.name in paths and paths[source.name][2].resolve() != source.resolve():
                raise ValueError(f"Path appears under multiple graph chromosomes: {region}")
            paths[source.name] = alias, region, source
    if set(aliases) != {sample for sample, _, _ in paths.values()}:
        raise ValueError("One or more panel samples have no shared anchors in the selected chromosomes")
    tmp = graph / "paths.tsv.tmp"
    with tmp.open("w") as f:
        f.write("sample\tregion\tbed\n")
        for name, (sample, region, source) in paths.items():
            link(graph / name, source)
            print(sample, region, name, sep="\t", file=f)
    tmp.replace(graph / "paths.tsv")


if __name__ == "__main__":
    main()
