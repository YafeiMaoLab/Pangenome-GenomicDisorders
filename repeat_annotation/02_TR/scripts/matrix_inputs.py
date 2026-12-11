"""Prepare the per-class catalogs and sample-call manifests for matrix assembly."""
import csv
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
KINDS = ("REF", "Other", "INS")
META = ("TR_id", "TR_type", "ref_chrom", "ref_start", "ref_end", "INS_ids",
        "motif", "motif_source_samples", "anchor_source_sample", "source_start", "source_end")
CALL = ("TR_id", "status", "CN", "contig", "match_start", "match_end", "window_start", "window_end")


def rows(path):
    csv.field_size_limit(sys.maxsize)
    with Path(path).open(newline="") as reader:
        yield from csv.DictReader(reader, delimiter="\t")


def write(path, fields, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(records)
    temporary.replace(path)


def candidate_rows(source, chroms, kind):
    for chrom in chroms:
        path = source / kind / chrom / ("catalog.tsv" if kind == "Other" else "catalog/catalog.tsv")
        for row in rows(path):
            if kind == "Other":
                yield (row["locus_id"], kind, row["ref_chrom"], row["ref_start"], row["ref_end"],
                       ".", row["unified_motif"], ".", ".", ".", ".")
            else:
                yield (row["locus_id"], kind, chrom, ".", ".", row["ins_ids"] or ".",
                       row["motif"], ".", row["source_sample"], row["source_start"], row["source_end"])


def matrix_inputs(scratch, flow, native_ref, panel_path, samples, candidates, recount, chroms, cohort, kinds=KINDS):
    ref, = [sample for sample, row in samples.items() if row["role"] == "reference"]
    python = sys.executable

    def run(*command, **kwargs):
        subprocess.run([str(x) for x in command], check=True, **kwargs)

    if "REF" in kinds and native_ref:
        ref_dir = scratch / "imported_ref"
        run(python, ROOT / "import_ref.py", "--matrix", native_ref["matrix"], "--legacy-root", native_ref["root"],
            "--panel", panel_path, "--output", ref_dir, "--chromosomes", *chroms)
        ref_catalog = str(ref_dir / "catalog.tsv")
    elif "REF" in kinds:
        ref_catalog = flow["ref_catalog"]
    inputs = dict(REF=dict(catalog=ref_catalog)) if "REF" in kinds else {}
    for kind in kinds:
        directory = scratch / kind
        directory.mkdir(exist_ok=True)
        if kind != "REF":
            catalog = directory / "catalog.tsv"
            write(catalog, META, candidate_rows(candidates, chroms, kind))
            inputs[kind] = dict(catalog=str(catalog))
        manifests = []
        for sample, row in samples.items():
            if kind == "REF":
                calls = ((ref_dir / (sample + ".tsv")) if native_ref else Path(row["ref_calls"])).resolve(strict=True)
            else:
                calls = directory / (sample + ".tsv")
                native = []
                for chrom in chroms:
                    if kind == "Other" and sample == ref:
                        native.append(candidates / kind / chrom / "reference.tsv")
                    else:
                        path = recount / kind / cohort / chrom / (sample + ".tsv")
                        if kind == "INS":
                            catalog = candidates / "INS" / chrom / "catalog/catalog.tsv"
                            if not catalog.stat().st_size:
                                continue
                        native.append(path)
                if native:
                    temporary = calls.with_suffix(".tmp")
                    with temporary.open("w") as stream:
                        run(python, ROOT / "normalize_recount.py", "--sample", sample,
                            "--window-coordinates", "bed", *native, stdout=stream)
                    temporary.replace(calls)
                else:
                    write(calls, CALL, [])
            manifests.append((sample, calls, Path(row["mask"]).resolve(strict=True),
                              Path(row["graph"]).resolve(strict=True)))
        sheet = directory / "samples.tsv"
        write(sheet, ("sample", "calls", "mask", "graph"), manifests)
        inputs[kind]["samples"] = str(sheet)
    return inputs


