"""Generate reference windows using the original bedtools and start+1 convention."""
import argparse
from pathlib import Path
import subprocess
import tempfile


def generate_windows(lengths, output, size=1000, step=500, chromosomes=None,
                     regions=None, prefix=None):
    for label, value in (("window_size", size), ("window_step", step)):
        if not isinstance(value, int) or isinstance(value, bool) or value < 1:
            raise ValueError(label + " must be a positive integer")
    selected = set(chromosomes) if chromosomes is not None else None
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="windows_") as tmp:
        normalized = Path(tmp) / "source.tsv"
        with Path(regions or lengths).open() as source, normalized.open("w") as dest:
            seen = set()
            for line in source:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.split()
                chrom = fields[0].rsplit("#", 1)[-1]
                if selected is not None and chrom not in selected:
                    continue
                if prefix and not fields[0].startswith(prefix):
                    fields[0] = prefix + chrom
                dest.write("\t".join(fields) + "\n")
                seen.add(chrom)
        if selected is not None and selected - seen:
            raise ValueError("No reference intervals for: " + ", ".join(sorted(selected - seen)))
        command = ["bedtools", "makewindows", "-b" if regions else "-g", str(normalized),
                   "-w", str(size), "-s", str(step)]
        temporary = Path(tmp) / "windows.bed"
        with temporary.open("w") as handle:
            process = subprocess.Popen(command, stdout=subprocess.PIPE, text=True)
            try:
                for line in process.stdout:
                    chrom, start, end = line.split()[:3]
                    handle.write(f"{chrom}\t{int(start) + 1}\t{end}\n")
            finally:
                process.stdout.close()
            if process.wait():
                raise RuntimeError("bedtools makewindows failed")
        with temporary.open("rb") as source, output.open("wb") as dest:
            import shutil
            shutil.copyfileobj(source, dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lengths", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--window-size", type=int, default=1000)
    parser.add_argument("--window-step", type=int, default=500)
    parser.add_argument("--chromosomes", nargs="+")
    args = parser.parse_args()
    generate_windows(args.lengths, args.output, args.window_size, args.window_step, args.chromosomes)


if __name__ == "__main__":
    main()
