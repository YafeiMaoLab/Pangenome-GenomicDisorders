"""SD-owned reference windows; keep the original legacy output layout."""
from generate_windows import generate_windows
from bubble_preprocess import write_windows

SD_WINDOW_CONFIG = C["parameters"]
SD_WINDOW_CHROMS = list((C.get("shared_preprocess") or C.get("bubble_preprocess") or
                        DISCOVERY["config"])["chromosomes"])
SD_WINDOW_PRE = Path(DISCOVERY["config"]["candi_dir"]) / "01_preproc"
SD_WINDOW_LENGTHS = (str(SHARED_PRE / "reference.lengths.tsv") if (C.get("shared_preprocess") or C.get("shared_preprocess_config") or C.get("shared_output_dir"))
                     else C["reference_lengths"])
if SD_WINDOW_PRE.resolve() == Path(SD_WINDOW_LENGTHS).resolve().parent:
    raise ValueError("SD candi_dir must be a separate writable directory, not the shared preprocessing root")
SD_WINDOW_READY = str(SD_WINDOW_PRE / "spli_win/split.OK")
SD_WINDOW_OUTPUTS = [str(SD_WINDOW_PRE / "spli_win" / f"{chrom}_cor_window.bed")
                     for chrom in SD_WINDOW_CHROMS]
BUBBLE_SIM_INPUTS = list(dict.fromkeys(BUBBLE_SIM_INPUTS + [SD_WINDOW_READY]))
BUBBLE_FILES = list(dict.fromkeys(BUBBLE_FILES + [SD_WINDOW_READY]))

rule sd_reference_windows:
    input:
        lengths=SD_WINDOW_LENGTHS,
        ready=[SHARED_READY] if (C.get("shared_preprocess") or C.get("shared_preprocess_config") or C.get("shared_output_dir")) else [],
        code=str(HERE / "workflow/scripts/generate_windows.py"),
        split_code=str(HERE / "workflow/scripts/bubble_preprocess.py")
    output:
        combined=str(SD_WINDOW_PRE / "cor_window.bed"),
        split=SD_WINDOW_OUTPUTS,
        marker=SD_WINDOW_READY
    params:
        size=SD_WINDOW_CONFIG["window_size"],
        step=SD_WINDOW_CONFIG["window_step"],
        chromosomes=SD_WINDOW_CHROMS
    run:
        from tempfile import TemporaryDirectory
        (SD_WINDOW_PRE / "spli_win").mkdir(parents=True, exist_ok=True)
        # Replace old local symlinks rather than writing through to shared inputs.
        for filename in [output.combined, *output.split, output.marker]:
            if Path(filename).is_symlink():
                Path(filename).unlink()
        with TemporaryDirectory() as tmp:
            windows = Path(tmp) / "windows.bed"
            generate_windows(input.lengths, windows, params.size, params.step, params.chromosomes)
            write_windows({chrom: windows for chrom in params.chromosomes},
                          dict(zip(params.chromosomes, output.split)), output.combined, output.marker)
