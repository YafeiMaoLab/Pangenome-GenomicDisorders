import sys

MAX_BP = 1_000_000


def filter_sdr(source, passed, excluded):
    excluded.write(b"CHROM\tPOS\tID\tREF_LEN\tALT_LEN\n")
    count = 0
    for line in source:
        if line.startswith(b"#"):
            passed.write(line)
            continue
        chrom, pos, name, ref, alt, _ = line.split(b"\t", 5)
        sizes = len(ref), max(map(len, alt.split(b",")))
        if max(sizes) > MAX_BP:
            excluded.write(b"%s\t%s\t%s\t%d\t%d\n" % (chrom, pos, name, *sizes))
            count += 1
        else:
            passed.write(line)
    return count


if __name__ == "__main__":
    with open(sys.argv[1], "rb") as src, open(sys.argv[2], "wb") as dst, open(sys.argv[3], "wb") as log:
        print("SDRs excluded above 1 Mb:", filter_sdr(src, dst, log))
