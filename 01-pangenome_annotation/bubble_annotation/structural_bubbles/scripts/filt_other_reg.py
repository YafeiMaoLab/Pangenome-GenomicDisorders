import sys
from collections import defaultdict

def main():
    intervals = []
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        chrom = parts[0]
        s = int(parts[1])
        e = int(parts[2])
        anno = parts[3]
        intervals.append((chrom, s, e, anno))

    chrom_dict = defaultdict(list)
    for item in intervals:
        chrom_dict[item[0]].append(item)

    out = []
    for chrom, ivs in chrom_dict.items():
        ivs_sorted = sorted(ivs, key=lambda x: (x[1], -x[2]))
        keep = []
        max_end = -1
        for iv in ivs_sorted:
            c, s, e, a = iv
            if e > max_end:
                keep.append(iv)
                max_end = e
        out.extend(keep)

    for row in out:
        print(f"{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}")

if __name__ == "__main__":
    main()