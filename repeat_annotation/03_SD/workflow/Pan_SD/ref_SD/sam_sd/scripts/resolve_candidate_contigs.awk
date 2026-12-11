BEGIN { FS = OFS = "\t" }
FILENAME == ARGV[1] {
    full[$1] = 1
    short = $1
    sub(/^.*#/, "", short)
    alias[short] = $1
    count[short]++
    next
}
{
    contig = $4
    if (!(contig in full)) {
        if (count[contig] != 1) {
            print "Missing or ambiguous candidate contig: " contig > "/dev/stderr"
            failed = 1
            next
        }
        contig = alias[contig]
    }
    print $1, $2, $3, contig, $5, $6
}
END { exit failed }
