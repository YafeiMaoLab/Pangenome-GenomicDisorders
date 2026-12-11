#!/usr/bin/env bash
set -euo pipefail
key=$1 regions=$2 add=$3 parent=$4
shift 4
: > "$add"
: > "$parent"
awk -F '\t' -v OFS='\t' -v key="$key" -v add="$add" -v parent="$parent" '
    FILENAME != ARGV[ARGC-1] {
        if ($1 != "W") next
        if ($2 "_" $3 != key || $5 !~ /^[0-9]+$/ || $6 !~ /^[0-9]+$/ || $5 >= $6) {
            print "Invalid W record in " FILENAME > "/dev/stderr"
            exit 1
        }
        full = $2 "#" $3 "#" $4
        i = ++count[full]
        starts[full,i] = $5
        ends[full,i] = $6
        contigs[full,i] = $4
        ids[full,i] = key "_" $2 "@" $3 "@" $4 "@" $5 "@" $6
        next
    }
    FNR == 1 { next }
    {
        full = $2
        if (!(full in count)) {
            # A FASTA may use a bare contig name.
            for (name in count)
                if (contigs[name,1] == $2) { full = name; break }
        }
        hit = 0
        for (i = 1; i <= count[full]; i++) {
            lo = ($3+0 > starts[full,i]+0 ? $3 : starts[full,i])
            hi = ($4+0 < ends[full,i]+0 ? $4 : ends[full,i])
            if (lo+0 < hi+0) {
                print ids[full,i], contigs[full,i], lo, hi >> add
                hit = 1
            }
        }
        if (!hit) {
            print "DUP candidate has no overlapping W: " $2 ":" $3 "-" $4 > "/dev/stderr"
            exit 1
        }
        print key, full, $3, $4 >> parent
    }
' "$@" "$regions"
