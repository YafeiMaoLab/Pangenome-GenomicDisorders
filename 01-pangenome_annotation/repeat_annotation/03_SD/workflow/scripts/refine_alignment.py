"""Re-align each PAF hit within its own two intervals once."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from pathlib import Path
import subprocess
import sys
import tempfile


def fasta(path):
    records = {}
    name = None
    with open(path, "rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode()
                records[name] = bytearray()
            elif line.strip():
                if name is None:
                    raise ValueError(f"Expected FASTA in {path}")
                records[name].extend(line.strip())
    return records


def bounds(row):
    return (row[0], int(row[2]), int(row[3]), row[5], int(row[7]), int(row[8]))


def lift(child, parent):
    """PAF query coordinates are forward even for reverse-strand hits."""
    result = child.copy()
    for i in (0, 5):
        start, end = map(int, child[i+2:i+4])
        offset, limit = map(int, parent[i+2:i+4])
        if (child[i] != parent[i] or int(child[i+1]) != limit-offset
                or not 0 <= start < end <= limit-offset):
            raise ValueError(f"Invalid local PAF interval: {child[:12]}")
        result[i+1:i+4] = [parent[i+1], str(offset+start), str(offset+end)]
    return result


def alignment_score(row):
    return next((int(tag[5:]) for tag in row[12:] if tag.startswith("AS:i:")),
                int(row[9]) if len(row) > 9 else 0)


def distinct_hits(children):
    """Retain the best representative of near-duplicate alignments."""
    kept = []
    for hit in sorted(children, key=alignment_score, reverse=True):
        if not any(
            all(
                hit[i] == other[i]
                and 5 * (min(int(hit[i+3]), int(other[i+3])) -
                         max(int(hit[i+2]), int(other[i+2])))
                >= 4 * max(int(hit[i+3]) - int(hit[i+2]),
                           int(other[i+3]) - int(other[i+2]))
                for i in (0, 5)
            )
            for other in kept
        ):
            kept.append(hit)
    return kept


def refine_once(initial, realign, workers=1):
    parents = {}
    for hit in initial:
        key = bounds(hit)
        if key not in parents or alignment_score(hit) > alignment_score(parents[key]):
            parents[key] = hit

    def refine_if_unequal(hit):
        _, a_start, a_end, _, b_start, b_end = bounds(hit)
        a_length, b_length = a_end - a_start, b_end - b_start
        if 5 * min(a_length, b_length) >= 4 * max(a_length, b_length):
            return None
        return realign(hit)

    refined = {}
    empty = 0
    executor = ThreadPoolExecutor(workers) if workers > 1 else nullcontext()
    with executor as pool:
        results = pool.map(refine_if_unequal, parents.values()) if pool else map(refine_if_unequal, parents.values())
        for parent, children in zip(parents.values(), results):
            if children is None:
                hits = [parent]
            elif children:
                hits = distinct_hits([lift(child, parent) for child in children])
            else:
                empty += 1
                hits = [parent]
            for hit in hits:
                key = bounds(hit), hit[4]
                if key not in refined or alignment_score(hit) > alignment_score(refined[key]):
                    refined[key] = hit
    if empty:
        print(f"SD refinement: retained {empty} intervals with no local hit", file=sys.stderr)
    return list(refined.values())


def align(tool, target_path, query_path, options):
    targets, queries = fasta(target_path), fasta(query_path)
    if not targets or not queries:
        raise ValueError("Empty FASTA input to SD alignment")
    with tempfile.TemporaryDirectory(prefix="sd-realign-") as work:

        # Keep all chains for the initial search. Local refinement uses
        # standard minimap2 chain selection within the candidate intervals.
        local_options = [option for option in options
                         if not (Path(tool).name == "minimap2" and option == "-P")]
        if Path(tool).name == "minimap2" and "-s" in local_options:
            local_options[local_options.index("-s") + 1] = "1000"
        workers = 1
        if "-t" in local_options:
            index = local_options.index("-t") + 1
            workers = max(1, int(local_options[index]))
            local_options[index] = "1"

        def run(t, q, directory, local=False):
            target = Path(directory) / "target.fa"
            query = Path(directory) / "query.fa"
            for path, records in ((target, t), (query, q)):
                with path.open("wb") as f:
                    for name, seq in records.items():
                        f.write(b">" + name.encode() + b"\n" + seq + b"\n")
            result = subprocess.run([tool, *(local_options if local else options), str(target), str(query)],
                                    stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE if local else None, text=True)
            if result.returncode:
                raise RuntimeError(f"{tool} failed ({result.returncode}): {result.stderr or ''}")
            return [line.split("\t") for line in result.stdout.splitlines() if line]

        def realign(row):
            q, a, b, t, c, d = bounds(row)
            with tempfile.TemporaryDirectory(dir=work) as directory:
                return run({t: targets[t][c:d]}, {q: queries[q][a:b]}, directory, local=True)

        return refine_once(run(targets, queries, work), realign, workers)


if __name__ == "__main__":
    tool, target, query, *options = sys.argv[1:]
    for row in align(tool, target, query, options):
        print("\t".join(row))

