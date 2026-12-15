"""Equivalent incremental coverage for the legacy overlap filter."""


def test_intersect(intervals):
    covered = set(range(intervals[0][0], intervals[0][1] + 1))
    retained = [intervals[0]]
    for start, end in intervals[1:]:
        positions = range(start, end + 1)
        overlap = sum(position in covered for position in positions)
        if overlap / len(positions) >= 0.7:
            continue
        covered.update(positions)
        retained.append((start, end))
    return retained


def iterative_expander(legacy_expand):
    """Preserve depth-first legacy order, without unused alignment CIGARs."""
    functions = legacy_expand.__globals__
    from functools import lru_cache
    @lru_cache(maxsize=4096)
    def cached_locations(motif,seq):
        return functions['edlib'].align(motif,seq,mode='HW',task='locations')

    def expand(result_dict, motif, ref, interval, infector, alllenlist, molis):
        pending = [interval]
        while pending:
            start, end = pending.pop()
            seq = ref[start:end + 1].upper()
            result = (cached_locations(motif,seq) if len(motif)+len(seq)<=512 else
                      functions['edlib'].align(motif,seq,mode='HW',task='locations'))
            locations = result['locations']
            subseq = seq[locations[0][0]:locations[0][1] + 1]
            if functions['motif_sim'](subseq, molis) > infector:
                continue
            locations = functions['test_intersect'](locations)
            intervals = [(start + lo, start + hi) for lo, hi in locations]
            alllenlist.append(intervals)
            for lo, hi in intervals:
                result_dict[ref[lo:hi + 1]].append((lo, hi))
            gaps = functions['find_non_continuous_intervals'](start, end, intervals, len(motif))
            pending.extend(reversed(gaps))
    return expand
