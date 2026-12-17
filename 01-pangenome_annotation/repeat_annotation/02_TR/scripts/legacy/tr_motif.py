"""Shared settings for native scans and sample recounting."""
import json
import os

DEFAULT_MOTIF = dict(min_motif_bp=2, max_tr_bp=10000,
                     max_edit_ratio=0.2,
                     gap_tolerance=0.3)
DEFAULT_TRF = dict(match=2, mismatch=7, indel=7, match_probability=80,
                   indel_probability=10, min_score=50, max_period=500,
                   max_tr_length_million=20)
CANDIDATE_MAX_EDIT_RATIO = 0.3
REVIEW_DISTANCE = 0.2

settings = json.loads(os.environ.get("PANVNTR_MOTIF", "{}"))
MOTIF = {**DEFAULT_MOTIF, **settings.get("motif", {})}
TRF = {**DEFAULT_TRF, **settings.get("trf", {})}
TRF_ARGS = [str(TRF[k]) for k in DEFAULT_TRF if k != "max_tr_length_million"]
TRF_ARGS.extend(["-h", "-l", str(TRF["max_tr_length_million"]), "-ngs"])


def keep_tr(motif, length_bp):
    """Shared REF, INS and Other length limits. The upper bound is exclusive."""
    return len(motif) >= MOTIF["min_motif_bp"] and 0 < length_bp < MOTIF["max_tr_bp"]


def keep_trf_hit(fields):
    # TRF reports inclusive endpoints. Column 14 holds the consensus motif.
    return keep_tr(fields[13], int(fields[1]) - int(fields[0]) + 1)


def candidate_match(motif, flanks, junction):
    """Return a contiguous match for projection, with no copy-count cutoff."""
    import edlib

    if not motif or not flanks:
        return None
    hit = edlib.align(motif, flanks, mode="HW", task="locations")
    if hit["editDistance"] > CANDIDATE_MAX_EDIT_RATIO * len(motif):
        return None

    # edlib returns inclusive coordinates. Join adjacent copies, never bridge gaps.
    runs = []
    for start, end in sorted(hit["locations"]):
        if end < start:
            continue
        if runs and start <= runs[-1][1]:
            runs[-1][1] = max(runs[-1][1], end + 1)
        else:
            runs.append([start, end + 1])
    if not runs:
        return None
    lo, hi = min(runs, key=lambda r: max(r[0] - junction, junction - r[1], 0))
    return flanks[lo:hi]


def reference_location(seq, reference, reverse, offset):
    """Return a half-open reference interval, preferring forward on ties."""
    import edlib

    if not seq or not reference:
        return None
    best = None
    for is_reverse, target in enumerate((reference, reverse)):
        result = edlib.align(seq, target, mode="HW", task="locations")
        distance = result["editDistance"]
        if distance < 0 or (best is not None and distance >= best[0]):
            continue
        # Preserve the original tie order within each strand.
        locations = result["locations"]
        for start, end in (locations if is_reverse else reversed(locations)):
            if start is None or end is None or not 0 <= start <= end:
                continue
            if is_reverse:
                start, end = len(target) - end - 1, len(target) - start - 1
            best = distance, offset + start, offset + end + 1
            break
    return best[1:] if best is not None else None
