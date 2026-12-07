# purpose: fold the ambiguous-MAPQ overhangs that clustering skipped back into the
# clusters that cluster_overhangs_edlib.py already built, so each cluster's read
# count ("cluster coverage") reflects all of its supporting evidence rather than
# only the confidently-mapped subset.
#
# WHY THESE READS EXIST: IS elements carry terminal inverted repeats, so a read
# from one IR aligns about equally well to the other and bwa hands it a low MAPQ.
# overhangs.py stage 1 stamps those reads ZA=1 and stage 3 routes their clipped
# sequences into an "ambiguous" bucket (the overhangs table's bucket column)
# instead of the "left"/"right" one they would otherwise land in. They are real junction reads sidelined by a
# mapping artifact, not noise -- but their side call is exactly the thing that is
# unreliable, which is why they are held back until representatives exist to test
# them against.
#
# ANCHORING / ORIENTATION: cluster_overhangs_edlib.py compares sequences in a
# junction-first orientation, reversing side=="left" overhangs to get there (see
# its module docstring). A left overhang and a right overhang are different
# genomic sequences -- the two flanks of one insertion -- so they never belong in
# the same cluster. But if bwa put a right-IR read on the left IR, it mapped in
# the opposite orientation, and that read's true right-side overhang is
# revcomp(seq). So each ambiguous overhang is tested under TWO hypotheses:
#
#   A. the side call was right   -> compare cmp_orient(seq, called_side)
#                                   against that side's representatives
#   B. bwa picked the wrong IR   -> compare cmp_orient(revcomp(seq), other_side)
#                                   against the OTHER side's representatives
#
# Each representative is therefore compared under exactly one hypothesis. Both
# comparison sequences are built by running cmp_orient() -- the same rule
# cluster_overhangs_edlib.py applies -- over the flipped overhang, rather than by
# hand-deriving the composed transform. (reverse(revcomp(x)) collapses to
# complement(x), which is correct but reads like a bug.)
#
# SHW ARGUMENT ORDER: greedy_cluster() can pass query=candidate, target=seed
# unconditionally because its length-descending sort guarantees the candidate is
# never longer. Recruitment has no such guarantee -- a recruited overhang can be
# longer than the representative it matches. edlib's SHW ("prefix") mode puts the
# free gap at the end of TARGET only, so the shorter sequence must always be the
# query, or the longer one's tail gets charged as edits. anchored_distance()
# orders them by length for this reason.
#
# ASSIGNMENT: the representative with the lowest length-normalized edit distance
# wins, provided it is within --recruit_edit_frac. Ties across different clusters
# are left UNASSIGNED: these reads were ambiguous to begin with, and forcing a
# call would re-import the artifact this step exists to correct. Every unassigned
# read is counted by reason in the coverage table, so the drop is visible rather
# than silent.
#
# LOW-QUALITY OVERHANGS: cluster_overhangs_edlib.py also holds back confident-
# bucket overhangs that carry adapter read-through or a poly-G/C tail (see
# clean_overhang() there). They are recruited here too, alongside the ambiguous
# bucket, but by their clean junction-proximal part only: the artifact tail is
# cut off before comparison, so it can neither cost edits against a real
# representative nor match another read-through read's identical tail. A clean
# part shorter than --min_clean_len is too short to place and is left
# unassigned ("too_short"). Their side call came from a confident MAPQ, so only
# hypothesis A is tested for them; a read that is both MAPQ-ambiguous and low
# quality gets both hypotheses on its clean part. Ambiguous-bucket reads are
# cleaned the same way, so an adapter tail never decides their match either.
# held_reason records which of the two put each recruited read here, and every
# unassigned reason is prefixed with it ("low_quality:no_match").
#
# Representatives are never recomputed -- a recruited read joins an existing
# cluster and inherits its (is_element, side, cluster_id) key, so the sequences
# blast_clusters_to_ref.py queries with are unchanged.
#
# usage:
#   python recruit_ambiguous_overhangs.py \
#       --reads SRR12705059.unrecruited.parquet --groups SRR12705059.groups.parquet \
#       --overhangs overhangs/SRR12705059.parquet --sample_id SRR12705059 \
#       --output_reads clusters/SRR12705059.parquet \
#       --output_stats clusters/SRR12705059.stats.parquet --recruit_edit_frac 0.10

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import edlib
import pandas as pd

# reuse the proportional edit budget from the clustering step rather than
# restating it -- if that script's conventions change, recruitment must follow
# automatically or the two will silently disagree about what counts as the same
# cluster.
from cluster_overhangs_edlib import (add_core_args, add_low_quality_args, clean_overhang,
                                     core_matches, edit_threshold, revcomp)

# (core_len, core_max_edits, junction_jitter) -- see cluster_overhangs_edlib.core_matches;
# core_len 0 disables the junction-proximal core check
NO_CORE = (0, 0, 0)
from table_io import CLUSTER_STATS, READS, READS_CORE, read_table, write_table

# the core columns are cluster_overhangs_edlib.py's; this script appends the
# provenance columns. gather_cluster_reps() in blast_clusters_to_ref.py selects
# only the columns it names, so extra columns are inert downstream.
CORE_COLUMNS = READS_CORE
RECRUIT_COLUMNS = ["recruited", "called_side", "recruit_norm_dist", "recruit_mapq",
                   "held_reason"]

COVERAGE_COLUMNS = [
    "sample", "row_type", "is_element", "side", "cluster_id", "reason",
    "n_core", "n_recruited", "n_total",
]

# float slop when deciding whether two normalized distances are the same -- these
# are small-integer ratios, so anything this close is an exact tie in practice
TIE_EPSILON = 1e-9


def cmp_orient(seq: str, side: str) -> str:
    """Junction-first comparison orientation -- mirrors cluster_overhangs_edlib.py's
    `cmp_seq = seq[::-1] if side == "left" else seq`. Kept as a named function so
    both hypotheses below go through the identical rule."""
    return seq[::-1] if side == "left" else seq


def other_side(side: str) -> str:
    return "right" if side == "left" else "left"


def anchored_distance(a: str, b: str, max_edit_frac: float,
                      core: tuple = NO_CORE) -> float | None:
    """Length-normalized anchored edit distance between two comparison-orientation
    sequences, or None if they are further apart than max_edit_frac allows.

    The shorter sequence is always the query: SHW mode leaves a free gap at the end
    of the target only, so the longer sequence's tail beyond the shorter one is not
    penalized -- the same "anchored, not length-penalized" comparison
    greedy_cluster() relies on. edlib's k bound doubles as the max_edit_frac gate:
    over budget comes back as editDistance == -1.

    Normalizing by the query length lets representatives of different lengths
    compete fairly for the same read.

    `core` applies the same junction-proximal core check greedy_cluster() uses
    (core_matches), so a read cannot be recruited into a cluster it could not
    have joined during clustering because of a junction-proximal mismatch.
    """
    q, t = (a, b) if len(a) <= len(b) else (b, a)
    if not q:
        return None
    if not core_matches(q, t, *core):
        return None
    k = edit_threshold(len(q), max_edit_frac)
    result = edlib.align(q, t, mode="SHW", task="distance", k=k)
    if result["editDistance"] == -1:
        return None
    return result["editDistance"] / len(q)


def load_representatives(reads_df: pd.DataFrame) -> dict[str, list[dict]]:
    """One representative per (is_element, side, cluster_id), grouped by IS element
    -- the same cluster identity gather_cluster_reps() in blast_clusters_to_ref.py
    uses. Sides other than left/right are skipped defensively; after the
    cluster_overhangs_edlib.py fix they cannot appear here."""
    reps_by_is: dict[str, list[dict]] = defaultdict(list)
    if reads_df.empty:
        return reps_by_is

    unique = reads_df.drop_duplicates(subset=["is_element", "side", "cluster_id"])
    for row in unique.itertuples(index=False):
        if row.side not in ("left", "right"):
            continue
        reps_by_is[row.is_element].append({
            "is_element": row.is_element,
            "side": row.side,
            "cluster_id": row.cluster_id,
            "representative_read_id": row.representative_read_id,
            "representative_sequence": row.representative_sequence,
            "cmp_seq": cmp_orient(row.representative_sequence, row.side),
        })
    return reps_by_is


def read_held_overhangs(overhangs_path: Path, adapters, homopolymer_len: int) -> list[dict]:
    """Every overhang cluster_overhangs_edlib.py held back, one dict per overhang:
    the "ambiguous" bucket plus the low-quality overhangs of the left/right
    buckets. "seq" is replaced by the clean junction-proximal part (unchanged for
    most ambiguous reads), "held_reason" says why the read was held, and
    "flip_ok" whether hypothesis B applies. mapq is null for overhangs extracted
    before overhangs.py recorded it."""
    overhangs = read_table(overhangs_path)
    held = []
    for rec in overhangs.sort_values("is_element", kind="stable").to_dict("records"):
        ambiguous = rec["bucket"] == "ambiguous"
        clean = clean_overhang(rec["seq"], rec["side"], adapters, homopolymer_len)
        low_quality = clean != rec["seq"]
        if not (ambiguous or low_quality):
            continue  # clustered already
        rec["seq"] = clean
        rec["low_quality"] = low_quality
        rec["flip_ok"] = ambiguous
        rec["held_reason"] = "+".join(r for r, on in (("ambiguous_mapq", ambiguous),
                                                     ("low_quality", low_quality)) if on)
        held.append(rec)
    return held


def assign_one(record: dict, reps: list[dict], recruit_edit_frac: float,
               core: tuple = NO_CORE):
    """Best-matching representative for one ambiguous overhang, or (None, reason).

    Returns (rep, normalized_distance) on a clean win, or (None, "tie") /
    (None, "no_match").
    """
    seq, called = record["seq"], record["side"]
    if called not in ("left", "right"):
        return None, "bad_side"

    # hypothesis A keeps the called side; hypothesis B assumes bwa picked the
    # wrong IR, which flips both the side and the strand of the overhang. Only a
    # MAPQ-ambiguous read gets B: a confidently mapped one's side is trusted.
    cmp_by_side = {called: cmp_orient(seq, called)}
    if record.get("flip_ok", True):
        cmp_by_side[other_side(called)] = cmp_orient(revcomp(seq), other_side(called))

    best_rep, best_dist, tied = None, None, False
    for rep in reps:
        cand = cmp_by_side.get(rep["side"])
        if cand is None:
            continue
        dist = anchored_distance(cand, rep["cmp_seq"], recruit_edit_frac, core)
        if dist is None:
            continue
        if best_dist is None or dist < best_dist - TIE_EPSILON:
            best_rep, best_dist, tied = rep, dist, False
        elif abs(dist - best_dist) <= TIE_EPSILON:
            tied = True

    if best_rep is None:
        return None, "no_match"
    if tied:
        return None, "tie"
    return best_rep, best_dist


def recruit(reads_df: pd.DataFrame, ambiguous: list[dict], sample_id: str,
            recruit_edit_frac: float, min_clean_len: int = 0,
            core: tuple = NO_CORE) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Returns (augmented reads table, cluster coverage table)."""
    reps_by_is = load_representatives(reads_df)

    recruited_rows = []
    # (is_element, side, cluster_id) -> count, and (is_element, called_side, reason) -> count
    recruited_counts: Counter = Counter()
    unassigned_counts: Counter = Counter()

    for rec in ambiguous:
        held_reason = rec.get("held_reason", "ambiguous_mapq")
        if rec.get("low_quality") and len(rec["seq"]) < min_clean_len:
            rep, outcome = None, "too_short"
        else:
            reps = reps_by_is.get(rec["is_element"], [])
            rep, outcome = assign_one(rec, reps, recruit_edit_frac, core)

        if rep is None:
            unassigned_counts[(rec["is_element"], rec["side"], f"{held_reason}:{outcome}")] += 1
            continue

        # the winning cluster's full (is_element, side, cluster_id) key is what
        # this read joins -- NOT the side parsed from its own header. Writing the
        # called side next to the winner's cluster_id would invent a cluster that
        # does not exist (e.g. "IS2/left/cluster 3" when cluster 3 only exists
        # under "right"), which gather_cluster_reps() would then treat as a real
        # cluster, BLAST a second time, and classify with the wrong junction end.
        # pos/strand below stay as recorded: on a side-flipped recruit they
        # describe the wrong-end alignment, so they are provenance only. Nothing
        # downstream reads them out of the reads table.
        recruited_rows.append({
            "sample": sample_id,
            "is_element": rep["is_element"],
            "side": rep["side"],
            "read_id": rec["read_id"],
            "pos": rec["pos"],
            "strand": rec["strand"],
            "pident": rec["pident"],
            "cluster_id": rep["cluster_id"],
            "representative_read_id": rep["representative_read_id"],
            "representative_sequence": rep["representative_sequence"],
            "recruited": True,
            "called_side": rec["side"],
            "recruit_norm_dist": round(outcome, 6),
            "recruit_mapq": rec["mapq"],
            "held_reason": held_reason,
        })
        recruited_counts[(rep["is_element"], rep["side"], rep["cluster_id"])] += 1

    core = reads_df.copy()
    if core.empty:
        core = pd.DataFrame(columns=CORE_COLUMNS)
    core["recruited"] = False
    for col in ("called_side", "recruit_norm_dist", "recruit_mapq", "held_reason"):
        core[col] = None

    # concatenating an empty frame is deprecated in pandas (it changes the result
    # dtypes), and "nothing recruited" is the normal case for any sample whose
    # overhangs were extracted before overhangs.py grew the ZA tag
    if recruited_rows:
        recruited_df = pd.DataFrame(recruited_rows, columns=CORE_COLUMNS + RECRUIT_COLUMNS)
        augmented = pd.concat([core, recruited_df], ignore_index=True)
    else:
        augmented = core
    augmented = augmented[CORE_COLUMNS + RECRUIT_COLUMNS]

    coverage = build_coverage(reads_df, recruited_counts, unassigned_counts, sample_id)
    return augmented, coverage


def build_coverage(reads_df: pd.DataFrame, recruited_counts: Counter,
                   unassigned_counts: Counter, sample_id: str) -> pd.DataFrame:
    """Per-cluster coverage (n_core + n_recruited = n_total), followed by rows
    accounting for every ambiguous read that was NOT recruited."""
    rows = []

    if not reads_df.empty:
        core_counts = (
            reads_df.groupby(["is_element", "side", "cluster_id"], as_index=False)
            .agg(n_core=("read_id", "count"))
        )
        for row in core_counts.itertuples(index=False):
            key = (row.is_element, row.side, row.cluster_id)
            n_recruited = recruited_counts.get(key, 0)
            rows.append({
                "sample": sample_id, "row_type": "cluster",
                "is_element": row.is_element, "side": row.side,
                "cluster_id": row.cluster_id, "reason": "",
                "n_core": row.n_core, "n_recruited": n_recruited,
                "n_total": row.n_core + n_recruited,
            })

    for (is_element, called_side, reason), n in sorted(unassigned_counts.items()):
        rows.append({
            "sample": sample_id, "row_type": "unassigned",
            "is_element": is_element, "side": called_side,
            "cluster_id": None, "reason": reason,
            "n_core": None, "n_recruited": n, "n_total": None,
        })

    return pd.DataFrame(rows, columns=COVERAGE_COLUMNS)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reads", required=True,
                    help="cluster_overhangs_edlib.py's clustered-reads table")
    p.add_argument("--groups", required=True,
                    help="cluster_overhangs_edlib.py's per-(is_element, side) counts; "
                         "copied into --output_stats as its 'group' rows")
    p.add_argument("--overhangs", required=True,
                    help="the sample's overhangs table (its 'ambiguous' bucket is "
                         "what gets recruited)")
    p.add_argument("--sample_id", required=True)
    p.add_argument("--output_reads", required=True,
                    help="clustered-reads table with the recruited reads appended")
    p.add_argument("--output_stats", required=True,
                    help="group / cluster / unassigned counts (table_io.CLUSTER_STATS)")
    p.add_argument("--recruit_edit_frac", type=float, default=0.10,
                    help="max allowed edits as a fraction of the shorter (query) "
                         "sequence's length when matching an ambiguous overhang "
                         "to a cluster representative; defaults to the same value "
                         "as cluster_overhangs_edlib.py's primary pass")
    p.add_argument("--min_clean_len", type=int, default=20,
                    help="a low-quality overhang whose clean junction-proximal part "
                         "is shorter than this is left unassigned (too_short)")
    add_low_quality_args(p)  # must match what cluster_overhangs_edlib.py was given
    add_core_args(p)  # likewise
    args = p.parse_args()

    reads_df = read_table(args.reads, columns=CORE_COLUMNS)
    ambiguous = read_held_overhangs(Path(args.overhangs), args.adapters, args.homopolymer_len)
    n_low = sum(r["low_quality"] for r in ambiguous)
    print(f"{len(reads_df)} clustered reads in, {len(ambiguous)} held overhangs to recruit "
          f"({n_low} low quality)")

    augmented, coverage = recruit(reads_df, ambiguous, args.sample_id, args.recruit_edit_frac,
                                  args.min_clean_len,
                                  (args.core_len, args.core_max_edits, args.junction_jitter))
    write_table(augmented, args.output_reads, READS)

    groups = read_table(args.groups)
    parts = [df for df in (groups, coverage) if not df.empty]
    stats = pd.concat(parts, ignore_index=True) if parts else coverage
    write_table(stats, args.output_stats, CLUSTER_STATS)

    n_recruited = int(augmented["recruited"].sum())
    clusters = coverage[coverage["row_type"] == "cluster"]
    unassigned = coverage[coverage["row_type"] == "unassigned"]
    print(f"Recruited {n_recruited}/{len(ambiguous)} held overhangs into "
          f"{len(clusters)} clusters")
    if not unassigned.empty:
        by_reason = unassigned.groupby("reason")["n_recruited"].sum().to_dict()
        print(f"Left unassigned: {by_reason}")
    print(f"-> {args.output_reads} ({len(augmented)} total reads)")
    print(f"-> {args.output_stats}")


if __name__ == "__main__":
    main()
