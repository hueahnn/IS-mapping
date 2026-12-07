# purpose: cluster overhang reads within each (is_element, side) group using a
# position-anchored edit distance instead of CD-HIT's percent-identity/alignment
# approach -- replaces both the cd-hit-est loop and combine_cdhit_clusters.py's
# combine step in one script, producing the clustered-reads table directly.
#
# ANCHORING: overhangs.py writes side=="left" overhangs as the read's LEADING
# soft-clip (seq[:left_clip]) -- the junction-adjacent base sits at the END of the
# string; index 0 is the distal end, which drifts read-to-read purely because
# soft-clip length varies with read length. side=="right" overhangs are the
# opposite (seq[len(seq)-right_clip:]) -- the junction-adjacent base is already at
# index 0. For two overhangs to be comparable over a shared genomic window
# regardless of length, comparison must anchor at the junction end for BOTH
# sides -- so left-side sequences are reversed before comparison (and reversed
# back for output: representative_sequence always stores the original forward
# orientation, matching combine_cdhit_clusters.py's existing convention).
#
# ALGORITHM: within each (is_element, side) group, sort sequences by
# (comparison-orientation) length descending. Take the longest unclustered
# sequence (with the core check on: the longest whose junction-proximal core is
# shared by another read -- see greedy_cluster) as a new cluster's
# representative/seed. Compare every other unclustered sequence to it with
# edlib's SHW ("prefix") alignment mode -- query=the shorter of the two,
# target=the longer -- which computes edit distance anchored at the shared start
# (the junction end, post-reversal) with a free gap at the END of target only,
# so the longer one's extra tail is never penalized. This is the "anchored,
# not length-penalized" comparison the CD-HIT replacement is meant to provide --
# unlike global Levenshtein (or the tool `starcode`), a 200bp vs 20bp pair
# doesn't cost >=180 just from the length gap. Any candidate within
# max_edit_frac * len(shorter) edits joins the cluster and is removed from the
# pool; repeat with the next seed until the pool is empty.
#
# MERGE PASS: greedy clustering is path-dependent -- a true single junction can
# fragment into more than one cluster depending on which read happened to seed
# first. After the primary pass, the SAME algorithm re-runs over just the
# resulting cluster representatives (far fewer sequences) with a looser
# max-edit-fraction (--merge_edit_frac), merging clusters whose representatives
# still fall within that looser threshold. --min_cluster_size is applied AFTER
# the merge pass, so merging gets a chance to rescue clusters that would
# otherwise look like noise (mirrors combine_cdhit_clusters.py's singleton-drop
# convention, generalized to a configurable minimum).
#
# JUNCTION-PROXIMAL CORE: plain edit distance weights every position equally,
# but bases next to the junction are the ones every read covers (and, on the
# right side, the furthest from the error-prone 3' read end), so they should be
# held to a stricter standard than the distal tail. Every membership test
# (primary pass, merge pass, and recruitment in recruit_ambiguous_overhangs.py)
# therefore also requires the first --core_len bp to match within
# --core_max_edits -- a two-tier, step-function position weighting. The first
# --junction_jitter bp are exempt and the core may slide by +/- that much, so a
# soft-clip boundary shifted by the aligner doesn't split a junction. See
# core_matches(). --core_len 0 restores the old single-threshold behavior.
#
# usage:
#   python cluster_overhangs_edlib.py overhangs/SRR12705059.parquet \
#       --sample_id SRR12705059 --reads out/SRR12705059.reads.parquet \
#       --groups out/SRR12705059.groups.parquet \
#       --max_edit_frac 0.10 --merge_edit_frac 0.15 --min_cluster_size 2 \
#       --core_len 20 --core_max_edits 1 --junction_jitter 6

import argparse
import re
from collections import Counter
from pathlib import Path

import edlib
import pandas as pd

from table_io import CLUSTER_STATS, READS, READS_CORE, read_table, write_table

# the trailing mapq field is captured as a named group rather than matched and
# discarded, so recruit_ambiguous_overhangs.py can record how ambiguous each
# recruited read was. parse_header() therefore returns an extra "mapq" key
# (None on pre-ZA headers, which have no mapq field); nothing here consumes it
# -- reads_rows below is built from explicitly named keys -- so it is inert for
# clustering.
# same shape as combine_cdhit_clusters.py's HEADER_RE, but tolerant of the
# trailing "|mapq:{int}" field the current overhangs.py appends (that regex
# is anchored with $ right after pident and would fail to match real headers)
HEADER_RE = re.compile(
    r"^(?P<sample>[^|]+)\|(?P<read_id>[^|]+)\|(?P<is_element>[^|]+)"
    r"\|pos:(?P<pos>[^|]+)\|side:(?P<side>[^|]+)\|strand:(?P<strand>[+-])"
    r"\|pident:(?P<pident>[\d.]+)(?:\|mapq:(?P<mapq>\d+))?$"
)


def parse_header(header: str) -> dict:
    """Split one overhangs.py-style fasta header into its component fields."""
    m = HEADER_RE.match(header)
    if not m:
        raise ValueError(f"unrecognized fasta header: {header!r}")
    fields = m.groupdict()
    fields["pident"] = float(fields["pident"])
    return fields


def read_fasta(fasta_path: Path) -> list[dict]:
    """Parse one manifest-listed overhang FASTA into a list of per-read dicts
    (header fields + "seq" in original, forward orientation)."""
    records = []
    header = None
    seq_chunks: list[str] = []

    def flush():
        if header is None:
            return
        fields = parse_header(header)
        fields["seq"] = "".join(seq_chunks)
        records.append(fields)

    with open(fasta_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                header = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)
        flush()
    return records


_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

# LOW-QUALITY OVERHANGS: on a fragment shorter than the read, the read runs past
# the insert into the library adapter, and on two-colour (NextSeq/NovaSeq)
# instruments the "no signal" cycles after that are called as long poly-G runs.
# Both sit at the read's 3' end, so in an overhang they are always DISTAL to the
# junction: the junction-proximal stretch before them is real flank. They are
# not caught by base quality (poly-G from dark cycles is often called at high
# Q), so they are detected by sequence. Defaults: the Nextera/Tn5 mosaic end
# (what these libraries carry) and the TruSeq adapter start.
DEFAULT_ADAPTERS = ("CTGTCTCTTATACACATCT", "AGATCGGAAGAGC")
DEFAULT_HOMOPOLYMER_LEN = 10


def revcomp(seq: str) -> str:
    """Reverse complement. overhangs.py's stage -1 filter guarantees pure ACGT,
    and str.translate passes anything else through unchanged."""
    return seq.translate(_COMPLEMENT)[::-1]


def clean_overhang(seq: str, side: str, adapters=DEFAULT_ADAPTERS,
                   homopolymer_len: int = DEFAULT_HOMOPOLYMER_LEN) -> str:
    """The junction-proximal part of an overhang, cut before the first adapter
    or G/C homopolymer run; the overhang unchanged if it has neither.

    A right overhang is the read's trailing clip, so on a forward-mapped read it
    already runs junction -> read 3' end, and read-through shows up as the
    adapter in its sequencing orientation. A left overhang ends at the junction,
    and the only way read-through reaches it is a reverse-mapped read, which bwa
    stores reverse-complemented -- so revcomp(left) puts it in that same
    junction-first, adapter-forward orientation and one search covers both.
    """
    jf = seq if side == "right" else revcomp(seq)
    cut = len(jf)
    for adapter in adapters:
        # infix search allowing ~1 edit per 10bp: read-through copies carry
        # sequencing errors too, and an adapter starting right at the junction
        # can lose its first base into the IS alignment
        hit = edlib.align(adapter, jf, mode="HW", task="locations", k=len(adapter) // 10)
        if hit["editDistance"] != -1:
            cut = min(cut, min(start for start, _ in hit["locations"]))
    if homopolymer_len:
        m = re.search(f"G{{{homopolymer_len},}}|C{{{homopolymer_len},}}", jf)
        if m:
            cut = min(cut, m.start())
    return seq[:cut] if side == "right" else seq[len(seq) - cut:]


def add_low_quality_args(p: argparse.ArgumentParser) -> None:
    """--adapters / --homopolymer_len, shared with recruit_ambiguous_overhangs.py
    so both scripts flag exactly the same overhangs."""
    p.add_argument("--adapters", nargs="*", default=list(DEFAULT_ADAPTERS),
                    help="adapter sequences (read orientation) marking read-through; "
                         "an overhang is cut before the first one found")
    p.add_argument("--homopolymer_len", type=int, default=DEFAULT_HOMOPOLYMER_LEN,
                    help="a G or C run at least this long marks a low-quality tail "
                         "(0 disables)")


DEFAULT_CORE_LEN = 20
DEFAULT_CORE_MAX_EDITS = 1
DEFAULT_JUNCTION_JITTER = 6


def add_core_args(p: argparse.ArgumentParser) -> None:
    """--core_len / --core_max_edits / --junction_jitter, shared with
    recruit_ambiguous_overhangs.py so clustering and recruitment apply the same
    junction-proximal constraint (see core_matches)."""
    p.add_argument("--core_len", type=int, default=DEFAULT_CORE_LEN,
                    help="length (bp) of the junction-proximal core that must match "
                         "more strictly than the full overhang (0 disables)")
    p.add_argument("--core_max_edits", type=int, default=DEFAULT_CORE_MAX_EDITS,
                    help="max edits allowed inside the core")
    p.add_argument("--junction_jitter", type=int, default=DEFAULT_JUNCTION_JITTER,
                    help="bp at the junction end excluded from the core, and the "
                         "+/- shift the core may slide by, to tolerate the aligner "
                         "moving the soft-clip boundary by a base or two")


def core_matches(query: str, target: str, core_len: int, core_max_edits: int,
                 junction_jitter: int) -> bool:
    """Junction-proximal core check -- a step-function position weighting on top
    of the full-length edit-distance threshold.

    Both sequences are in comparison orientation (junction end at index 0). The
    core is query[jitter : jitter + core_len]; it must align within
    core_max_edits somewhere in target[: core_len + 2 * jitter] (edlib HW mode:
    free gaps at both ends of that window). Skipping the first `jitter` bases and
    letting the core slide by up to +/- jitter means a soft-clip boundary that
    moved by a base or two -- clean_overhang notes the aligner can absorb the
    first overhang base into the IS alignment -- does not fail the core; that
    shift still costs its edit in the full-length check, as before.

    Passes trivially when core_len <= 0 (disabled) or the query has no bases past
    the jitter zone.
    """
    if core_len <= 0:
        return True
    core = query[junction_jitter: junction_jitter + core_len]
    if not core:
        return True
    window = target[: core_len + 2 * junction_jitter]
    result = edlib.align(core, window, mode="HW", task="distance", k=core_max_edits)
    return result["editDistance"] != -1


def edit_threshold(query_len: int, max_edit_frac: float) -> int:
    """Max allowed edits for a query of this length -- proportional rather than
    a fixed count, since overhangs span ~5bp-220bp+ in this pipeline (overhangs.py's
    min_clip_len floor is 5bp, no ceiling) and a fixed count would be nonsensically
    strict on long overhangs / meaninglessly loose on short ones."""
    return max(1, round(query_len * max_edit_frac))


def greedy_cluster(records: list[dict], max_edit_frac: float, core_len: int = 0,
                   core_max_edits: int = DEFAULT_CORE_MAX_EDITS,
                   junction_jitter: int = DEFAULT_JUNCTION_JITTER) -> list[list[dict]]:
    """
    records: each must carry a "cmp_seq" key -- the comparison-orientation
    sequence (already reversed for side=="left" by the caller).

    A candidate joins a seed only if it passes BOTH the junction-proximal core
    check (core_matches; skipped when core_len <= 0) and the full-length
    max_edit_frac threshold.

    SEED CHOICE: with the core check on, the seed is the longest remaining read
    whose core (first junction_jitter + core_len bp) is shared by at least one
    other read in the group, falling back to the longest read when none is. A
    read's own sequencing error inside the core would otherwise be charged
    against every candidate, so a candidate with one error of its own would sit
    2 core edits away and be split off. Random errors rarely repeat, so a shared
    core is almost always the true one. A member can therefore be longer than
    its seed, so each comparison uses the shorter sequence as the SHW query (as
    recruit_ambiguous_overhangs.anchored_distance does); with the core check off
    the seed is always the longest read and nothing changes.

    Returns a list of clusters, each a list of member record dicts with the
    cluster's representative/seed first (clusters[i][0]).
    """
    pool = sorted(records, key=lambda r: (-len(r["cmp_seq"]), r["read_id"]))
    key_len = junction_jitter + core_len if core_len > 0 else 0
    support = Counter(r["cmp_seq"][:key_len] for r in pool
                      if key_len and len(r["cmp_seq"]) >= key_len)
    clusters = []
    while pool:
        idx = next((i for i, r in enumerate(pool)
                    if len(r["cmp_seq"]) >= key_len > 0
                    and support[r["cmp_seq"][:key_len]] >= 2), 0)
        seed = pool.pop(idx)
        members = [seed]
        still = []
        for cand in pool:
            q, t = ((cand["cmp_seq"], seed["cmp_seq"]) if len(cand["cmp_seq"]) <= len(seed["cmp_seq"])
                    else (seed["cmp_seq"], cand["cmp_seq"]))
            joined = core_matches(q, t, core_len, core_max_edits, junction_jitter)
            if joined:
                k = edit_threshold(len(q), max_edit_frac)
                joined = edlib.align(q, t, mode="SHW", task="distance", k=k)["editDistance"] != -1
            (members if joined else still).append(cand)
        clusters.append(members)
        pool = still
    return clusters


def merge_clusters(clusters: list[list[dict]], merge_edit_frac: float, core_len: int = 0,
                   core_max_edits: int = DEFAULT_CORE_MAX_EDITS,
                   junction_jitter: int = DEFAULT_JUNCTION_JITTER) -> list[list[dict]]:
    """Second pass: re-cluster just the representatives (clusters[i][0]) with a
    looser threshold, to rescue path-dependent fragmentation from the greedy
    primary pass -- representatives are far fewer than raw reads, so this stays
    cheap even though it's the same O(n^2)-shaped algorithm. The core check is
    NOT loosened here: merge_edit_frac relaxes only the full-length threshold, so
    two clusters whose junction-proximal cores differ stay separate."""
    if len(clusters) <= 1:
        return clusters

    reps = [c[0] for c in clusters]
    rep_clusters = greedy_cluster(reps, merge_edit_frac, core_len, core_max_edits,
                                  junction_jitter)

    rep_id_to_cluster_idx = {id(c[0]): i for i, c in enumerate(clusters)}

    merged = []
    for rep_group in rep_clusters:
        surviving_rep = rep_group[0]  # the merged group's seed (greedy_cluster puts it first)
        combined_members = []
        for rep_record in rep_group:
            orig_idx = rep_id_to_cluster_idx[id(rep_record)]
            combined_members.extend(clusters[orig_idx])
        combined_members.sort(key=lambda r: r is not surviving_rep)  # surviving rep first
        merged.append(combined_members)
    return merged


def cluster_sample(overhangs_path: Path, reads_path: Path, groups_path: Path,
                    sample_id: str, max_edit_frac: float, merge_edit_frac: float,
                    min_cluster_size: int, adapters=DEFAULT_ADAPTERS,
                    homopolymer_len: int = DEFAULT_HOMOPOLYMER_LEN,
                    core_len: int = DEFAULT_CORE_LEN,
                    core_max_edits: int = DEFAULT_CORE_MAX_EDITS,
                    junction_jitter: int = DEFAULT_JUNCTION_JITTER) -> None:
    overhangs = read_table(overhangs_path)

    reads_rows = []
    group_rows = []

    # Skip overhangs.py's "ambiguous" bucket instead of clustering it. This loop
    # used to process every bucket, which was wrong three ways: (1) the bucket
    # mixes left- and right-clipped reads, but the cmp_seq rule below would
    # treat them all as right-side, so the left ones were compared in the wrong
    # orientation; (2) the resulting side=="ambiguous" rows reach
    # blast_clusters_to_ref.py, where compute_junction_position() raises
    # ValueError on any side that is not left/right; (3) those reads are now
    # recruited into real clusters by recruit_ambiguous_overhangs.py, so
    # clustering them here as well would double-count them in every cluster
    # coverage figure.
    held = overhangs[~overhangs["bucket"].isin(["left", "right"])]
    for (is_element, bucket), grp in held.groupby(["is_element", "bucket"], sort=False):
        print(f"{is_element} {bucket}: skipped ({len(grp)} reads held for recruitment)")

    # Low-quality overhangs (adapter read-through / poly-G, see clean_overhang)
    # are held back the same way. Clustered as-is, their artifact tails either
    # seed clusters of their own (every read-through read shares the same
    # adapter + poly-G, so they cluster with each other across junctions) or,
    # as the longest sequence in a group, become the representative that gets
    # BLASTed. recruit_ambiguous_overhangs.py re-derives the same flag and
    # recruits their clean junction-proximal part instead.
    confident = overhangs[overhangs["bucket"].isin(["left", "right"])]
    for (is_element, side), grp in confident.groupby(["is_element", "bucket"], sort=False):
        low_quality = [clean_overhang(s, side, adapters, homopolymer_len) != s for s in grp["seq"]]
        n_low = sum(low_quality)
        if n_low:
            print(f"{is_element} {side}: {n_low} low-quality overhangs held for recruitment")
            grp = grp[[not x for x in low_quality]]
        if grp.empty:
            continue
        records = grp.to_dict("records")
        for r in records:
            r["cmp_seq"] = r["seq"][::-1] if side == "left" else r["seq"]

        core = (core_len, core_max_edits, junction_jitter)
        clusters = greedy_cluster(records, max_edit_frac, *core)
        clusters = merge_clusters(clusters, merge_edit_frac, *core)
        clusters = [c for c in clusters if len(c) >= min_cluster_size]

        for cluster_id, members in enumerate(clusters):
            seed = members[0]
            for m in members:
                reads_rows.append({
                    "sample": sample_id,
                    "is_element": is_element,
                    "side": side,
                    "read_id": m["read_id"],
                    "pos": m["pos"],
                    "strand": m["strand"],
                    "pident": m["pident"],
                    "cluster_id": cluster_id,
                    "representative_read_id": seed["read_id"],
                    "representative_sequence": seed["seq"],  # forward orientation
                })

        group_rows.append({
            "sample": sample_id, "row_type": "group",
            "is_element": is_element, "side": side,
            "n_in": len(records), "n_clusters": len(clusters),
        })
        print(f"{is_element} {side}: {len(records)} reads -> {len(clusters)} clusters "
              f"(min size {min_cluster_size})")

    reads_df = pd.DataFrame(reads_rows, columns=READS_CORE)
    write_table(reads_df, reads_path, READS)
    print(f"-> {reads_path} ({len(reads_df)} total reads)")

    write_table(pd.DataFrame(group_rows, columns=["sample", "row_type", "is_element", "side",
                                                  "n_in", "n_clusters"]),
                groups_path, CLUSTER_STATS)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("overhangs",
                    help="the sample's overhangs table, overhangs/{sample}.parquet "
                         "(overhang_table.py output)")
    p.add_argument("--sample_id", required=True)
    p.add_argument("--reads", required=True,
                    help="where to write the clustered-reads table (.parquet)")
    p.add_argument("--groups", required=True,
                    help="where to write the per-(is_element, side) counts "
                         "(.parquet, CLUSTER_STATS 'group' rows)")
    p.add_argument("--max_edit_frac", type=float, default=0.10,
                    help="max allowed edits as a fraction of the shorter (query) "
                         "sequence's length, for the primary clustering pass")
    p.add_argument("--merge_edit_frac", type=float, default=0.15,
                    help="looser max-edit-fraction used for the representative "
                         "merge pass (rescues path-dependent fragmentation from "
                         "the greedy primary pass)")
    p.add_argument("--min_cluster_size", type=int, default=2,
                    help="drop clusters with fewer than this many member reads, "
                         "applied AFTER the merge pass")
    add_low_quality_args(p)
    add_core_args(p)
    args = p.parse_args()

    cluster_sample(
        Path(args.overhangs), Path(args.reads), Path(args.groups), args.sample_id,
        args.max_edit_frac, args.merge_edit_frac, args.min_cluster_size,
        args.adapters, args.homopolymer_len,
        args.core_len, args.core_max_edits, args.junction_jitter,
    )
