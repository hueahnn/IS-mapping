# purpose: BLAST overhang-cluster representative sequences (overhang clusters
# from scripts/overhangs.py, clustered by either scripts/cluster_overhangs_edlib.py
# then recruit_ambiguous_overhangs.py -- the clustered-reads table this script
# consumes) against the masked (IS-excised)
# E. coli reference genomes, and determine whether the IS-element insertion
# each overhang came from actually DISRUPTED a gene.
#
# An overhang read has two ends, and only one is biologically meaningful for
# that question: the end immediately adjacent to the real IS-insertion
# junction. The other end just extends away into flanking host DNA and says
# nothing about where the transposon landed. So classification here is a
# single-point check at the junction-adjacent end (determined by `side`), not
# a whole-aligned-span overlap check -- a hit whose span merely brushes past a
# gene, without the junction-relevant end actually landing inside it, is not a
# disruption.
#
# Which end is junction-adjacent (traced in scripts/overhangs.py's
# extract_overhangs_from_bam, STAGE 3): for side=="left" the LAST base of the
# written overhang is junction-adjacent (its aligned/IS-anchored portion
# follows the clip in the read); for side=="right" the FIRST base is
# junction-adjacent (the aligned portion precedes the clip). This holds
# regardless of read mapping strand, since pysam already normalizes
# query_sequence/cigartuples to reference-forward order before overhangs.py
# ever slices anything, and neither clustering script (cd-hit-est nor
# cluster_overhangs_edlib.py) revcomps a cluster's stored representative
# sequence -- so this orientation survives untouched into the BLAST query here.
#
# In BLAST tabular output, qstart<=qend always, and sstart<->qstart /
# send<->qend positionally correspond regardless of subject strand (verified
# empirically with a tiny synthetic BLAST db before relying on it here). So:
# for side=="left" the junction-adjacent genomic position is `send`; for
# side=="right" it's `sstart`.
#
# input: one or more clustered-reads tables (clusters/{sample}.parquet,
# table_io.READS). A "cluster" here is the unit (sample, is_element, side,
# cluster_id); clusters under min_cluster_size never appear in that table, so
# every cluster this script sees has >= min_cluster_size member reads.
#
# output: one long-format table (table_io.HITS, every IS element of every input
# sample together), one row per (cluster, ref_genome) hit that passed
# the identity/coverage thresholds, plus one row per cluster with no passing hit
# in any of the 6 genomes (ref_genome/hit fields left empty, hit_type="no_hit").
# A cluster can therefore appear on multiple rows if its rep sequence hits more
# than one reference genome -- this is intentional (the flanking sequence isn't
# guaranteed to sit at the same locus, or exist at all, across the 6 assemblies).
# hit_type is "protein_coding" (junction point falls inside a CDS -- a plausible
# gene disruption), "intergenic" (junction point falls outside every CDS, OR the
# alignment didn't reliably reach the junction-relevant end -- conservatively
# treated the same as "not a disruption" rather than a separate uncertain
# state), or "no_hit". A junction point landing in 2+ overlapping/nested CDS
# produces one row per CDS (gene_rank 1, 2, ...), ranked by distance from that
# CDS's start codon (closest first), since an insertion near the start of a
# gene truncates more of it and is likely more deleterious. gene_offset (bp
# from the start codon) and gene_length are reported alongside so the ranking
# can be checked or redone on relative position.
#
# usage:
#   python blast_clusters_to_ref.py \
#       --reads /n/scratch/.../clusters/SRR8275060.parquet /n/scratch/.../clusters/SRR8456430.parquet ... \
#       --blastdb /home/hua575/baymlab/mapping/ref_genomes/blastdb/ecoli_masked_combined \
#       --ref_genomes_dir /home/hua575/baymlab/mapping/ref_genomes/ecoli \
#       --accessions GCA_000005845.2 ... --output clusters_blasted.parquet

import argparse
import subprocess
import sys
from bisect import bisect_right
from pathlib import Path

import pandas as pd
from Bio import SeqIO

from table_io import HITS, read_table, write_table

BLASTN_BIN = "/home/hua575/miniconda3/envs/blast/bin/blastn"

# Pairing-aware hit selection (see select_hits). MAX_PAIR_GAP must match
# pairing/add_pairing_column.py's --max-gap, or this script places overhangs to
# satisfy a pairing rule the pairing step then disagrees with -- the Snakefile
# defines it once and passes it to both.
DEFAULT_MAX_PAIR_GAP = 50
# how many alternative loci per (cluster, genome) stay in play for pairing
DEFAULT_MAX_CANDIDATES = 10
# an alternative locus is only considered if its bitscore is at least this
# fraction of the cluster's best in that genome -- the "balance" knob between
# alignment quality and pairing proximity. 1.0 keeps only best-scoring hits
# (plus exact ties), which reproduces the old best-hit-only behaviour.
DEFAULT_MIN_SCORE_FRAC = 0.90

BLAST_OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore qlen slen sstrand"
)
BLAST_COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen", "sstrand",
]

# a hit must clear both of these to count as "the cluster landed here" rather
# than a spurious short/low-identity match
MIN_PIDENT = 95.0
MIN_QCOV = 0.90

# max bp an HSP may fall short of the overhang's true junction-adjacent end
# and still be trusted for gene-disruption/intergenic classification -- an
# HSP can clear MIN_QCOV overall while still stopping short specifically at
# the one end that matters (see compute_junction_position). 0 = the alignment
# must reach the exact junction-adjacent base, no slack, for maximum
# confidence that a "protein_coding" call is a real insertion event.
JUNCTION_TOLERANCE_BP = 0


# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# 0. estimated sequencing coverage, for the coverage_fraction column
#
# coverage_fraction = n_seqs / est_coverage, where
#     est_coverage = total_bases / genome_size
#
# i.e. how much read support a cluster has relative to how deeply the sample
# was sequenced. It approximates the fraction of the population carrying that
# insertion -- ~1 means fixed in the sample, well under 1 means a
# subpopulation. Treat it as a strong relative measure rather than a calibrated
# allele frequency: a junction only yields an overhang when a read overlaps it
# by at least overhangs.py's --min_clip_len, so the expected value for a fixed
# insertion sits slightly below 1 rather than exactly at it.
#
# total_bases is summed straight off the FASTQs by the Snakefile's read_stats
# rule, which has to run before remove_fastqs deletes them -- it is not
# recoverable later, since the BAM holds only IS-mapped reads. Summing bases
# rather than multiplying n_reads by a nominal read length is the same quantity
# by definition and stays exact when reads are variable-length after trimming.
#
# genome_size is the per-sample ATB assembly length (see
# scripts/build_genome_size_table.py for why a fixed E. coli constant is not
# good enough). Both inputs are optional: without them the two columns are
# still written, but empty, so the output schema does not depend on them.
# ---------------------------------------------------------------------------

def load_est_coverage(read_stats_paths, genome_sizes_path) -> dict:
    """sample -> est_coverage (total_bases / genome_size), for samples where
    both numbers are known."""
    if not read_stats_paths or not genome_sizes_path:
        return {}

    sizes = {}
    gs = pd.read_csv(genome_sizes_path, sep="\t", dtype={"run_accession": str})
    for run, size in zip(gs["run_accession"], gs["genome_size"]):
        if pd.notna(run) and pd.notna(size) and float(size) > 0:
            sizes[str(run)] = float(size)

    est = {}
    for path in read_stats_paths:
        df = pd.read_csv(path, sep="\t", dtype={"sample": str})
        for sample, total_bases in zip(df["sample"], df["total_bases"]):
            sample = str(sample)
            genome_size = sizes.get(sample)
            if genome_size is None or pd.isna(total_bases):
                continue
            est[sample] = float(total_bases) / genome_size
    return est


# ---------------------------------------------------------------------------
# 1. gather cluster representatives from the clustered-reads tables
# ---------------------------------------------------------------------------

def gather_cluster_reps(reads_paths: list[Path]) -> pd.DataFrame:
    """
    One row per (sample, is_element, side, cluster_id): its representative
    sequence and how many member reads it has.
    """
    rows = []
    for reads_path in reads_paths:
        df = read_table(reads_path, columns=["sample", "is_element", "side", "cluster_id",
                                             "read_id", "representative_sequence"])
        if df.empty:
            continue
        grouped = df.groupby(
            ["sample", "is_element", "side", "cluster_id"], as_index=False
        ).agg(
            n_seqs=("read_id", "count"),
            rep_seq=("representative_sequence", "first"),
        )
        rows.append(grouped)

    if not rows:
        return pd.DataFrame(
            columns=["sample", "is_element", "side", "cluster_id", "n_seqs", "rep_seq"]
        )

    clusters = pd.concat(rows, ignore_index=True)
    clusters["cluster_key"] = (
        clusters["sample"] + "__" + clusters["is_element"] + "__"
        + clusters["side"] + "__cluster" + clusters["cluster_id"].astype(str)
    )
    return clusters


def write_query_fasta(clusters: pd.DataFrame, fasta_path: Path) -> None:
    with open(fasta_path, "w") as fh:
        for _, row in clusters.iterrows():
            fh.write(f">{row['cluster_key']}\n{row['rep_seq']}\n")


# ---------------------------------------------------------------------------
# 2. CDS interval lookup per reference genome, built from the masked gbff
#    (masked, so coordinates match what we're BLASTing against)
# ---------------------------------------------------------------------------

def load_cds_intervals(ref_genomes_dir: Path, accessions: list[str], gbff_suffix: str = "no_IS") -> dict:
    """
    Returns {accession: {contig_id: (starts, ends, strands, genes, max_end)}}.
    All lists sorted by start. max_end[i] is the running max of ends[0..i],
    which lets genes_at_point's backward scan stop as soon as it's provably
    impossible for any earlier-starting CDS to still contain the query point.
    Gene label falls back product -> locus_tag when /gene is absent (bakta
    only sets /gene for named genes; most CDSs only carry /product).

    gbff_suffix: matches the masked-genome variant the --blastdb was built
    from, e.g. "no_IS" (masking.py's original annotation-based excision) or
    "no_IS_v2" (masking.py's ISfinder-BLAST-based excision) -- reads
    {ref_genomes_dir}/{acc}/{acc}_{gbff_suffix}.gbff.
    """
    intervals = {}
    for acc in accessions:
        gbff_path = ref_genomes_dir / acc / f"{acc}_{gbff_suffix}.gbff"
        per_contig = {}
        for record in SeqIO.parse(gbff_path, "genbank"):
            starts, ends, strands, genes = [], [], [], []
            for feature in record.features:
                if feature.type != "CDS":
                    continue
                # an origin-spanning CDS (join(...end, 1..n)) comes out of
                # masking.py as one interval covering the whole circular
                # contig, which would make every point on it "protein_coding"
                # -- skipped until masking.py carries compound locations
                # through (e.g. MnmG in GCA_002966755.1_no_IS_v2.gbff). Linear
                # draft contigs are exempt: a partial CDS (<1..>n) can
                # legitimately cover a short contig end to end.
                if (record.annotations.get("topology") == "circular"
                        and feature.location.start == 0
                        and feature.location.end == len(record.seq)):
                    print(f"WARNING: skipping whole-contig CDS "
                          f"{feature.qualifiers.get('locus_tag', ['?'])[0]} on {acc} {record.id}",
                          file=sys.stderr)
                    continue
                starts.append(int(feature.location.start))
                ends.append(int(feature.location.end))
                strands.append("+" if feature.location.strand == 1 else "-")
                gene = feature.qualifiers.get("gene", [None])[0]
                if not gene:
                    gene = feature.qualifiers.get("product", [None])[0]
                if not gene:
                    gene = feature.qualifiers.get("locus_tag", ["unnamed_CDS"])[0]
                genes.append(gene)

            order = sorted(range(len(starts)), key=lambda i: starts[i])
            starts = [starts[i] for i in order]
            ends = [ends[i] for i in order]
            strands = [strands[i] for i in order]
            genes = [genes[i] for i in order]

            max_end = []
            running = float("-inf")
            for e in ends:
                running = max(running, e)
                max_end.append(running)

            per_contig[record.id] = (starts, ends, strands, genes, max_end)
        intervals[acc] = per_contig
    return intervals


def genes_at_point(intervals: dict, accession: str, contig_id: str,
                    point0: int) -> list[tuple[str, int, int]]:
    """
    point0: 0-indexed genomic coordinate of the single junction-adjacent base
    (see compute_junction_position) -- a POINT-containment lookup, not a
    span-overlap one. Callers must not pass a (start, end) range here.

    Returns (gene, offset, length) for EVERY CDS whose half-open [start, end)
    interval contains point0, where offset = bp from the CDS's start codon to
    point0 (strand-aware: a "-" strand CDS starts at its highest coordinate)
    and length = CDS span. Empty list if point0 falls inside no CDS on this
    contig.

    Ranked by offset ascending: when overlapping ORFs are both struck, the
    one hit closest to its beginning comes first, as an insertion there
    truncates more of the protein and is likely more deleterious. Ties (e.g.
    two CDSs sharing a start codon): shorter CDS first, since point0 then
    sits proportionally further into the longer one; then gene name.
    """
    contig_intervals = intervals.get(accession, {}).get(contig_id)
    if not contig_intervals or not contig_intervals[0]:
        return []

    starts, ends, strands, genes, max_end = contig_intervals
    # candidates: any CDS whose start is before or at our point
    idx = bisect_right(starts, point0)
    candidates = []
    for i in range(idx - 1, -1, -1):
        if max_end[i] <= point0:
            # no CDS at or before i can possibly contain point0 anymore
            break
        if starts[i] <= point0 < ends[i]:
            offset = point0 - starts[i] if strands[i] == "+" else ends[i] - 1 - point0
            candidates.append((genes[i], offset, ends[i] - starts[i]))

    candidates.sort(key=lambda c: (c[1], c[2], c[0]))
    return candidates


def compute_junction_position(h: pd.Series, side: str,
                               tolerance_bp: int = JUNCTION_TOLERANCE_BP) -> tuple[int, bool]:
    """
    h: one row of the `hits` DataFrame (has qstart/qend/qlen/sstart/send from
    BLAST_OUTFMT). side: the cluster's "left" or "right".

    Returns (junction_pos0, reach_ok):
      junction_pos0 -- 0-indexed genomic coordinate, in the matched contig's
        coordinate space, of the single junction-adjacent query base (see
        module docstring for the side->end and qstart/qend<->sstart/send
        correspondence this relies on -- verified empirically, not just
        assumed from BLAST documentation).
      reach_ok -- True iff the alignment actually extends to within
        `tolerance_bp` of the overhang's true junction-adjacent end. Passing
        the overall MIN_QCOV filter does NOT guarantee this: an HSP can lose
        disproportionate coverage right at one end (e.g. a mismatch-dense
        stretch at the true junction gets clipped by blastn) while still
        covering >=90% of the query overall.
    """
    if side == "left":
        junction_pos0 = int(h["send"]) - 1
        reach_ok = (int(h["qlen"]) - int(h["qend"])) <= tolerance_bp
    elif side == "right":
        junction_pos0 = int(h["sstart"]) - 1
        reach_ok = (int(h["qstart"]) - 1) <= tolerance_bp
    else:
        raise ValueError(f"unexpected side value: {side!r}")
    return junction_pos0, reach_ok


# ---------------------------------------------------------------------------
# 3. run blastn, keep best hit per (cluster, genome)
# ---------------------------------------------------------------------------

def run_blast(query_fasta: Path, blastdb: str, threads: int = 8) -> pd.DataFrame:
    cmd = [
        BLASTN_BIN, "-task", "blastn",
        "-query", str(query_fasta),
        "-db", blastdb,
        "-outfmt", BLAST_OUTFMT,
        "-num_threads", str(threads),
        "-evalue", "1e-10",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"blastn failed:\n{result.stderr}")

    from io import StringIO
    if not result.stdout.strip():
        return pd.DataFrame(columns=BLAST_COLUMNS)
    df = pd.read_csv(StringIO(result.stdout), sep="\t", names=BLAST_COLUMNS)
    return df


def restrict_to_own_assembly(blast_df: pd.DataFrame, clusters: pd.DataFrame,
                             accessions: list[str]) -> pd.DataFrame:
    """For a sample whose own assembly is one of the reference genomes (its
    sample name is one of --accessions), keep only hits to that assembly. Its
    flanks are by definition in its own genome, while a hit to another sample's
    assembly or a public reference only says where a similar sequence sits in a
    different strain -- and for an unrelated species (Brigham-2/4 are not E.
    coli) it is noise. Samples with no assembly of their own keep every hit.
    sseqid is "{accession}__{contig}" (see candidate_hits_per_genome)."""
    if blast_df.empty:
        return blast_df
    own = set(accessions)
    sample = blast_df["qseqid"].map(dict(zip(clusters["cluster_key"], clusters["sample"])))
    ref = blast_df["sseqid"].str.split("__", n=1).str[0]
    keep = ~sample.isin(own) | (ref == sample)
    restricted = sorted(set(sample[sample.isin(own)]))
    if restricted:
        print(f"  own-assembly only for {', '.join(restricted)}: "
              f"dropped {int((~keep).sum())} HSPs to other references")
    return blast_df[keep]


# best_hit_per_genome() used to collapse straight to the single highest-bitscore
# hit per (cluster, genome). That decision was made with no knowledge of where
# the partner overhang landed, which breaks down in repetitive regions: the left
# overhang's best hit can sit on one copy of a repeat and the right overhang's on
# another, so a real insertion never pairs. It is now split in two -- collect
# candidate loci, then choose among them jointly. Same ISMapper idea (its
# `bedtools closest` pairs flanks by proximity rather than by best alignment),
# adapted to BLAST hits of one representative sequence per cluster.
# NOTE: the output contract is UNCHANGED -- still at most one row per
# (qseqid, ref_genome), which assemble_table and the downstream pairing step
# both depend on.

def candidate_hits_per_genome(blast_df: pd.DataFrame, clusters: pd.DataFrame,
                               max_candidates: int = DEFAULT_MAX_CANDIDATES,
                               min_score_frac: float = DEFAULT_MIN_SCORE_FRAC) -> pd.DataFrame:
    """Split sseqid into (ref_genome, contig), filter by identity/coverage, and
    keep up to max_candidates plausible loci per (qseqid, ref_genome) instead of
    only the best one.

    Adds the columns select_hits() needs:
      side           -- the cluster's left/right, joined from `clusters`
      junction_pos0  -- 0-indexed junction-adjacent genomic coordinate
      reach_ok       -- whether the HSP actually reaches that end
      score_frac     -- bitscore / this cluster's best bitscore in this genome

    Candidates are deduplicated by junction position first: blastn readily emits
    several overlapping HSPs at one locus, and without this they would consume
    the max_candidates budget and crowd out the genuinely distinct repeat copy
    this function exists to keep in play.
    """
    empty_cols = ["ref_genome", "contig", "side", "junction_pos0", "reach_ok", "score_frac"]
    if blast_df.empty:
        return blast_df.assign(**{c: [] for c in empty_cols})

    df = blast_df.copy()
    df[["ref_genome", "contig"]] = df["sseqid"].str.split("__", n=1, expand=True)
    df["qcov"] = df["length"] / df["qlen"]
    df = df[(df["pident"] >= MIN_PIDENT) & (df["qcov"] >= MIN_QCOV)]

    side_by_key = dict(zip(clusters["cluster_key"], clusters["side"]))
    df["side"] = df["qseqid"].map(side_by_key)
    df = df[df["side"].isin(("left", "right"))]
    if df.empty:
        return df.assign(**{c: [] for c in ("junction_pos0", "reach_ok", "score_frac")})

    junctions = [compute_junction_position(h, h["side"]) for _, h in df.iterrows()]
    df["junction_pos0"] = [j for j, _ in junctions]
    df["reach_ok"] = [r for _, r in junctions]

    # fully deterministic order -- ties are exactly the repeat case this is
    # meant to handle, so "whichever row pandas saw first" is not good enough
    df = df.sort_values(["bitscore", "evalue", "sstart"], ascending=[False, True, True])
    df = df.drop_duplicates(subset=["qseqid", "ref_genome", "contig", "junction_pos0"],
                            keep="first")

    best = df.groupby(["qseqid", "ref_genome"])["bitscore"].transform("max")
    df["score_frac"] = df["bitscore"] / best
    df = df[df["score_frac"] >= min_score_frac]

    df = df.groupby(["qseqid", "ref_genome"], sort=False).head(max_candidates)
    return df.reset_index(drop=True)


def select_hits(candidates: pd.DataFrame, clusters: pd.DataFrame,
                 max_gap: float = DEFAULT_MAX_PAIR_GAP) -> pd.DataFrame:
    """Choose one locus per (qseqid, ref_genome), preferring placements that let
    a left and a right overhang of the same IS element sit at the same junction.

    Two passes:

      1. Pairing. Every cross-side candidate pair within one
         (sample, is_element, ref_genome, contig, sstrand) group whose junction
         positions are within max_gap is scored by score_frac_left +
         score_frac_right, tiebroken by the smaller gap. Pairs are accepted
         greedily best-first, one placement per cluster. Because a cluster's own
         best hit scores score_frac == 1.0, a pair of best hits outscores any
         rescue -- so when the naive choice already pairs, this changes nothing.

      2. Fallback. Any cluster with no accepted pairing keeps its best-scoring
         candidate, i.e. exactly the old best_hit_per_genome() behaviour.

    Pair candidacy requires reach_ok: an HSP that stops short of the
    junction-adjacent end has an unreliable junction coordinate, so pairing on it
    would be noise. The fallback does NOT require it -- a hit that fails reach_ok
    is still reported, it just gets classified "intergenic" downstream, exactly as
    before.

    The compatibility rule (same contig, same sstrand, abs(gap) < max_gap,
    one-to-one greedy) is deliberately identical to
    pairing/add_pairing_column.py's, so a placement chosen here is one that the
    pairing step will actually pair.
    """
    if candidates.empty:
        return candidates

    meta = clusters.set_index("cluster_key")[["sample", "is_element"]]
    c = candidates.join(meta, on="qseqid")

    chosen: dict[tuple, int] = {}

    # --- pass 1: pairing-aware placement
    pairs = []
    pairable = c[c["reach_ok"]]
    for _, grp in pairable.groupby(["sample", "is_element", "ref_genome", "contig", "sstrand"],
                                    sort=False):
        left = grp[grp["side"] == "left"]
        right = grp[grp["side"] == "right"]
        for li, lrow in left.iterrows():
            for ri, rrow in right.iterrows():
                gap = abs(rrow["junction_pos0"] - lrow["junction_pos0"])
                if gap >= max_gap:
                    continue
                pairs.append((lrow["score_frac"] + rrow["score_frac"], gap, li, ri))

    # best combined alignment quality first, then tightest junction
    pairs.sort(key=lambda t: (-t[0], t[1]))
    for _score, _gap, li, ri in pairs:
        lkey = (c.at[li, "qseqid"], c.at[li, "ref_genome"])
        rkey = (c.at[ri, "qseqid"], c.at[ri, "ref_genome"])
        if lkey in chosen or rkey in chosen:
            continue
        chosen[lkey] = li
        chosen[rkey] = ri

    n_paired = len(chosen)
    # a rescue is a paired placement that is NOT the cluster's own best hit --
    # i.e. one the old best-hit-only selection would have got wrong
    n_rescued = sum(1 for i in chosen.values() if c.at[i, "score_frac"] < 1.0)

    # --- pass 2: unpaired clusters keep their best hit
    for key, grp in c.groupby(["qseqid", "ref_genome"], sort=False):
        if key not in chosen:
            chosen[key] = grp.index[0]  # candidates are already sorted best-first

    print(f"  placed {n_paired} cluster-hits by pairing "
          f"({n_rescued} onto a non-best locus), {len(chosen) - n_paired} by best hit")

    out = c.loc[sorted(chosen.values())].drop(columns=["sample", "is_element"])
    # assemble_table emits one row per hit row, so a duplicate here would
    # silently double a cluster's rows in the final table
    assert not out.duplicated(subset=["qseqid", "ref_genome"]).any(), \
        "select_hits must return at most one hit per (cluster, ref_genome)"
    return out


# ---------------------------------------------------------------------------
# 4. assemble final long-format table
# ---------------------------------------------------------------------------

def assemble_table(clusters: pd.DataFrame, hits: pd.DataFrame, intervals: dict,
                    est_coverage_by_sample: dict | None = None) -> pd.DataFrame:
    est_coverage_by_sample = est_coverage_by_sample or {}
    hits_by_query = {k: v for k, v in hits.groupby("qseqid")}

    rows = []
    for _, cl in clusters.iterrows():
        key = cl["cluster_key"]
        base = {
            "sample": cl["sample"],
            "is_element": cl["is_element"],
            "side": cl["side"],
            "cluster_id": cl["cluster_id"],
            "rep_seq": cl["rep_seq"],
            "query_length": len(cl["rep_seq"]),
            "n_seqs": cl["n_seqs"],
        }

        # left empty (not zero) when the sample has no read-stats/genome-size
        # entry -- an unknown denominator must not read as "no support"
        est_cov = est_coverage_by_sample.get(cl["sample"])
        base["est_coverage"] = round(est_cov, 4) if est_cov else None
        base["coverage_fraction"] = (
            round(cl["n_seqs"] / est_cov, 6) if est_cov else None
        )

        cluster_hits = hits_by_query.get(key)
        if cluster_hits is None or cluster_hits.empty:
            rows.append({
                **base, "ref_genome": None, "hit_type": "no_hit", "gene": None,
                "gene_rank": None, "gene_offset": None, "gene_length": None,
                "contig": None, "hit_start": None, "hit_end": None,
                "hit_strand": None, "junction_pos": None, "pident": None, "evalue": None,
            })
            continue

        for _, h in cluster_hits.iterrows():
            start0, end0 = sorted((int(h["sstart"]) - 1, int(h["send"])))
            junction_pos0, reach_ok = compute_junction_position(h, cl["side"])

            row_common = {
                **base,
                "ref_genome": h["ref_genome"],
                "contig": h["contig"],
                "hit_start": start0 + 1,  # whole-span context only, 1-based inclusive
                "hit_end": end0,
                "hit_strand": h["sstrand"],
                "junction_pos": junction_pos0 + 1,  # the coordinate actually used for classification
                "pident": h["pident"],
                "evalue": h["evalue"],
            }

            genes = (
                genes_at_point(intervals, h["ref_genome"], h["contig"], junction_pos0)
                if reach_ok else []
            )

            if not genes:
                # covers both: junction point outside every CDS, and the
                # alignment not reliably reaching the junction end at all --
                # conservatively lumped together rather than reported as if
                # a confirmed non-disruption
                rows.append({**row_common, "hit_type": "intergenic", "gene": None,
                             "gene_rank": None, "gene_offset": None, "gene_length": None})
            else:
                for rank, (gene, offset, length) in enumerate(genes, start=1):
                    rows.append({**row_common, "hit_type": "protein_coding", "gene": gene,
                                 "gene_rank": rank, "gene_offset": offset, "gene_length": length})

    # explicit column order (not left to dict-insertion order, which differs
    # between the no_hit branch and the per-hit branches above) -- hit_type/
    # gene/gene_rank pulled up front right after cluster_id since that's the
    # first thing anyone reads a row for
    column_order = [
        "sample", "is_element", "side", "cluster_id",
        "hit_type", "gene", "gene_rank", "gene_offset", "gene_length",
        "rep_seq", "query_length", "n_seqs", "est_coverage", "coverage_fraction",
        "ref_genome", "contig", "junction_pos", "hit_start", "hit_end", "hit_strand",
        "pident", "evalue",
    ]
    return pd.DataFrame(rows)[column_order]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reads", nargs="+", required=True,
                    help="one or more clustered-reads tables (clusters/{sample}.parquet)")
    p.add_argument("--blastdb", required=True,
                    help="path prefix of the combined masked-genome BLAST db")
    p.add_argument("--ref_genomes_dir", required=True,
                    help="dir containing {accession}/{accession}_{gbff_suffix}.gbff for each ref genome")
    p.add_argument("--gbff_suffix", default="no_IS",
                    help="masked-genome variant to read gbff annotations from -- must match "
                         "what --blastdb was built from, e.g. 'no_IS' (default) or 'no_IS_v2'")
    p.add_argument("--accessions", nargs="+", required=True,
                    help="ref genome accessions making up --blastdb (must match its sseqid prefixes)")
    p.add_argument("--output", required=True,
                    help="hits table (.parquet) covering every input sample and IS element "
                         "(ref_genome/hit_type columns note which genome, if any, each "
                         "cluster hit)")
    p.add_argument("--tmp_dir", default=None,
                    help="dir for the intermediate BLAST query FASTA (deleted by the caller "
                         "afterward, e.g. a job's $TMPDIR). Defaults to --output's folder, which "
                         "is fine for one-off/ad hoc runs, but MUST be set to a per-job-unique "
                         "dir when multiple invocations of this script write into the same "
                         "folder concurrently -- otherwise their query FASTAs collide on the "
                         "same filename.")
    p.add_argument("--max_pair_gap", type=float, default=DEFAULT_MAX_PAIR_GAP,
                    help="max bp between a left and right overhang's junction positions for "
                         "select_hits to treat them as the same insertion junction. MUST match "
                         "pairing/add_pairing_column.py's --max-gap.")
    p.add_argument("--read_stats", nargs="*", default=None,
                    help="per-sample read-stats TSVs (sample/n_reads/total_bases/"
                         "mean_read_length) from the Snakefile's read_stats rule. With "
                         "--genome_sizes, enables the est_coverage and coverage_fraction "
                         "columns; omit both and those columns are written empty.")
    p.add_argument("--genome_sizes", default=None,
                    help="run_accession -> genome_size TSV from "
                         "scripts/build_genome_size_table.py")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--own_assembly_only", action="store_true",
                    help="for a sample whose name is one of --accessions (its own "
                         "assembly is a reference), keep only hits to that assembly")
    args = p.parse_args()

    ref_genomes_dir = Path(args.ref_genomes_dir)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = Path(args.tmp_dir) if args.tmp_dir else output.parent

    print("Gathering cluster representatives...")
    clusters = gather_cluster_reps([Path(r) for r in args.reads])
    print(f"  {len(clusters)} clusters across {clusters['sample'].nunique() if len(clusters) else 0} samples")

    if clusters.empty:
        # a sample with no clusters at all (every element/side under
        # min_cluster_size) still gets a table -- empty, so it reads as "no
        # insertions" rather than as a missing output
        write_table(pd.DataFrame(), output, HITS)
        print(f"No clusters found -- wrote empty {output}")
        return

    tmp_dir.mkdir(parents=True, exist_ok=True)
    query_fasta = tmp_dir / "_clusters.query.fasta"
    write_query_fasta(clusters, query_fasta)

    print("Running blastn against masked ref genomes...")
    blast_df = run_blast(query_fasta, args.blastdb, threads=args.threads)
    print(f"  {len(blast_df)} raw HSPs")
    if args.own_assembly_only:
        blast_df = restrict_to_own_assembly(blast_df, clusters, args.accessions)

    candidates = candidate_hits_per_genome(blast_df, clusters)
    hits = select_hits(candidates, clusters, max_gap=args.max_pair_gap)
    print(f"  {len(hits)} hits pass pident>={MIN_PIDENT} qcov>={MIN_QCOV}")

    print("Loading CDS intervals from masked gbff files...")
    intervals = load_cds_intervals(ref_genomes_dir, args.accessions, gbff_suffix=args.gbff_suffix)

    est_coverage = load_est_coverage(args.read_stats, args.genome_sizes)
    if est_coverage:
        print(f"  estimated coverage known for {len(est_coverage)} sample(s)")
    elif args.read_stats or args.genome_sizes:
        print("  WARNING: coverage inputs given but no sample matched -- "
              "est_coverage/coverage_fraction will be empty")

    print("Classifying hits and assembling final table...")
    final = assemble_table(clusters, hits, intervals, est_coverage)
    write_table(final, output, HITS)
    print(f"Wrote {len(final)} rows ({final['is_element'].nunique()} IS elements, "
          f"{final['sample'].nunique()} samples) to {output}")


if __name__ == "__main__":
    main()
