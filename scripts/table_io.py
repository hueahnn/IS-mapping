# purpose: the pipeline's per-sample Parquet tables -- one schema per table, and
# the reader/writer every script uses for them.
#
# WHY FIXED SCHEMAS: each sample's tables are written by a separate job, but
# they are meant to be read back as one dataset (pd.read_parquet over a list of
# files, duckdb's read_parquet('clusters/*.parquet'), pyarrow.dataset). That
# only works if every file agrees on column types -- left to pandas, an
# all-empty column comes out as null-typed in one sample and string in the
# next, and an integer column with a missing value silently turns into float.
# write_table() casts every column to the type declared here, so an empty table
# and a full one have the same schema.
#
# Integer columns are nullable (pandas "Int64"), so a missing value stays
# missing rather than becoming NaN or 0.

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

STR, INT, FLOAT, BOOL = pa.string(), pa.int64(), pa.float64(), pa.bool_()

# one row per overhang (clipped flank of one IS-boundary read), every IS
# element and side of a sample in one table. Written by overhang_table.py from
# overhangs.py's FASTAs. `bucket` is the FASTA it came from: left/right, or
# "ambiguous" for MAPQ < min_mapq reads (held back for recruitment), whose
# `side` still records which end of the read was clipped.
OVERHANGS = pa.schema([
    ("sample", STR), ("is_element", STR), ("database", STR), ("bucket", STR),
    ("side", STR), ("read_id", STR), ("pos", INT), ("strand", STR),
    ("pident", FLOAT), ("mapq", INT), ("seq", STR),
])

# one row per clustered read. cluster_overhangs_edlib.py writes the core
# columns; recruit_ambiguous_overhangs.py appends the held-back reads it
# recruits (ambiguous MAPQ and/or low quality, per held_reason) and fills the
# last five columns (null for core reads).
READS = pa.schema([
    ("sample", STR), ("is_element", STR), ("side", STR), ("read_id", STR),
    ("pos", INT), ("strand", STR), ("pident", FLOAT), ("cluster_id", INT),
    ("representative_read_id", STR), ("representative_sequence", STR),
    ("recruited", BOOL), ("called_side", STR), ("recruit_norm_dist", FLOAT),
    ("recruit_mapq", INT), ("held_reason", STR),
])
READS_CORE = [f.name for f in READS][:10]

# per-sample clustering accounting, one table with three kinds of row:
#   group       one per (is_element, side) clustered: n_in overhangs ->
#               n_clusters (after the merge pass and min_cluster_size)
#   cluster     one per cluster: n_core + n_recruited = n_total reads
#   unassigned  held-back overhangs NOT recruited, per (is_element, called
#               side, reason); reason is "<held_reason>:<outcome>", e.g.
#               low_quality:too_short. The count is in n_recruited
CLUSTER_STATS = pa.schema([
    ("sample", STR), ("row_type", STR), ("is_element", STR), ("side", STR),
    ("cluster_id", INT), ("reason", STR), ("n_in", INT), ("n_clusters", INT),
    ("n_core", INT), ("n_recruited", INT), ("n_total", INT),
])

# one row per (cluster, reference-genome hit, gene struck); see
# blast_clusters_to_ref.py. The pairing columns are null until
# add_pairing_column.py fills them.
HITS = pa.schema([
    ("sample", STR), ("is_element", STR), ("side", STR), ("cluster_id", INT),
    ("pairing", STR), ("pairing_type", STR), ("pairing_gap", INT),
    ("hit_type", STR), ("gene", STR), ("gene_rank", INT), ("gene_offset", INT),
    ("gene_length", INT), ("rep_seq", STR), ("query_length", INT), ("n_seqs", INT),
    ("est_coverage", FLOAT), ("coverage_fraction", FLOAT), ("ref_genome", STR),
    ("contig", STR), ("junction_pos", INT), ("hit_start", INT), ("hit_end", INT),
    ("hit_strand", STR), ("pident", FLOAT), ("evalue", FLOAT),
])

# one row per no_hit cluster; see nested_is.py
NESTED = pa.schema([
    ("sample", STR), ("is_element", STR), ("side", STR), ("cluster_id", INT),
    ("n_seqs", INT), ("query_length", INT), ("pairing", STR), ("pairing_type", STR),
    ("class", STR), ("target", STR), ("target_db", STR), ("target_len", INT),
    ("junction_pos", INT), ("dist_to_target_end", INT), ("sstrand", STR),
    ("paired_in_target", BOOL), ("pident", FLOAT), ("aln_len", INT), ("qcov", FLOAT),
    ("bitscore", FLOAT), ("evalue", FLOAT), ("n_tied", INT), ("tied_targets", STR),
    ("rep_seq", STR),
])


def _column(values: pd.Series, type_: pa.DataType) -> pa.Array:
    if type_ == INT:
        # via float so "12", 12.0 and None all land as 12 / null; refuses to
        # truncate a genuinely fractional value
        num = pd.to_numeric(values, errors="raise").astype("Float64")
        if ((num % 1).fillna(0) != 0).any():
            raise ValueError(f"non-integer value in integer column {values.name!r}")
        return pa.array(num.astype("Int64"), type=INT)
    if type_ == FLOAT:
        return pa.array(pd.to_numeric(values, errors="raise").astype("Float64"), type=FLOAT)
    if type_ == BOOL:
        return pa.array(values.astype("boolean"), type=BOOL)
    # strings: keep nulls null, never write the text "nan"/"None"
    return pa.array([None if pd.isna(v) or v == "" else str(v) for v in values], type=STR)


def write_table(df: pd.DataFrame, path, schema: pa.Schema) -> None:
    """Write df with exactly schema's columns, in schema's order and types.
    Missing columns are written as all-null; extra columns are an error, so a
    typo'd or renamed column fails loudly instead of disappearing."""
    extra = set(df.columns) - set(schema.names)
    if extra:
        raise ValueError(f"columns not in the table schema: {sorted(extra)}")
    df = df.reset_index(drop=True)
    arrays = [
        _column(df[f.name], f.type) if f.name in df.columns
        else pa.nulls(len(df), type=f.type)
        for f in schema
    ]
    pq.write_table(pa.Table.from_arrays(arrays, schema=schema), path, compression="zstd")


def read_table(path, columns=None) -> pd.DataFrame:
    """Read one table back. Integer columns come back as nullable Int64 and
    strings as plain object columns (None for null)."""
    return pq.read_table(path, columns=columns).to_pandas(
        types_mapper={INT: pd.Int64Dtype()}.get)
