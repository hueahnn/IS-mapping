# purpose: turn overhangs.py's output folder -- a manifest plus one FASTA per
# (IS element, bucket) -- into the single per-sample overhangs table
# (table_io.OVERHANGS): one row per overhang, the FASTA header's fields as
# columns, and the manifest's is_element/side/database as is_element/bucket/
# database.
#
# Used both on a fresh overhangs.py run (Snakefile clip_overhangs) and on an
# earlier run's overhangs/{sample}.tar.gz archive, unpacked
# (Snakefile import_overhangs).
#
# The FASTAs are found by file name in --overhang_dir, not by the manifest's
# fasta_path column: that path is the $TMPDIR of the job that ran overhangs.py,
# which is gone by the time an archive is re-read.
#
# usage:
#   python overhang_table.py --overhang_dir dir/ --sample_id SRR123 --output SRR123.parquet

import argparse
import csv
import os
from pathlib import Path

import pandas as pd

from cluster_overhangs_edlib import read_fasta
from table_io import OVERHANGS, write_table


def build_table(overhang_dir: Path, sample_id: str) -> pd.DataFrame:
    manifest = overhang_dir / f"{sample_id}.manifest.tsv"
    parts = []
    with open(manifest) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if not row["fasta_path"]:
                continue
            fasta = overhang_dir / os.path.basename(row["fasta_path"])
            records = read_fasta(fasta)
            if len(records) != int(row["n_seqs"]):
                raise ValueError(f"{fasta}: {len(records)} sequences, manifest says {row['n_seqs']}")
            part = pd.DataFrame(records)
            # the manifest's names are authoritative for the element; the header
            # carries the same name, so a mismatch means a mixed-up file
            if (part["is_element"] != row["is_element"]).any():
                raise ValueError(f"{fasta}: headers name a different IS element "
                                 f"than the manifest ({row['is_element']})")
            part["bucket"] = row["side"]
            # older manifests predate the database column
            part["database"] = row.get("database") or None
            parts.append(part)

    if not parts:
        return pd.DataFrame(columns=OVERHANGS.names)
    return pd.concat(parts, ignore_index=True)[OVERHANGS.names]


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--overhang_dir", required=True,
                   help="overhangs.py output folder ({sample}.manifest.tsv + FASTAs)")
    p.add_argument("--sample_id", required=True)
    p.add_argument("--output", required=True, help="overhangs table (.parquet)")
    args = p.parse_args()

    df = build_table(Path(args.overhang_dir), args.sample_id)
    write_table(df, args.output, OVERHANGS)
    counts = df["bucket"].value_counts().to_dict() if len(df) else {}
    print(f"{len(df)} overhangs ({counts}) across {df['is_element'].nunique()} IS "
          f"elements -> {args.output}")


if __name__ == "__main__":
    main()
