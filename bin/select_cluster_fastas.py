#!/usr/bin/env python3
"""Select input-listed local *.fasta.gz files into recent PD clusters vs unmatched."""

from __future__ import annotations

import argparse
import os
import shutil
import sys
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Partition input-listed local FASTAs into recent PD clusters vs unmatched."
    )
    parser.add_argument("--merged-tsv", required=True, type=Path, help="Path to resistogrid_matrix.tsv")
    parser.add_argument("--fasta-dir", required=True, type=Path, help="Directory containing *.fasta.gz")
    parser.add_argument("--matched-dir", required=True, type=Path, help="Output dir for <cluster>/<lims>.fasta.gz")
    parser.add_argument("--unmatched-dir", required=True, type=Path, help="Output dir for <lims>.fasta.gz")
    parser.add_argument("--manifest", required=True, type=Path, help="Output TSV audit log")
    parser.add_argument("--name-col", default="Lab Accession", help="Column holding local FASTA stem/LIMS ID")
    parser.add_argument("--cluster-col", default="erd_group", help="Column holding PD cluster ID")
    parser.add_argument("--recent-col", default="is_recent", help="Column indicating whether cluster is recent")
    parser.add_argument("--bioproject-col", default="bioproject_acc", help="Column indicating PD match")
    parser.add_argument(
        "--link-mode",
        choices=("copy", "hardlink", "symlink"),
        default="copy",
        help="How to materialize selected FASTAs (default: copy)",
    )
    return parser.parse_args()


def clean_str(val: object) -> str:
    if pd.isna(val):
        return ""
    return str(val).strip()


def parse_bool(val: object) -> bool:
    if isinstance(val, bool):
        return val
    return clean_str(val).lower() in {"1", "true", "t", "yes", "y", "recent"}


def sanitize_cluster_id(cluster_id: str) -> str:
    return cluster_id.strip().replace("/", "_").replace("\\", "_")


def locate_fasta(fasta_dir: Path, sample_id: str) -> Path | None:
    for ext in (".fasta.gz", ".fa.gz", ".fna.gz"):
        candidate = fasta_dir / f"{sample_id}{ext}"
        if candidate.is_file():
            return candidate
    return None


def materialize_file(src: Path, dst: Path, mode: str) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    if mode == "symlink":
        os.symlink(src.resolve(), dst)
    elif mode == "hardlink":
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)
    else:
        shutil.copy2(src, dst)


def main() -> int:
    args = parse_args()

    if not args.merged_tsv.is_file():
        print(f"ERROR: merged TSV not found: {args.merged_tsv}", file=sys.stderr)
        return 1
    if not args.fasta_dir.is_dir():
        print(f"ERROR: fasta_dir not found: {args.fasta_dir}", file=sys.stderr)
        return 1

    args.matched_dir.mkdir(parents=True, exist_ok=True)
    args.unmatched_dir.mkdir(parents=True, exist_ok=True)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.merged_tsv, sep="\t", dtype=str, keep_default_na=False)
    for col in (args.name_col, args.cluster_col, args.recent_col, args.bioproject_col):
        if col not in df.columns:
            print(f"ERROR: missing required column '{col}' in {args.merged_tsv}", file=sys.stderr)
            return 1

    df["sample_id"] = df[args.name_col].map(clean_str)
    df["cluster_id"] = df[args.cluster_col].map(sanitize_cluster_id)
    df["bioproject_acc"] = df[args.bioproject_col].map(clean_str)
    df["is_recent"] = df[args.recent_col].map(parse_bool)

    recent_clusters = set(
        df.loc[df["is_recent"] & (df["cluster_id"] != ""), "cluster_id"].unique()
    )

    rows_out: list[dict[str, str]] = []
    seen_samples: set[str] = set()

    for row in df.itertuples(index=False):
        sample_id = row.sample_id
        if not sample_id or sample_id in seen_samples:
            continue
        seen_samples.add(sample_id)

        bioproject_acc = row.bioproject_acc
        cluster_id = row.cluster_id

    # 1. Compile the list/set of recent clusters across the entire DataFrame
    recent_clusters = set(
        df.loc[df["is_recent"] & (df["cluster_id"] != ""), "cluster_id"].unique()
    )

    rows_out: list[dict[str, str]] = []
    seen_samples: set[str] = set()

    # 2. Cycle through the DataFrame using recent_clusters
    for row in df.itertuples(index=False):
        sample_id = getattr(row, "sample_id")
        if not sample_id or sample_id in seen_samples:
            continue
        seen_samples.add(sample_id)

        bioproject_acc = getattr(row, "bioproject_acc")
        cluster_id = getattr(row, "cluster_id")

        fasta_path = locate_fasta(args.fasta_dir, sample_id)
        if fasta_path is None:
            rows_out.append({
                "sample_id": sample_id,
                "cluster_id": cluster_id,
                "status": "missing_fasta",
                "fasta_path": "",
            })
            continue

        if not bioproject_acc:
            dest = args.unmatched_dir / f"{sample_id}.fasta.gz"
            materialize_file(fasta_path, dest, args.link_mode)
            rows_out.append({
                "sample_id": sample_id,
                "cluster_id": "",
                "status": "unmatched_pd",
                "fasta_path": str(dest),
            })
        elif cluster_id in recent_clusters:
            dest = args.matched_dir / cluster_id / f"{sample_id}.fasta.gz"
            materialize_file(fasta_path, dest, args.link_mode)
            rows_out.append({
                "sample_id": sample_id,
                "cluster_id": cluster_id,
                "status": "matched_recent_cluster",
                "fasta_path": str(dest),
            })
        elif not cluster_id:
            rows_out.append({
                "sample_id": sample_id,
                "cluster_id": "",
                "status": "pd_no_cluster",
                "fasta_path": str(fasta_path),
            })
        else:
            rows_out.append({
                "sample_id": sample_id,
                "cluster_id": cluster_id,
                "status": "skipped_old_cluster",
                "fasta_path": str(fasta_path),
            })

    pd.DataFrame(
        rows_out,
        columns=["sample_id", "cluster_id", "status", "fasta_path"],
    ).to_csv(args.manifest, sep="\t", index=False)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())