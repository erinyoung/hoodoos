#!/usr/bin/env python3
"""
Filter merged_input.tsv/csv for recent entries (is_recent == True), fetch SNP
distance matrices and Newick trees via pathofetch for unique
(organism, pdg_id, cluster_id) clusters.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import List, Optional, Set, Tuple

import pathofetch


def parse_bool(val: object) -> bool:
    if isinstance(val, bool):
        return val
    if val is None:
        return False
    return str(val).strip().lower() in {"true", "1", "yes", "y", "t"}


def _clean_optional(val: Optional[str]) -> Optional[str]:
    if val is None:
        return None
    cleaned = val.strip()
    if not cleaned or cleaned.upper() in {"NA", "NAN", "NONE"}:
        return None
    return cleaned


def _detect_delimiter(path: Path) -> str:
    if path.suffix.lower() in {".tsv", ".tab"}:
        return "\t"
    with path.open("r", newline="", encoding="utf-8-sig") as fh:
        sample = fh.readline()
    if "\t" in sample and sample.count("\t") >= sample.count(","):
        return "\t"
    return ","


def get_recent_clusters(csv_path: Path) -> Tuple[List[Tuple[str, Optional[str], str]], int]:
    """
    Return unique (organism, pdg_id, cluster_id) tuples where is_recent is True,
    along with the count of matching recent rows.
    """
    clusters: List[Tuple[str, Optional[str], str]] = []
    seen: Set[Tuple[str, Optional[str], str]] = set()
    recent_row_count = 0
    delimiter = _detect_delimiter(csv_path)

    with csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        required = {"erd_group", "is_recent"}
        fieldnames = { (h or "").strip() for h in (reader.fieldnames or []) }
        reader.fieldnames = [ (h or "").strip() for h in (reader.fieldnames or []) ]
        missing = required - fieldnames
        if missing:
            raise ValueError(f"Missing required column(s) in {csv_path}: {sorted(missing)}")
        if "taxgroup_name_short" not in fieldnames and "taxgroup_name" not in fieldnames:
            raise ValueError(
                f"Expected 'taxgroup_name_short' or 'taxgroup_name' in {csv_path}: {sorted(fieldnames)}"
            )

        for row in reader:
            if not parse_bool(row.get("is_recent")):
                continue
            recent_row_count += 1

            raw_org = _clean_optional(row.get("taxgroup_name_short")) or _clean_optional(
                row.get("taxgroup_name")
            )
            cluster_id = _clean_optional(row.get("erd_group"))
            pdg_id = _clean_optional(row.get("kmer_group"))

            if not raw_org or not cluster_id:
                continue

            organism = raw_org.replace(" ", "_")
            item = (organism, pdg_id, cluster_id)
            if item not in seen:
                seen.add(item)
                clusters.append(item)

    return clusters, recent_row_count


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download SNP matrices and Newick trees via pathofetch for recent clusters."
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Path to merged_input.tsv or .csv")
    parser.add_argument("-o", "--outdir", type=Path, default=Path("pathofetch_recent"), help="Output directory")
    parser.add_argument("--qc", action="store_true", help="Also generate pathofetch QC CSVs")
    parser.add_argument(
        "--require-newick",
        action="store_true",
        help="Treat a missing extracted Newick file as a failure",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Exit with status 1 if any recent cluster fails",
    )
    args = parser.parse_args()

    clusters, recent_row_count = get_recent_clusters(args.input)
    print(
        f"Found {recent_row_count} recent row(s) -> {len(clusters)} unique recent cluster(s) to fetch."
    )

    matrices_dir = args.outdir / "matrices"
    tars_dir = args.outdir / "tarballs"
    trees_dir = args.outdir / "trees"
    qc_dir = args.outdir / "qc"

    for d in (matrices_dir, tars_dir, trees_dir):
        d.mkdir(parents=True, exist_ok=True)
    if args.qc:
        qc_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    any_failed = False

    for organism, pdg_id, cluster_id in clusters:
        matrix_path = matrices_dir / f"{cluster_id}.snp_distance_matrix.csv"
        tar_path = tars_dir / f"{cluster_id}.tar.gz"
        nwk_path = trees_dir / f"{cluster_id}.newick_tree.newick"

        qc_arg: Optional[str] = None
        qc_path: Optional[Path] = None
        if args.qc:
            qc_path = qc_dir / f"{cluster_id}.qc.csv"
            qc_arg = str(qc_path)

        ok = pathofetch.fetch_snp_matrix(
            organism=organism,
            cluster_id=cluster_id,
            out_file=str(matrix_path),
            tar_file=str(tar_path),
            qc_file_arg=qc_arg,
            pdg_id=pdg_id,
            newick_file=str(nwk_path),
        )

        has_nwk = nwk_path.exists()
        cluster_ok = bool(ok) and (has_nwk or not args.require_newick)
        if not cluster_ok:
            any_failed = True

        manifest_rows.append({
            "organism": organism,
            "pdg_id": pdg_id or "",
            "cluster_id": cluster_id,
            "status": "ok" if cluster_ok else "failed",
            "matrix_csv": str(matrix_path) if ok and matrix_path.exists() else "",
            "newick_file": str(nwk_path) if has_nwk else "",
            "tar_gz": str(tar_path) if tar_path.exists() else "",
            "qc_csv": str(qc_path) if (args.qc and qc_path and qc_path.exists()) else "",
        })

    manifest_path = args.outdir / "recent_clusters_manifest.tsv"
    with manifest_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "organism",
                "pdg_id",
                "cluster_id",
                "status",
                "matrix_csv",
                "newick_file",
                "tar_gz",
                "qc_csv",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    print(f"Wrote manifest to {manifest_path}")
    if any_failed and args.strict:
        raise SystemExit(1)


if __name__ == "__main__":
    main()