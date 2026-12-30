#!/usr/bin/env python3
"""Recruit unmatched FASTAs into recent PD clusters using one-sided skani ANI bounds."""

from __future__ import annotations

import argparse
import csv
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Many-to-many skani recruitment into recent outbreak clusters."
    )
    parser.add_argument(
        "--matched-root",
        required=True,
        type=Path,
        help="Directory containing <cluster>/*.fasta.gz (or a matched/ subdir inside it)",
    )
    parser.add_argument(
        "--unmatched-dir",
        required=True,
        type=Path,
        help="Flat directory containing unmatched *.fasta.gz",
    )
    parser.add_argument(
        "--recruited-dir",
        required=True,
        type=Path,
        help="Output directory for recruited/<cluster>/<sample>.fasta.gz",
    )
    parser.add_argument("--recruitment-tsv", required=True, type=Path, help="Output recruitment audit TSV")
    parser.add_argument("--bounds-tsv", required=True, type=Path, help="Output per-cluster ANI bounds TSV")
    parser.add_argument("--sample-size", type=int, default=10, help="Max sampled references per cluster")
    parser.add_argument(
        "--sd-mult",
        type=float,
        default=2.0,
        help="Lower bound = max(min_ani, mean_ani - sd_mult * std_ani)",
    )
    parser.add_argument("--min-ani", type=float, default=99.0, help="Floor ANI threshold")
    parser.add_argument(
        "--fallback-min-ani",
        type=float,
        default=99.5,
        help="Lower ANI bound when a cluster has <2 references or no off-diagonal triangle pairs",
    )
    parser.add_argument("--threads", type=int, default=4, help="Threads passed to skani")
    parser.add_argument("--seed", type=int, default=42, help="RNG seed for reference sampling")
    parser.add_argument(
        "--link-mode",
        choices=("copy", "hardlink", "symlink"),
        default="copy",
        help="How to materialize recruited FASTAs (default: copy)",
    )
    return parser.parse_args()


def discover_fastas(directory: Path) -> list[Path]:
    files: list[Path] = []
    for ext in ("*.fasta.gz", "*.fa.gz", "*.fna.gz"):
        files.extend(directory.glob(ext))
    return sorted(p for p in files if p.is_file())


def materialize(src: Path, dst: Path, mode: str) -> None:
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


def run_skani_triangle(refs: list[Path], threads: int, out_tsv: Path) -> None:
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="utf-8") as tf:
        for ref in refs:
            tf.write(f"{ref}\n")
        ref_list = Path(tf.name)
    try:
        cmd = ["skani", "triangle", "-l", str(ref_list), "-t", str(threads), "-o", str(out_tsv)]
        subprocess.run(cmd, check=True)
    finally:
        ref_list.unlink(missing_ok=True)


def run_skani_dist(refs: list[Path], queries: list[Path], threads: int, out_tsv: Path) -> None:
    with (
        tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="utf-8") as rf,
        tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="utf-8") as qf,
    ):
        for ref in refs:
            rf.write(f"{ref}\n")
        for qry in queries:
            qf.write(f"{qry}\n")
        ref_list = Path(rf.name)
        qry_list = Path(qf.name)
    try:
        cmd = [
            "skani",
            "dist",
            "--ql",
            str(qry_list),
            "--rl",
            str(ref_list),
            "-t",
            str(threads),
            "-o",
            str(out_tsv),
        ]
        subprocess.run(cmd, check=True)
    finally:
        ref_list.unlink(missing_ok=True)
        qry_list.unlink(missing_ok=True)


def parse_triangle_matrix(tsv_path: Path) -> list[float]:
    """Extract off-diagonal ANI values from skani triangle matrix output."""
    vals: list[float] = []
    if not tsv_path.is_file() or tsv_path.stat().st_size == 0:
        return vals

    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        lines = [line.rstrip("\r\n") for line in fh if line.strip()]

    if len(lines) <= 1:
        return vals

    # Row 0 is header; rows 1..N-1 are lower-triangular rows starting with sample label
    for row_idx, line in enumerate(lines[1:], start=1):
        parts = line.split("\t")
        for col_idx, cell in enumerate(parts[1:], start=1):
            if col_idx == row_idx:
                continue
            token = cell.strip()
            if not token or token.upper() in {"NA", "NAN", "NULL", "-"}:
                continue
            try:
                val = float(token)
            except ValueError:
                continue
            if 0.0 <= val <= 100.0:
                vals.append(val)
    return vals


def parse_dist_values(tsv_path: Path) -> list[tuple[str, str, float]]:
    """Parse pairwise query-vs-reference ANI rows from skani dist TSV output."""
    hits: list[tuple[str, str, float]] = []
    if not tsv_path.is_file() or tsv_path.stat().st_size == 0:
        return hits

    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            ref_raw = row.get("Ref_file") or row.get("Ref_name") or ""
            qry_raw = row.get("Query_file") or row.get("Query_name") or ""
            ref_name = Path(ref_raw).name
            qry_name = Path(qry_raw).name

            ani_raw = (row.get("ANI") or row.get("ani") or "").strip()
            try:
                ani = float(ani_raw)
            except ValueError:
                continue
            hits.append((ref_name, qry_name, ani))
    return hits


def strip_fasta_suffix(filename: str) -> str:
    for suffix in (".fasta.gz", ".fa.gz", ".fna.gz"):
        if filename.endswith(suffix):
            return filename[: -len(suffix)]
    return Path(filename).stem


def main() -> int:
    args = parse_args()
    rng = random.Random(args.seed)

    matched_root = args.matched_root / "matched"
    if not matched_root.is_dir():
        matched_root = args.matched_root

    cluster_dirs = sorted(p for p in matched_root.iterdir() if p.is_dir() and p.name != "@eaDir") if matched_root.is_dir() else []
    unmatched_fastas = discover_fastas(args.unmatched_dir) if args.unmatched_dir.is_dir() else []

    args.recruited_dir.mkdir(parents=True, exist_ok=True)
    args.recruitment_tsv.parent.mkdir(parents=True, exist_ok=True)
    args.bounds_tsv.parent.mkdir(parents=True, exist_ok=True)

    cluster_refs: dict[str, list[Path]] = {}
    cluster_bounds: dict[str, tuple[float, str]] = {}
    bounds_rows: list[dict[str, str]] = []

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)

        # 1. Sample up to N isolates per cluster and compute one-sided ANI floors
        for cdir in cluster_dirs:
            fastas = discover_fastas(cdir)
            if not fastas:
                continue

            if len(fastas) <= args.sample_size:
                refs = fastas
            else:
                refs = sorted(rng.sample(fastas, args.sample_size))
            cluster_refs[cdir.name] = refs

            if len(refs) < 2:
                mean_ani = 100.0
                std_ani = 0.0
                lower_bound = max(args.min_ani, args.fallback_min_ani)
                bound_source = "fallback_singleton"
            else:
                tri_out = tmp_path / f"{cdir.name}.triangle.tsv"
                run_skani_triangle(refs, args.threads, tri_out)
                vals = parse_triangle_matrix(tri_out)

                if not vals:
                    print(
                        f"[recruit_with_skani] WARNING: no off-diagonal triangle pairs for {cdir.name}; "
                        f"falling back to {args.fallback_min_ani}",
                        file=sys.stderr,
                    )
                    mean_ani = 100.0
                    std_ani = 0.0
                    lower_bound = max(args.min_ani, args.fallback_min_ani)
                    bound_source = "fallback_no_pairs"
                else:
                    mean_ani = sum(vals) / len(vals)
                    variance = sum((x - mean_ani) ** 2 for x in vals) / len(vals)
                    std_ani = math.sqrt(variance)
                    lower_bound = max(args.min_ani, mean_ani - args.sd_mult * std_ani)
                    bound_source = "empirical_sd"

            cluster_bounds[cdir.name] = (lower_bound, bound_source)
            bounds_rows.append(
                {
                    "cluster_id": cdir.name,
                    "n_refs": str(len(refs)),
                    "mean_ani": f"{mean_ani:.4f}",
                    "std_ani": f"{std_ani:.4f}",
                    "lower_bound": f"{lower_bound:.4f}",
                    "bound_source": bound_source,
                }
            )

        # 2. Compare all unmatched FASTAs against each cluster's sampled references (many-to-many)
        rec_rows: list[dict[str, str]] = []
        if unmatched_fastas and cluster_refs:
            qry_by_name = {p.name: p for p in unmatched_fastas}

            for cluster_id, refs in cluster_refs.items():
                lower_bound, bound_source = cluster_bounds[cluster_id]
                dist_out = tmp_path / f"vs_{cluster_id}.tsv"
                run_skani_dist(refs, unmatched_fastas, args.threads, dist_out)

                best_per_query: dict[str, float] = {}
                for _, qry_name, ani in parse_dist_values(dist_out):
                    if qry_name not in best_per_query or ani > best_per_query[qry_name]:
                        best_per_query[qry_name] = ani

                for qry_name, qpath in qry_by_name.items():
                    ani = best_per_query.get(qry_name)
                    if ani is None:
                        continue
                    if ani >= lower_bound:
                        dst = args.recruited_dir / cluster_id / qry_name
                        materialize(qpath, dst, args.link_mode)
                        rec_rows.append(
                            {
                                "sample_id": strip_fasta_suffix(qry_name),
                                "cluster_id": cluster_id,
                                "ani": f"{ani:.4f}",
                                "lower_bound": f"{lower_bound:.4f}",
                                "bound_source": bound_source,
                                "status": "recruited",
                            }
                        )

    with args.bounds_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["cluster_id", "n_refs", "mean_ani", "std_ani", "lower_bound", "bound_source"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(bounds_rows)

    with args.recruitment_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["sample_id", "cluster_id", "ani", "lower_bound", "bound_source", "status"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rec_rows)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())