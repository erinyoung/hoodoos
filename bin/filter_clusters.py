#!/usr/bin/env python3
"""Filter and subsample a single merged cluster directory by size and write summary TSVs."""

from __future__ import annotations

import argparse
import csv
import os
import random
import shutil
from pathlib import Path


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Filter a cluster directory by min/max size.")
    p.add_argument("--cluster-id", required=True, type=str)
    p.add_argument("--cluster-dir", required=True, type=Path)
    p.add_argument(
        "--selection-tsv",
        type=Path,
        default=None,
        help="Optional selected_isolates.tsv used to identify samples marked 'recent'",
    )
    p.add_argument("--output-dir", required=True, type=Path)
    p.add_argument("--summary-tsv", required=True, type=Path)
    p.add_argument("--kept-tsv", required=True, type=Path)
    p.add_argument("--min-size", type=int, default=4)
    p.add_argument("--max-size", type=int, default=0, help="0 or negative disables max_size subsampling")
    p.add_argument("--seed", type=int, default=42, help="RNG seed for random subsampling")
    p.add_argument("--link-mode", choices=("copy", "hardlink", "symlink"), default="copy")
    return p.parse_args()


def strip_fasta_suffix(name: str) -> str:
    for suffix in (".fasta.gz", ".fa.gz", ".fna.gz"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def load_recent_samples(selection_tsv: Path | None) -> dict[str, set[str]]:
    """Map cluster_id -> set of sample_ids marked recent (plus '*' for cluster-agnostic entries)."""
    recent_by_cluster: dict[str, set[str]] = {}
    if selection_tsv is None or not selection_tsv.is_file():
        return recent_by_cluster

    with selection_tsv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            recency = (row.get("recency") or row.get("status") or row.get("age_group") or "").strip().lower()
            is_recent = recency == "recent" or (row.get("is_recent") or "").strip().lower() in {"1", "true", "yes"}
            if not is_recent:
                continue
            sample_id = (row.get("sample_id") or row.get("isolate") or "").strip()
            if not sample_id:
                continue
            cluster_id = (row.get("cluster_id") or row.get("erd_group") or "*").strip() or "*"
            recent_by_cluster.setdefault(cluster_id, set()).add(sample_id)

    return recent_by_cluster


def list_fastas(cdir: Path) -> list[Path]:
    if not cdir.is_dir():
        return []
    files: list[Path] = []
    for ext in ("*.fasta.gz", "*.fa.gz", "*.fna.gz"):
        files.extend(cdir.glob(ext))
    return sorted(p for p in files if p.is_file() and "@eaDir" not in p.parts)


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


def main() -> int:
    args = parse_args()
    rng = random.Random(args.seed)

    recent_by_cluster = load_recent_samples(args.selection_tsv)
    fastas = list_fastas(args.cluster_dir)

    # Deduplicate by filename while preserving deterministic order
    by_name: dict[str, Path] = {}
    for f in fastas:
        by_name.setdefault(f.name, f)

    all_items = sorted(by_name.items(), key=lambda kv: kv[0])
    total_unique = len(all_items)

    args.summary_tsv.parent.mkdir(parents=True, exist_ok=True)
    args.kept_tsv.parent.mkdir(parents=True, exist_ok=True)

    summary_rows: list[dict[str, str]] = []
    kept_rows: list[dict[str, str]] = []

    if total_unique < args.min_size:
        summary_rows.append({
            "cluster_id": args.cluster_id,
            "total_unique_count": str(total_unique),
            "kept_count": "0",
            "subsampled_dropped": "0",
            "status": "dropped_too_small",
            "reason": f"total_unique_count ({total_unique}) < min_size ({args.min_size})",
        })
    else:
        recent_ids = recent_by_cluster.get(args.cluster_id, set()) | recent_by_cluster.get("*", set())
        recent_items = [(fn, p) for fn, p in all_items if strip_fasta_suffix(fn) in recent_ids]
        non_recent_items = [(fn, p) for fn, p in all_items if strip_fasta_suffix(fn) not in recent_ids]

        if args.max_size and args.max_size > 0 and total_unique > args.max_size:
            if len(recent_items) > args.max_size:
                kept_items = rng.sample(recent_items, args.max_size)
                status = "kept_subsampled_recent"
                reason = f"recent ({len(recent_items)}) > max_size ({args.max_size}); randomly sampled {args.max_size}"
            else:
                slots_left = args.max_size - len(recent_items)
                sampled_non_recent = rng.sample(non_recent_items, min(slots_left, len(non_recent_items)))
                kept_items = recent_items + sampled_non_recent
                status = "kept_subsampled"
                reason = f"kept all {len(recent_items)} recent + randomly sampled {len(sampled_non_recent)} non-recent"
        else:
            kept_items = all_items
            status = "kept"
            reason = "within_size_bounds"

        kept_items.sort(key=lambda kv: kv[0])
        dropped_count = total_unique - len(kept_items)

        args.output_dir.mkdir(parents=True, exist_ok=True)
        for fname, src_path in kept_items:
            materialize(src_path, args.output_dir / fname, args.link_mode)
            sample_id = strip_fasta_suffix(fname)
            recency_label = "recent" if sample_id in recent_ids else "non_recent"
            kept_rows.append({
                "cluster_id": args.cluster_id,
                "sample_id": sample_id,
                "recency": recency_label,
                "status": status,
            })

        summary_rows.append({
            "cluster_id": args.cluster_id,
            "total_unique_count": str(total_unique),
            "kept_count": str(len(kept_items)),
            "subsampled_dropped": str(dropped_count),
            "status": status,
            "reason": reason,
        })

    with args.summary_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "cluster_id",
                "total_unique_count",
                "kept_count",
                "subsampled_dropped",
                "status",
                "reason",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    with args.kept_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["cluster_id", "sample_id", "recency", "status"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(kept_rows)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())