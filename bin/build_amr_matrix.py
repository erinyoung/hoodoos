#!/usr/bin/env python3
"""Append binary AMR gene and hierarchy columns to all input rows using resistogrid helpers."""

import argparse
import ast
import logging
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import pandas as pd
from resistogrid.add_heirarchy import add_hierarchy_columns
from resistogrid.process_pathogen_detection import (
    _clean_sample_id,
    _matches_gene_filter,
    _parse_genotype_cell,
    _resolve_genotype_columns,
    pivot_pathogen_detection_matrix,
)

LIST_LITERAL_RE = re.compile(r"^\s*\[.*\]\s*$", re.DOTALL)
TRUTHY_VALUES = {"true", "1", "yes", "y", "t"}


def configure_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stderr,
    )


def parse_genotype_cell_any(cell: Any) -> List[Tuple[str, str]]:
    """Parse either 'gene=MATCH,...' or Python-list-formatted AMR_genotypes strings."""
    if cell is None or (isinstance(cell, float) and pd.isna(cell)):
        return []
    text = str(cell).strip()
    if not text or text.lower() in {"nan", "none", "na", "[]"}:
        return []

    if LIST_LITERAL_RE.match(text):
        cleaned = text.replace('""', '"')
        try:
            parsed = ast.literal_eval(cleaned)
            if isinstance(parsed, (list, tuple, set)):
                hits: List[Tuple[str, str]] = []
                for item in parsed:
                    s = str(item).strip()
                    if not s:
                        continue
                    if "=" in s:
                        gene, match_type = s.split("=", 1)
                        hits.append((gene.strip(), match_type.strip().upper()))
                    else:
                        hits.append((s, ""))
                return hits
        except (SyntaxError, ValueError):
            pass

    return _parse_genotype_cell(text)


def parse_gene_filters(raw_filters: Optional[Sequence[str]]) -> List[str]:
    if not raw_filters:
        return []
    terms: List[str] = []
    for entry in raw_filters:
        for part in str(entry).split(","):
            item = part.strip()
            if item:
                terms.append(item)
    return terms


def pivot_pd_dataframe(
    df: pd.DataFrame,
    id_col: str,
    genotype_cols: Sequence[str],
    gene_filters: Sequence[str],
    allowed_matches: Optional[Set[str]],
) -> pd.DataFrame:
    records: List[Dict[str, str]] = []
    samples: List[str] = []

    for row_idx, row in df.iterrows():
        sample_id = _clean_sample_id(row.get(id_col, ""))
        if not sample_id:
            sample_id = f"row_{row_idx + 1}"
        if sample_id not in samples:
            samples.append(sample_id)

        for gcol in genotype_cols:
            for gene, match_type in parse_genotype_cell_any(row.get(gcol)):
                if allowed_matches is not None and match_type not in allowed_matches:
                    continue
                if gene_filters and not _matches_gene_filter(gene, gene_filters):
                    continue
                records.append(
                    {
                        "sample": sample_id,
                        "gene": gene,
                        "match_type": match_type,
                        "genotype_col": gcol,
                    }
                )

    long_df = pd.DataFrame(
        records, columns=["sample", "gene", "match_type", "genotype_col"]
    )
    return pivot_pathogen_detection_matrix(
        long_df=long_df,
        samples=samples,
        matrix_value="binary",
    )


def is_truthy_series(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().isin(TRUTHY_VALUES)


def prune_inactive_recent_columns(
    df: pd.DataFrame,
    added_cols: Sequence[str],
    recent_col: str,
) -> pd.DataFrame:
    """Drop added AMR/hierarchy columns with no active values on any is_recent row."""
    if not added_cols:
        return df

    if recent_col not in df.columns:
        logging.warning(
            "Recent column '%s' not found; skipping recent-column pruning.", recent_col
        )
        return df

    recent_mask = is_truthy_series(df[recent_col])
    recent_count = int(recent_mask.sum())
    if recent_count == 0:
        logging.warning(
            "No rows have '%s' set to true; keeping all %d added AMR columns.",
            recent_col,
            len(added_cols),
        )
        return df

    recent_slice = df.loc[recent_mask]
    keep_cols: List[str] = []
    drop_cols: List[str] = []

    for col in added_cols:
        if col not in df.columns:
            continue
        series = recent_slice[col]
        if isinstance(series, pd.DataFrame):
            series = series.iloc[:, 0]

        if col.endswith("_genes"):
            active = series.astype(str).str.strip().ne("").any()
        else:
            numeric = pd.to_numeric(series, errors="coerce").fillna(0)
            active = (numeric != 0).any()

        if active:
            keep_cols.append(col)
        else:
            drop_cols.append(col)

    logging.info(
        "Recent filter (%s=True on %d rows): keeping %d AMR/hierarchy columns, dropping %d.",
        recent_col,
        recent_count,
        len(keep_cols),
        len(drop_cols),
    )
    if drop_cols:
        return df.drop(columns=drop_cols)
    return df


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Append binary AMR gene and hierarchy columns to all rows in memory."
    )
    parser.add_argument("--input", type=Path, required=True, help="Input merged TSV/CSV path.")
    parser.add_argument("--output", type=Path, required=True, help="Output TSV path.")
    parser.add_argument("--key-file", type=Path, default=None, help="Optional custom ncbi_hierarchy.csv.")
    parser.add_argument(
        "--id-col",
        default="BioSample Accession",
        help="Sample identifier column in input (default: 'BioSample Accession').",
    )
    parser.add_argument(
        "--amr-col",
        default="AMR_genotypes",
        help="AMR genotypes column in input (default: 'AMR_genotypes').",
    )
    parser.add_argument(
        "--recent-col",
        default="is_recent",
        help="Boolean flag column for recent rows (default: 'is_recent').",
    )
    parser.add_argument(
        "--keep-all-recent-amr",
        action="store_true",
        help="Disable pruning AMR/hierarchy columns that are inactive across all recent rows.",
    )
    parser.add_argument(
        "--gene-filter",
        nargs="+",
        default=None,
        help="Optional gene/element substring filters (space- or comma-separated).",
    )
    parser.add_argument(
        "--match-types",
        nargs="+",
        default=None,
        help="Optional PD match types (e.g., COMPLETE POINT).",
    )
    parser.add_argument(
        "--no-hierarchy-counts",
        action="store_true",
        help="Disable <family>_count columns (enabled by default).",
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable debug logging.",
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    configure_logging(args.verbose)

    input_df = pd.read_csv(
        args.input,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        engine="c",
    )
    input_df.columns = [str(c).strip() for c in input_df.columns]

    if args.id_col not in input_df.columns:
        raise KeyError(f"ID column '{args.id_col}' not found: {list(input_df.columns)}")

    genotype_cols = _resolve_genotype_columns(["amr"], input_df.columns)
    if args.amr_col in input_df.columns and args.amr_col not in genotype_cols:
        genotype_cols = [args.amr_col, *genotype_cols]
    if not genotype_cols:
        raise KeyError(
            f"AMR column '{args.amr_col}' not found and no PD genotype columns matched."
        )

    gene_filters = parse_gene_filters(args.gene_filter)
    allowed_matches = (
        {str(m).strip().upper() for m in args.match_types if str(m).strip()}
        if args.match_types
        else None
    )

    matrix = pivot_pd_dataframe(
        df=input_df,
        id_col=args.id_col,
        genotype_cols=genotype_cols,
        gene_filters=gene_filters,
        allowed_matches=allowed_matches,
    )

    if not matrix.empty:
        matrix = add_hierarchy_columns(
            matrix=matrix,
            matrix_value="binary",
            key_file=args.key_file,
            include_count_col=not args.no_hierarchy_counts,
        )

    out_df = input_df.copy()
    added_cols: List[str] = []

    if not matrix.empty:
        mat_reset = matrix.copy()
        mat_reset.index = mat_reset.index.map(_clean_sample_id)
        mat_reset = mat_reset[~mat_reset.index.duplicated(keep="first")]
        mat_reset = mat_reset.loc[:, ~mat_reset.columns.duplicated(keep="first")]
        mat_reset.index.name = "_merge_id"
        mat_reset = mat_reset.reset_index()

        out_df["_merge_id"] = out_df[args.id_col].map(_clean_sample_id)
        added_cols = list(dict.fromkeys(c for c in mat_reset.columns if c != "_merge_id"))

        collisions = [c for c in added_cols if c in out_df.columns]
        if collisions:
            logging.warning(
                "Overwriting %d existing input column(s) with resistogrid output: %s",
                len(collisions),
                collisions[:10],
            )
            out_df = out_df.drop(columns=collisions)

        out_df = out_df.merge(mat_reset, on="_merge_id", how="left").drop(
            columns=["_merge_id"]
        )

        for col in added_cols:
            if col not in out_df.columns:
                continue
            series = out_df[col]
            if isinstance(series, pd.DataFrame):
                series = series.iloc[:, 0]
            if col.endswith("_genes"):
                out_df[col] = series.fillna("")
            else:
                out_df[col] = (
                    pd.to_numeric(series, errors="coerce").fillna(0).astype(int)
                )

        if not args.keep_all_recent_amr:
            out_df = prune_inactive_recent_columns(
                df=out_df,
                added_cols=added_cols,
                recent_col=args.recent_col,
            )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.output, sep="\t", index=False)
    logging.info(
        "Wrote %d rows x %d columns to %s",
        len(out_df),
        len(out_df.columns),
        args.output,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())