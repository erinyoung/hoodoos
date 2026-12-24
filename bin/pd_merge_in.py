#!/usr/bin/env python3
"""Merge an input sample table with NCBI Pathogen Detection isolate records."""

import argparse
import csv
import logging
import re
import sys
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

FULL_DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")


def configure_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stderr,
    )


def read_table(path: Path, sep: Optional[str] = None) -> pd.DataFrame:
    """Read a TSV or CSV table, auto-detecting delimiter from content or extension."""
    if sep is None:
        with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            sample = "".join(fh.readline() for _ in range(5))
        if sample:
            try:
                dialect = csv.Sniffer().sniff(sample, delimiters=[",", "\t", ";"])
                sep = dialect.delimiter
            except csv.Error:
                sep = (
                    "\t"
                    if "\t" in sample and sample.count("\t") > sample.count(",")
                    else ","
                )
        else:
            sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","

    df = pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)
    df.columns = [str(c).strip() for c in df.columns]
    return df


def resolve_col(
    df: pd.DataFrame, preferred: Optional[str], fallback: str, label: str
) -> str:
    """Use the designated column if provided, otherwise fall back to the default."""
    col_name = preferred if preferred else fallback
    if col_name in df.columns:
        return col_name
    raise KeyError(
        f"Column '{col_name}' not found in {label}. Available: {list(df.columns)}"
    )


def extract_full_date_str(val: object) -> Optional[str]:
    """Return YYYY-MM-DD if val is a full date or ISO timestamp, else None."""
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return None
    s = str(val).strip()
    if not s or s.lower() in {"na", "nan", "none", "null", "not collected", "missing"}:
        return None
    if FULL_DATE_RE.match(s):
        return s
    m = re.match(r"^(\d{4}-\d{2}-\d{2})[T\s]", s)
    if m:
        return m.group(1)
    parsed = pd.to_datetime(s, errors="coerce", utc=True)
    if pd.isna(parsed):
        return None
    if re.search(r"\d{4}[-/]\d{1,2}[-/]\d{1,2}", s) or re.search(
        r"[A-Za-z]{3,}\s+\d{1,2},?\s+\d{4}", s
    ):
        return parsed.strftime("%Y-%m-%d")
    return None


def resolve_collection_dates(df: pd.DataFrame) -> pd.Series:
    """Use full-date collection_date when available; otherwise fall back to target_creation_date."""
    col_series = (
        df["collection_date"]
        if "collection_date" in df.columns
        else pd.Series([""] * len(df), index=df.index)
    )
    sub_series = (
        df["target_creation_date"]
        if "target_creation_date" in df.columns
        else pd.Series([""] * len(df), index=df.index)
    )

    resolved = []
    for c_val, s_val in zip(col_series, sub_series):
        c_full = extract_full_date_str(c_val)
        if c_full:
            resolved.append(c_full)
            continue

        s_full = extract_full_date_str(s_val)
        resolved.append(s_full if s_full else "")

    return pd.Series(resolved, index=df.index, dtype="object")


def compute_recent_flag(
    resolved_dates: pd.Series,
    recent_months: Optional[int],
    anchor_date: Optional[str] = None,
) -> pd.Series:
    """Mark samples within `recent_months` prior to anchor_date (or today UTC) as boolean."""
    if recent_months is None or recent_months <= 0:
        return pd.Series(
            [False] * len(resolved_dates), index=resolved_dates.index, dtype=bool
        )

    if anchor_date:
        anchor = pd.to_datetime(anchor_date, errors="coerce", utc=True)
        if pd.isna(anchor):
            anchor = pd.Timestamp.now(tz="UTC").normalize()
        else:
            anchor = anchor.normalize()
    else:
        anchor = pd.Timestamp.now(tz="UTC").normalize()

    cutoff = anchor - pd.DateOffset(months=recent_months)
    parsed = pd.to_datetime(
        resolved_dates, format="%Y-%m-%d", errors="coerce", utc=True
    )
    return (parsed >= cutoff).fillna(False).astype(bool)


def merge_tables(
    input_df: pd.DataFrame,
    pd_df: pd.DataFrame,
    input_biosample_col: Optional[str] = None,
    pd_biosample_col: Optional[str] = None,
    recent_months: Optional[int] = None,
    max_date: Optional[str] = None,
) -> pd.DataFrame:
    in_key = resolve_col(
        input_df,
        input_biosample_col,
        "BioSample Accession",
        "input table",
    )
    pd_key = resolve_col(
        pd_df,
        pd_biosample_col,
        "biosample_acc",
        "Pathogen Detection table",
    )

    input_work = input_df.copy()
    input_work["_join_key"] = input_work[in_key].astype(str).str.strip()

    pd_work = pd_df.copy()
    pd_work["_join_key"] = pd_work[pd_key].astype(str).str.strip()

    # Keep only PD rows matching input biosamples, deduplicated by join key
    input_keys = set(k for k in input_work["_join_key"] if k)
    pd_matched = pd_work[pd_work["_join_key"].isin(input_keys)].copy()
    if "target_creation_date" in pd_matched.columns:
        pd_matched = pd_matched.sort_values(by="target_creation_date", ascending=True)
    pd_matched = pd_matched.drop_duplicates(subset=["_join_key"], keep="first")

    # Left merge so every input row is retained, even when unmatched in PD
    merged = input_work.merge(
        pd_matched,
        on="_join_key",
        how="left",
        suffixes=("", "_pd"),
    )

    merged.drop(columns=["_join_key"], inplace=True)
    if in_key != pd_key and pd_key in merged.columns:
        merged[in_key] = (
            merged[in_key].replace("", np.nan).fillna(merged[pd_key]).fillna("")
        )
        merged.drop(columns=[pd_key], inplace=True)
    elif f"{in_key}_pd" in merged.columns:
        merged.drop(columns=[f"{in_key}_pd"], inplace=True)

    merged["collection_date_resolved"] = resolve_collection_dates(merged)
    merged["year_month"] = np.where(
        merged["collection_date_resolved"].str.len() >= 7,
        merged["collection_date_resolved"].str.slice(0, 7),
        "",
    )
    merged["is_recent"] = compute_recent_flag(
        merged["collection_date_resolved"],
        recent_months=recent_months,
        anchor_date=max_date,
    )

    merged = merged.fillna("")
    return merged


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Merge input sample table with Pathogen Detection CSV."
    )
    parser.add_argument(
        "--input_tsv",
        "--input-tsv",
        dest="input_tsv",
        type=Path,
        required=True,
        help="Input TSV/CSV sample table.",
    )
    parser.add_argument(
        "--pd_csv",
        "--pd-csv",
        dest="pd_csv",
        type=Path,
        required=True,
        help="Pathogen Detection CSV file.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("merged_input.csv"),
        help="Output CSV path (default: merged_input.csv).",
    )
    parser.add_argument(
        "--biosample-col",
        dest="biosample_col",
        default=None,
        help="Biosample column name in the input table (default: BioSample Accession).",
    )
    parser.add_argument(
        "--pd-biosample-col",
        dest="pd_biosample_col",
        default=None,
        help="Biosample column name in the PD CSV (default: biosample_acc).",
    )
    parser.add_argument(
        "--recent-months",
        dest="recent_months",
        type=int,
        default=None,
        help="Window in months for marking is_recent=True (e.g., 3 or 6).",
    )
    parser.add_argument(
        "--max-date",
        dest="max_date",
        default=None,
        help="Optional anchor date (YYYY-MM-DD) for recent-months calculation.",
    )
    parser.add_argument(
        "--input-sep",
        dest="input_sep",
        default=None,
        help="Explicit delimiter for input file (default: auto-detect).",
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
    configure_logging(verbose=args.verbose)

    try:
        input_df = read_table(args.input_tsv, sep=args.input_sep)
        pd_df = read_table(args.pd_csv, sep=",")
        merged_df = merge_tables(
            input_df=input_df,
            pd_df=pd_df,
            input_biosample_col=args.biosample_col,
            pd_biosample_col=args.pd_biosample_col,
            recent_months=args.recent_months,
            max_date=args.max_date,
        )
    except Exception as exc:
        logging.error("%s", exc)
        return 1

    args.output.parent.mkdir(parents=True, exist_ok=True)
    merged_df.to_csv(args.output, sep="\t", index=False)
    logging.info("Wrote %d rows to %s", len(merged_df), args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
    