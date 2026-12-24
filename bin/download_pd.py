#!/usr/bin/env python3
"""Fetch NCBI Pathogen Detection isolate records for one or more BioProjects and a date range."""

import argparse
import json
import logging
import sys
import time
from pathlib import Path
from typing import Optional

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

URL = "https://www.ncbi.nlm.nih.gov/pathogens/pathogens-srv/"

HEADERS = {
    "User-Agent": "Mozilla/5.0",
    "Referer": "https://www.ncbi.nlm.nih.gov/pathogens/isolates/",
}

FIELDS_TO_EXTRACT = [
    "asm_acc",
    "isolate_identifiers",
    "biosample_acc",
    "bioproject_acc",
    "Run",
    "AMR_genotypes",
    "collection_date",
    "target_creation_date",
    "isolation_source",
    "taxgroup_name",
    "taxgroup_name_short",
    "kmer_group",
    "erd_group",
    'target_acc',
    "geo_loc_name",
]


def configure_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stderr,
    )


def parse_bioprojects(raw_bioprojects: str) -> list[str]:
    """Split a comma-separated BioProject string into a deduplicated, ordered list."""
    seen = set()
    accessions = []
    for item in raw_bioprojects.split(","):
        acc = item.strip()
        if acc and acc not in seen:
            seen.add(acc)
            accessions.append(acc)
    if not accessions:
        raise ValueError("At least one valid BioProject accession must be provided.")
    return accessions


def parse_utc_date(value: str, is_end: bool = False) -> pd.Timestamp:
    """Parse a date or datetime string into a UTC Timestamp."""
    ts = pd.Timestamp(value)
    if ts.tzinfo is None:
        ts = ts.tz_localize("UTC")
    else:
        ts = ts.tz_convert("UTC")

    if is_end and len(value.strip()) <= 10:
        ts = ts.normalize() + pd.Timedelta(hours=23, minutes=59, seconds=59)
    return ts


def get_session() -> requests.Session:
    """Create a requests session with retry logic for transient server errors."""
    session = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=2,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=None,
    )
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    return session


def extract_rows(payload: dict) -> list:
    """Extract record rows from the NCBI Pathogen Detection API response."""
    if "ngout" in payload:
        ng = payload["ngout"]
        if isinstance(ng, str):
            ng = json.loads(ng)
        if isinstance(ng, dict):
            if "data" in ng:
                ng = ng["data"]
            if isinstance(ng, dict):
                for key in ("content", "rows", "items"):
                    if key in ng:
                        return ng[key]
        if isinstance(ng, list):
            return ng

    data = payload.get("data")
    if isinstance(data, list):
        return data
    if isinstance(data, dict):
        for key in ("content", "rows", "items"):
            if key in data:
                return data[key]

    return []


def fetch_page(
    session: requests.Session,
    accession: str,
    start: int,
    limit: int = 500,
    fq_custom: Optional[str] = None,
) -> list:
    """Fetch a single paginated result set from the API."""
    payload = {
        "action": "retrieve",
        "collection": "isolates",
        "fq": fq_custom if fq_custom else "",
        "facets": "",
        "use_selection": "off",
        "user": "",
        "key": "",
        "page": (start // limit) + 1,
        "start": start,
        "limit": limit,
        "filter": accession,
        "fl": ",".join(FIELDS_TO_EXTRACT),
    }

    for attempt in range(3):
        try:
            response = session.post(URL, data=payload, headers=HEADERS, timeout=60)
            response.raise_for_status()
            rows = extract_rows(response.json())
            return rows if isinstance(rows, list) else []
        except (requests.exceptions.ChunkedEncodingError, requests.exceptions.ConnectionError):
            logging.warning(
                "[%s] Connection blip at row %d. Retrying (%d/3)...",
                accession,
                start,
                attempt + 1,
            )
            time.sleep(5)

    raise ConnectionError(
        f"[{accession}] Failed to fetch data at start={start} after retries."
    )


def fetch_single_bioproject(
    session: requests.Session,
    accession: str,
    min_date: pd.Timestamp,
    max_date: pd.Timestamp,
    organism: Optional[str] = None,
    limit: int = 500,
) -> list[dict]:
    """Fetch all rows for a single BioProject across [min_date, max_date]."""
    bp_rows = []
    first_month = min_date.to_period("M").to_timestamp().tz_localize("UTC")
    month_starts = pd.date_range(start=first_month, end=max_date, freq="MS")

    logging.info(
        "[%s] Starting fetch from %s to %s...",
        accession,
        min_date.strftime("%Y-%m-%d %H:%M:%SZ"),
        max_date.strftime("%Y-%m-%d %H:%M:%SZ"),
    )

    for m_start in month_starts:
        m_end_default = (m_start + pd.offsets.MonthEnd(1)).replace(
            hour=23, minute=59, second=59
        )
        win_start = max(m_start, min_date)
        win_end = min(m_end_default, max_date)

        if win_start > win_end:
            continue

        s_str = win_start.strftime("%Y-%m-%dT%H:%M:%SZ")
        e_str = win_end.strftime("%Y-%m-%dT%H:%M:%SZ")

        fq_parts = [f"target_creation_date:[{s_str} TO {e_str}]"]
        if organism:
            fq_parts.append(f'taxgroup_name:"{organism}"')
        fq_custom = " AND ".join(fq_parts)

        window_label = f"{s_str}..{e_str}"
        start = 0
        window_rows = 0

        while True:
            rows = fetch_page(session, accession, start, limit=limit, fq_custom=fq_custom)
            if not rows:
                break

            bp_rows.extend(rows)
            window_rows += len(rows)

            if len(rows) < limit:
                break

            start += limit

        if window_rows > 0:
            logging.info(
                "  [%s | %s] Fetched %s records (BioProject total: %s)",
                accession,
                window_label,
                f"{window_rows:,}",
                f"{len(bp_rows):,}",
            )

    logging.info("[%s] Finished fetching %s raw records.", accession, f"{len(bp_rows):,}")
    return bp_rows


def download_pd_table(
    accessions: list[str],
    min_date: pd.Timestamp,
    max_date: pd.Timestamp,
    organism: Optional[str] = None,
    limit: int = 500,
) -> pd.DataFrame:
    """Download and deduplicate isolate records for each BioProject one at a time."""
    if min_date > max_date:
        raise ValueError(f"min-date ({min_date}) cannot be after max-date ({max_date}).")

    session = get_session()
    all_rows = []

    for idx, accession in enumerate(accessions, start=1):
        logging.info("Processing BioProject %d/%d: %s", idx, len(accessions), accession)
        bp_rows = fetch_single_bioproject(
            session=session,
            accession=accession,
            min_date=min_date,
            max_date=max_date,
            organism=organism,
            limit=limit,
        )
        all_rows.extend(bp_rows)

    if not all_rows:
        logging.info("No records matched the query across any BioProject.")
        return pd.DataFrame(columns=FIELDS_TO_EXTRACT)

    df = pd.DataFrame(all_rows)

    if "biosample_acc" in df.columns:
        duplicate_mask = df.duplicated(subset=["biosample_acc"], keep=False)
        duplicate_df = df[duplicate_mask].sort_values(
            by=["biosample_acc", "target_creation_date"]
        )

        if not duplicate_df.empty:
            num_dup_samples = duplicate_df["biosample_acc"].nunique()
            num_dup_rows = len(duplicate_df)
            logging.info(
                "Found %s BioSamples with multiple records (%s total rows).",
                f"{num_dup_samples:,}",
                f"{num_dup_rows:,}",
            )

            sample_accs = duplicate_df["biosample_acc"].unique()[:3]
            sample_rows = duplicate_df[duplicate_df["biosample_acc"].isin(sample_accs)]
            cols_to_show = [
                c
                for c in [
                    "biosample_acc",
                    "bioproject_acc",
                    "target_creation_date",
                    "collection_date",
                    "Run",
                    "asm_acc",
                ]
                if c in sample_rows.columns
            ]
            logging.info(
                "\n--- SAMPLE DUPLICATED RECORDS ---\n%s\n---------------------------------",
                sample_rows[cols_to_show].to_string(index=False),
            )

        sort_cols = ["target_creation_date"] if "target_creation_date" in df.columns else []
        if sort_cols:
            df = df.sort_values(by=sort_cols, ascending=True)
        df = df.drop_duplicates(subset=["biosample_acc"], keep="first")

    logging.info("Download complete. Total unique records: %s", f"{len(df):,}")
    return df


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Fetch NCBI Pathogen Detection isolate tables for one or more BioProjects."
    )
    parser.add_argument(
        "--bioproject",
        required=True,
        help="One or more comma-separated NCBI BioProject accessions (e.g., PRJNA292661,PRJNA123456).",
    )
    parser.add_argument(
        "--min-date",
        default="2016-07-01",
        help="Minimum target_creation_date in YYYY-MM-DD or ISO format (default: 2016-07-01).",
    )
    parser.add_argument(
        "--max-date",
        default=None,
        help="Maximum target_creation_date in YYYY-MM-DD or ISO format (default: current UTC date/time).",
    )
    parser.add_argument(
        "--organism",
        default=None,
        help="Optional taxgroup_name filter (e.g., 'Salmonella enterica').",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=500,
        help="Records per page request (default: 500).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("pathogen_isolates.csv"),
        help="Output CSV path (default: pathogen_isolates.csv).",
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
        accessions = parse_bioprojects(args.bioproject)
        min_ts = parse_utc_date(args.min_date, is_end=False)
        max_ts = (
            parse_utc_date(args.max_date, is_end=True)
            if args.max_date
            else pd.Timestamp.now("UTC")
        )
        df = download_pd_table(
            accessions=accessions,
            min_date=min_ts,
            max_date=max_ts,
            organism=args.organism,
            limit=args.limit,
        )
    except Exception as exc:
        logging.error("%s", exc)
        return 1

    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)
    logging.info("Wrote output to %s", args.output)
    return 0


if __name__ == "__main__":
    sys.exit(main())