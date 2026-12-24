#!/usr/bin/env python3
"""Discover and save available NCBI Pathogen Detection isolate fields for maintenance and troubleshooting."""

import argparse
import json
import logging
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

URL = "https://www.ncbi.nlm.nih.gov/pathogens/pathogens-srv/"

HEADERS = {
    "User-Agent": "Mozilla/5.0",
    "Referer": "https://www.ncbi.nlm.nih.gov/pathogens/isolates/",
}

DEFAULT_OUTPUT = Path("assets/pd_isolate_fields.json")


def configure_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(message)s",
        stream=sys.stderr,
    )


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


def extract_rows(payload: dict[str, Any]) -> list[dict[str, Any]]:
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
                    if key in ng and isinstance(ng[key], list):
                        return ng[key]
        if isinstance(ng, list):
            return ng

    data = payload.get("data")
    if isinstance(data, list):
        return data
    if isinstance(data, dict):
        for key in ("content", "rows", "items"):
            if key in data and isinstance(data[key], list):
                return data[key]

    return []


def collect_nested_keys(obj: Any, prefix: str = "", out: Optional[set[str]] = None) -> set[str]:
    """Recursively collect dot-separated keys from dict records."""
    if out is None:
        out = set()
    if isinstance(obj, dict):
        for key, value in obj.items():
            full_key = f"{prefix}.{key}" if prefix else str(key)
            out.add(full_key)
            if isinstance(value, dict):
                collect_nested_keys(value, full_key, out)
    return out


def fetch_probe_page(
    session: requests.Session,
    filter_expr: str,
    start: int,
    limit: int,
    fl_value: str,
) -> dict[str, Any]:
    """Fetch a single probe page from pathogens-srv."""
    payload = {
        "action": "retrieve",
        "collection": "isolates",
        "fq": "",
        "facets": "",
        "use_selection": "off",
        "user": "",
        "key": "",
        "page": (start // limit) + 1,
        "start": start,
        "limit": limit,
        "filter": filter_expr,
        "fl": fl_value,
    }

    for attempt in range(3):
        try:
            response = session.post(URL, data=payload, headers=HEADERS, timeout=60)
            response.raise_for_status()
            parsed = response.json()
            return parsed if isinstance(parsed, dict) else {}
        except (requests.exceptions.ChunkedEncodingError, requests.exceptions.ConnectionError):
            logging.warning("Connection blip at start=%d. Retrying (%d/3)...", start, attempt + 1)
            time.sleep(3)

    raise ConnectionError(f"Failed to fetch probe page at start={start} after retries.")


def discover_fields(
    filter_expr: str,
    fl_candidates: list[str],
    pages: int,
    limit: int,
    include_nested: bool,
) -> dict[str, Any]:
    """Probe pathogens-srv across candidate fl values and pages to build a field inventory."""
    session = get_session()
    top_level_keys: set[str] = set()
    nested_keys: set[str] = set()
    counts: dict[str, int] = {}
    used_fl: Optional[str] = None
    sample_row_count = 0
    response_top_keys: list[str] = []

    for fl_value in fl_candidates:
        logging.info("Probing with fl=%r (filter=%r, pages=%d, limit=%d)...", fl_value, filter_expr, pages, limit)
        candidate_rows: list[dict[str, Any]] = []
        ok = False

        for page_idx in range(pages):
            start = page_idx * limit
            payload = fetch_probe_page(
                session=session,
                filter_expr=filter_expr,
                start=start,
                limit=limit,
                fl_value=fl_value,
            )
            if not response_top_keys and payload:
                response_top_keys = sorted(payload.keys())

            rows = extract_rows(payload)
            if not rows:
                break
            ok = True
            candidate_rows.extend(rows)
            if len(rows) < limit:
                break

        if ok and candidate_rows:
            used_fl = fl_value
            sample_row_count = len(candidate_rows)
            for row in candidate_rows:
                if not isinstance(row, dict):
                    continue
                for key, value in row.items():
                    top_level_keys.add(key)
                    if value is not None and value != "" and value != []:
                        counts[key] = counts.get(key, 0) + 1
                if include_nested:
                    nested_keys.update(collect_nested_keys(row))
            break

    if used_fl is None:
        raise RuntimeError("No rows returned for any fl candidate; try a broader --filter (e.g. '*').")

    fields_sorted = sorted(top_level_keys)
    coverage = {
        key: {
            "non_empty_rows": counts.get(key, 0),
            "coverage_ratio": round(counts.get(key, 0) / sample_row_count, 4),
        }
        for key in fields_sorted
    }

    result: dict[str, Any] = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "endpoint": URL,
        "collection": "isolates",
        "filter": filter_expr,
        "fl_used": used_fl,
        "sampled_rows": sample_row_count,
        "response_top_level_keys": response_top_keys,
        "field_count": len(fields_sorted),
        "fields": fields_sorted,
        "coverage": coverage,
    }
    if include_nested:
        result["nested_fields"] = sorted(nested_keys)

    return result


def write_outputs(report: dict[str, Any], output_path: Path, txt_path: Optional[Path]) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    logging.info("Wrote %d fields to %s", report["field_count"], output_path)

    if txt_path is not None:
        txt_path.parent.mkdir(parents=True, exist_ok=True)
        txt_path.write_text("\n".join(report["fields"]) + "\n", encoding="utf-8")
        logging.info("Wrote plain field list to %s", txt_path)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Discover NCBI Pathogen Detection isolate fields and save to assets/."
    )
    parser.add_argument(
        "--filter",
        default="*",
        help="Query filter expression for pathogens-srv (default: '*' or a BioProject like 'PRJNA292661').",
    )
    parser.add_argument(
        "--fl",
        default="*,",
        help="Comma-separated fl probe candidates tried in order (default: '*,' tries '*' then '').",
    )
    parser.add_argument(
        "--pages",
        type=int,
        default=5,
        help="Number of pages to sample for sparse-field union (default: 5).",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=200,
        help="Rows per probe page (default: 200).",
    )
    parser.add_argument(
        "--include-nested",
        action="store_true",
        help="Also record dot-separated nested dict keys in the JSON report.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT,
        help=f"Output JSON path (default: {DEFAULT_OUTPUT}).",
    )
    parser.add_argument(
        "--txt-output",
        type=Path,
        default=None,
        help="Optional plain-text output (one field name per line).",
    )
    parser.add_argument(
        "--print-only",
        action="store_true",
        help="Print field names to stdout without writing files.",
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

    fl_candidates = [part.strip() for part in args.fl.split(",")]
    if not fl_candidates:
        fl_candidates = ["*", ""]

    try:
        report = discover_fields(
            filter_expr=args.filter,
            fl_candidates=fl_candidates,
            pages=max(1, args.pages),
            limit=max(1, args.limit),
            include_nested=args.include_nested,
        )
    except Exception as exc:
        logging.error("%s", exc)
        return 1

    if args.print_only:
        print("\n".join(report["fields"]))
        return 0

    write_outputs(report, output_path=args.output, txt_path=args.txt_output)
    return 0


if __name__ == "__main__":
    sys.exit(main())