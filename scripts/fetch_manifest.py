#!/usr/bin/env python3
"""Download paired-end runs for ERP014555 (ENA API alias PRJEB13017)."""

from __future__ import annotations

import argparse
import csv
import io
import sys
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/search"
PROJECT = "PRJEB13017"
FIELDS = ("run_accession", "sample_accession", "sample_title", "fastq_ftp")


def paired_fastq_urls(value: str) -> tuple[str, str]:
    """Return two HTTPS URLs, rejecting runs without paired FASTQ files."""
    urls = value.strip().split(";")
    if len(urls) != 2 or not all(urls):
        raise ValueError(f"Expected paired FASTQ URLs, got: {value!r}")
    return tuple(
        "https://" + url.removeprefix("https://").removeprefix("ftp://")
        for url in urls
    )  # type: ignore[return-value]


def fetch_rows() -> list[dict[str, str]]:
    params = {
        "result": "read_run",
        "query": f'study_accession="{PROJECT}"',
        "fields": ",".join(FIELDS),
        "format": "tsv",
        "limit": "0",
    }
    request = Request(
        f"{ENA_URL}?{urlencode(params)}",
        headers={"User-Agent": "yeast1002-snakemake-pipeline/1.0"},
    )
    with urlopen(request, timeout=60) as response:
        content = response.read().decode("utf-8")
    rows = list(csv.DictReader(io.StringIO(content), delimiter="\t"))
    if not rows:
        raise RuntimeError(f"ENA returned no runs for {PROJECT}")
    return rows


def write_manifest(output: str, limit: int | None = None) -> int:
    rows = fetch_rows()
    parsed: list[dict[str, str]] = []
    for row in rows:
        try:
            fastq_1, fastq_2 = paired_fastq_urls(row.get("fastq_ftp", ""))
        except ValueError:
            continue
        parsed.append(
            {
                "sample_id": row["sample_accession"],
                "run_accession": row["run_accession"],
                "sample_accession": row["sample_accession"],
                "sample_title": row["sample_title"],
                "fastq_1_url": fastq_1,
                "fastq_2_url": fastq_2,
            }
        )
    parsed.sort(key=lambda item: (item["sample_id"], item["run_accession"]))
    if limit is not None:
        parsed = parsed[:limit]
    if not parsed:
        raise RuntimeError("No paired-end FASTQ runs were returned by ENA")

    fieldnames = (
        "sample_id",
        "run_accession",
        "sample_accession",
        "sample_title",
        "fastq_1_url",
        "fastq_2_url",
    )
    with open(output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(parsed)
    return len(parsed)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", default="metadata/samples.tsv")
    parser.add_argument("--limit", type=int, help="Keep only the first N runs")
    args = parser.parse_args()
    if args.limit is not None and args.limit < 1:
        parser.error("--limit must be a positive integer")
    try:
        count = write_manifest(args.output, args.limit)
    except (OSError, URLError, RuntimeError, KeyError) as error:
        print(f"Error creating ENA manifest: {error}", file=sys.stderr)
        return 1
    print(f"Wrote {count} paired-end runs to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
