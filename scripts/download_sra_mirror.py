#!/usr/bin/env python3
"""Download public SRA run archives and convert selected runs to paired FASTQ."""

from __future__ import annotations

import argparse
import csv
import os
from concurrent.futures import ThreadPoolExecutor
import re
import subprocess
import sys
import tempfile


RUN_PATTERN = re.compile(r"(?:ERR|SRR)\d+\Z")


def select_runs(manifest: str, sample_limit: int) -> list[str]:
    if sample_limit < 1:
        raise ValueError("sample_limit must be at least 1")
    with open(manifest, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"sample_id", "run_accession"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"Manifest must contain {sorted(required)}")
        rows = list(reader)

    selected: dict[str, str] = {}
    seen_runs: set[str] = set()
    for row in sorted(rows, key=lambda item: (item["sample_id"], item["run_accession"])):
        sample = row["sample_id"]
        run = row["run_accession"]
        if not sample or not RUN_PATTERN.fullmatch(run):
            raise ValueError(f"Invalid sample/run accession in manifest: {sample!r}, {run!r}")
        if run in seen_runs:
            raise ValueError(f"Duplicate run accession in manifest: {run}")
        seen_runs.add(run)
        selected.setdefault(sample, run)
    if not selected:
        raise ValueError("Manifest contains no sequencing runs")
    return list(selected.values())[:sample_limit]


def sra_mirror_url(run: str) -> str:
    if not RUN_PATTERN.fullmatch(run):
        raise ValueError(f"Unsupported SRA run accession: {run}")
    return f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"


def convert_run(
    run: str,
    output_dir: str,
    work_dir: str,
    threads: int,
    fasterq_dump: str,
) -> None:
    first = os.path.join(output_dir, f"{run}_1.fastq.gz")
    second = os.path.join(output_dir, f"{run}_2.fastq.gz")
    if os.path.isfile(first) and os.path.isfile(second):
        print(f"{run}: paired FASTQ files already exist; skipping")
        return

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(work_dir, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"{run}.", dir=work_dir) as temporary:
        archive = os.path.join(temporary, f"{run}.sra")
        converted = os.path.join(temporary, "fastq")
        dump_temp = os.path.join(temporary, "vdb-tmp")
        os.makedirs(converted)
        os.makedirs(dump_temp)
        subprocess.run(
            [
                "curl", "--fail", "--location", "--retry", "5",
                "--retry-all-errors", "--connect-timeout", "30",
                "--output", archive, sra_mirror_url(run),
            ],
            check=True,
        )
        subprocess.run(
            [
                fasterq_dump, "--split-files", "--threads", str(threads),
                "--temp", dump_temp, "--outdir", converted, archive,
            ],
            check=True,
        )

        partials = []
        try:
            for mate, destination in ((1, first), (2, second)):
                source = os.path.join(converted, f"{run}_{mate}.fastq")
                if not os.path.isfile(source) or os.path.getsize(source) == 0:
                    raise ValueError(f"{run}: missing or empty paired read {mate}")
                partial = destination + ".partial"
                with open(partial, "wb") as target:
                    subprocess.run(["gzip", "-1", "-c", source], check=True, stdout=target)
                subprocess.run(["gzip", "-t", partial], check=True)
                partials.append((partial, destination))
            for partial, destination in partials:
                os.replace(partial, destination)
        finally:
            for partial, _ in partials:
                if os.path.exists(partial):
                    os.remove(partial)
    print(f"{run}: paired FASTQ files ready")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", default="metadata/samples.tsv")
    parser.add_argument("--output-dir", default="results/fastq")
    parser.add_argument("--work-dir", default="results/tmp/sra-download")
    parser.add_argument("--sample-limit", type=int, default=10)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--fasterq-dump", default="fasterq-dump")
    args = parser.parse_args()
    if args.jobs < 1 or args.threads < 1:
        parser.error("--jobs and --threads must be at least 1")

    try:
        runs = select_runs(args.manifest, args.sample_limit)
        with ThreadPoolExecutor(max_workers=args.jobs) as executor:
            futures = [
                executor.submit(
                    convert_run,
                    run,
                    args.output_dir,
                    args.work_dir,
                    args.threads,
                    args.fasterq_dump,
                )
                for run in runs
            ]
            for future in futures:
                future.result()
        return 0
    except (OSError, subprocess.CalledProcessError, ValueError) as error:
        print(f"SRA mirror download failed: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
