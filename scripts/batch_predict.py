#!/usr/bin/env python3
"""Batch ESMFold2 predictions for every FASTA file in a directory."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import time
from pathlib import Path


def discover_fastas(sequences_dir: Path) -> list[Path]:
    files: list[Path] = []
    for pattern in ("*.fasta", "*.fa"):
        files.extend(sequences_dir.glob(pattern))
    return sorted(set(files))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run ESMFold2 prediction for all FASTA files.")
    parser.add_argument("--sequences", default="sequences")
    parser.add_argument("--out", default="pdb")
    parser.add_argument("--results", default="results")
    parser.add_argument("--backend", choices=["auto", "local", "biohub"], default="auto")
    parser.add_argument("--allow-long", action="store_true")
    parser.add_argument("--long-sequence", type=int, default=1024)
    args = parser.parse_args(argv)

    sequences_dir = Path(args.sequences)
    results_dir = Path(args.results)
    results_dir.mkdir(parents=True, exist_ok=True)

    files = discover_fastas(sequences_dir)
    if not files:
        print(f"No .fasta or .fa files found in {sequences_dir}", file=sys.stderr)
        return 2

    summary_rows: list[dict[str, object]] = []
    script = Path(__file__).with_name("predict_esmfold2.py")

    for fasta in files:
        started = time.time()
        cmd = [
            sys.executable,
            str(script),
            "--fasta",
            str(fasta),
            "--out",
            args.out,
            "--results",
            args.results,
            "--backend",
            args.backend,
            "--long-sequence",
            str(args.long_sequence),
        ]
        if args.allow_long:
            cmd.append("--allow-long")

        print(f"Running: {' '.join(cmd)}")
        completed = subprocess.run(cmd, text=True, capture_output=True, check=False)
        if completed.stdout:
            print(completed.stdout)
        if completed.stderr:
            print(completed.stderr, file=sys.stderr)

        summary_rows.append(
            {
                "fasta": str(fasta),
                "returncode": completed.returncode,
                "status": "success" if completed.returncode == 0 else "failed",
                "elapsed_seconds": round(time.time() - started, 3),
            }
        )

    summary_path = results_dir / "batch_summary.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["fasta", "returncode", "status", "elapsed_seconds"],
        )
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"Wrote batch summary: {summary_path}")

    return 1 if any(row["returncode"] != 0 for row in summary_rows) else 0


if __name__ == "__main__":
    raise SystemExit(main())
