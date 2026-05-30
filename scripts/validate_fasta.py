#!/usr/bin/env python3
"""Validate protein FASTA files before ESMFold2 prediction."""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

try:
    from rich.console import Console
    from rich.table import Table
except ImportError:
    Console = None
    Table = None

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_AA = set("BXZJUO")
DEFAULT_LONG_SEQUENCE = 1024


@dataclass
class SimpleRecord:
    id: str
    seq: str


def parse_fasta(path: Path) -> list[SimpleRecord]:
    records: list[SimpleRecord] = []
    current_id: str | None = None
    current_seq: list[str] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id is not None:
                records.append(SimpleRecord(current_id, "".join(current_seq)))
            current_id = line[1:].split()[0] or "<unnamed>"
            current_seq = []
        else:
            current_seq.append(line)
    if current_id is not None:
        records.append(SimpleRecord(current_id, "".join(current_seq)))
    return records





@dataclass
class FastaRecordStatus:
    file: Path
    name: str
    length: int
    invalid: set[str]
    ambiguous: set[str]
    warnings: list[str]

    @property
    def ok(self) -> bool:
        return not self.invalid


def discover_fastas(sequences_dir: Path) -> list[Path]:
    patterns = ("*.fasta", "*.fa")
    files: list[Path] = []
    for pattern in patterns:
        files.extend(sorted(sequences_dir.glob(pattern)))
    return sorted(set(files))


def clean_sequence(seq: object) -> str:
    return str(seq).replace(" ", "").replace("\n", "").replace("\r", "").upper()


def validate_file(path: Path, long_sequence: int = DEFAULT_LONG_SEQUENCE) -> list[FastaRecordStatus]:
    records = parse_fasta(path)
    if not records:
        return [
            FastaRecordStatus(
                file=path,
                name="<no records>",
                length=0,
                invalid={"EMPTY_FASTA"},
                ambiguous=set(),
                warnings=["No FASTA records found."],
            )
        ]

    statuses: list[FastaRecordStatus] = []
    if len(records) > 1:
        multi_warning = (
            "Multiple FASTA records detected. ESMFold2 official examples support "
            "multiple sequence inputs for complexes; this project treats records as protein chains."
        )
    else:
        multi_warning = ""

    for record in records:
        seq = clean_sequence(record.seq)
        chars = set(seq)
        invalid = chars - VALID_AA - AMBIGUOUS_AA
        ambiguous = chars & AMBIGUOUS_AA
        warnings: list[str] = []
        if multi_warning:
            warnings.append(multi_warning)
        if not seq:
            invalid.add("EMPTY_SEQUENCE")
            warnings.append("Sequence is empty.")
        if ambiguous:
            warnings.append(
                "Ambiguous or uncommon amino acid codes present: "
                + ", ".join(sorted(ambiguous))
            )
        if len(seq) > long_sequence:
            warnings.append(
                f"Long sequence length {len(seq)} exceeds warning threshold {long_sequence}."
            )
        statuses.append(
            FastaRecordStatus(
                file=path,
                name=record.id or "<unnamed>",
                length=len(seq),
                invalid=invalid,
                ambiguous=ambiguous,
                warnings=warnings,
            )
        )
    return statuses


def render(statuses: list[FastaRecordStatus]) -> None:
    if Console is None or Table is None:
        print("FASTA validation")
        for status in statuses:
            state = "OK" if status.ok else "INVALID: " + ", ".join(sorted(status.invalid))
            warnings = " | ".join(status.warnings)
            print(f"{status.file}	{status.name}	{status.length}	{state}	{warnings}")
        return

    console = Console()
    table = Table(title="FASTA validation")
    table.add_column("File")
    table.add_column("Name")
    table.add_column("Length", justify="right")
    table.add_column("Status")
    table.add_column("Warnings")

    for status in statuses:
        state = "OK" if status.ok else "INVALID: " + ", ".join(sorted(status.invalid))
        table.add_row(
            str(status.file),
            status.name,
            str(status.length),
            state,
            " | ".join(status.warnings),
        )
    console.print(table)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Validate protein FASTA files.")
    parser.add_argument("--sequences", default="sequences", help="Directory with .fasta/.fa files.")
    parser.add_argument(
        "--long-sequence",
        type=int,
        default=DEFAULT_LONG_SEQUENCE,
        help="Length threshold for warnings.",
    )
    args = parser.parse_args(argv)

    sequences_dir = Path(args.sequences)
    if not sequences_dir.exists():
        print(f"Missing sequences directory: {sequences_dir}", file=sys.stderr)
        return 2

    files = discover_fastas(sequences_dir)
    if not files:
        print(f"No .fasta or .fa files found in {sequences_dir}", file=sys.stderr)
        return 2

    statuses: list[FastaRecordStatus] = []
    for file in files:
        statuses.extend(validate_file(file, args.long_sequence))
    render(statuses)
    return 1 if any(not status.ok for status in statuses) else 0


if __name__ == "__main__":
    raise SystemExit(main())
