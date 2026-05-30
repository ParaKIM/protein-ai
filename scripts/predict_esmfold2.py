#!/usr/bin/env python3
"""Run ESMFold2 prediction using documented Biohub imports when available."""

from __future__ import annotations

import argparse
import json
import string
import sys
import time
import traceback
from dataclasses import dataclass
from pathlib import Path
from typing import Any

RUNTIME_MISSING = (
    "ESMFold2 runtime is not installed. Use Biohub/esm official installation "
    "instructions or run the Colab tutorial."
)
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


class ProteinChain:
    chain_id: str
    name: str
    sequence: str


def load_chains(fasta: Path) -> list[ProteinChain]:
    records = parse_fasta(fasta)
    if not records:
        raise ValueError(f"No FASTA records found in {fasta}")
    if len(records) > len(string.ascii_uppercase):
        raise ValueError("Too many FASTA records for automatic chain IDs A-Z.")

    chains: list[ProteinChain] = []
    for index, record in enumerate(records):
        sequence = str(record.seq).replace(" ", "").replace("\n", "").replace("\r", "").upper()
        invalid = set(sequence) - VALID_AA - AMBIGUOUS_AA
        if not sequence:
            raise ValueError(f"Empty sequence in record {record.id}")
        if invalid:
            raise ValueError(
                f"Invalid amino acid characters in {record.id}: {', '.join(sorted(invalid))}"
            )
        chains.append(
            ProteinChain(
                chain_id=string.ascii_uppercase[index],
                name=record.id or f"chain_{index + 1}",
                sequence=sequence,
            )
        )
    return chains


def warn_gpu() -> bool:
    try:
        import torch
    except ImportError:
        print("WARNING: PyTorch is not installed; local GPU execution is unavailable.", file=sys.stderr)
        return False
    has_gpu = bool(torch.cuda.is_available())
    if not has_gpu:
        print(
            "WARNING: CUDA GPU is unavailable. Full local ESMFold2 inference is not practical on CPU.",
            file=sys.stderr,
        )
    return has_gpu


def ensure_long_allowed(chains: list[ProteinChain], threshold: int, allow_long: bool) -> None:
    long_chains = [chain for chain in chains if len(chain.sequence) > threshold]
    for chain in long_chains:
        print(
            f"WARNING: {chain.name} length {len(chain.sequence)} exceeds threshold {threshold}.",
            file=sys.stderr,
        )
    if long_chains and not allow_long:
        raise ValueError("Sequence too long. Re-run with --allow-long to continue.")


def import_local_runtime() -> dict[str, Any]:
    try:
        from esm.models.esmfold2 import ESMFold2InputBuilder, ProteinInput, StructurePredictionInput
        from transformers.models.esmfold2.modeling_esmfold2 import ESMFold2Model
    except ImportError as exc:
        raise RuntimeError(RUNTIME_MISSING) from exc
    return {
        "ESMFold2InputBuilder": ESMFold2InputBuilder,
        "ProteinInput": ProteinInput,
        "StructurePredictionInput": StructurePredictionInput,
        "ESMFold2Model": ESMFold2Model,
    }


def import_biohub_runtime() -> dict[str, Any]:
    try:
        from esm.sdk.api import FoldingConfig
        from esm.sdk.forge import SequenceStructureForgeInferenceClient
        from esm.utils.structure.input_builder import ProteinInput, StructurePredictionInput
    except ImportError as exc:
        raise RuntimeError(RUNTIME_MISSING) from exc
    return {
        "FoldingConfig": FoldingConfig,
        "SequenceStructureForgeInferenceClient": SequenceStructureForgeInferenceClient,
        "ProteinInput": ProteinInput,
        "StructurePredictionInput": StructurePredictionInput,
    }


def mean_float(values: Any) -> float:
    try:
        import numpy as np
    except ImportError:
        flat = list(values)
        return float(sum(float(value) for value in flat) / len(flat))
    return float(np.asarray(values).mean())


def result_metrics(result: Any) -> dict[str, float | None]:
    metrics: dict[str, float | None] = {"plddt_mean": None, "ptm": None, "iptm": None}
    if hasattr(result, "plddt"):
        metrics["plddt_mean"] = mean_float(result.plddt)
    if hasattr(result, "ptm"):
        metrics["ptm"] = float(result.ptm)
    if hasattr(result, "iptm"):
        metrics["iptm"] = float(result.iptm)
    return metrics


def result_structure_text(result: Any) -> tuple[str, str]:
    complex_obj = getattr(result, "complex", None)
    if complex_obj is None:
        raise RuntimeError("ESMFold2 result did not include a complex structure object.")
    if hasattr(complex_obj, "to_mmcif"):
        return complex_obj.to_mmcif(), ".cif"
    if hasattr(complex_obj, "to_pdb"):
        return complex_obj.to_pdb(), ".pdb"
    raise RuntimeError("ESMFold2 structure object cannot export mmCIF or PDB.")


def run_local(chains: list[ProteinChain], args: argparse.Namespace) -> tuple[str, str, dict[str, Any]]:
    if not warn_gpu():
        raise RuntimeError("CUDA GPU is unavailable. Use the Biohub Platform SDK, Colab tutorial, or Modal GPU example.")
    runtime = import_local_runtime()
    protein_inputs = [
        runtime["ProteinInput"](id=chain.chain_id, sequence=chain.sequence) for chain in chains
    ]
    spi = runtime["StructurePredictionInput"](sequences=protein_inputs)
    model = runtime["ESMFold2Model"].from_pretrained(args.model).cuda().eval()
    result = runtime["ESMFold2InputBuilder"]().fold(
        model,
        spi,
        num_loops=args.num_loops,
        num_sampling_steps=args.num_sampling_steps,
        num_diffusion_samples=args.num_diffusion_samples,
        seed=args.seed,
    )
    text, suffix = result_structure_text(result)
    return text, suffix, result_metrics(result)


def run_biohub(chains: list[ProteinChain], args: argparse.Namespace) -> tuple[str, str, dict[str, Any]]:
    token = args.token
    if not token:
        raise RuntimeError("Biohub Platform execution requires --token with the official Biohub API token.")
    runtime = import_biohub_runtime()
    protein_inputs = [
        runtime["ProteinInput"](id=chain.chain_id, sequence=chain.sequence) for chain in chains
    ]
    spi = runtime["StructurePredictionInput"](sequences=protein_inputs)
    config = runtime["FoldingConfig"](
        num_loops=args.num_loops,
        num_sampling_steps=args.num_sampling_steps,
    )
    client = runtime["SequenceStructureForgeInferenceClient"](
        model=args.biohub_model,
        url=args.biohub_url,
        token=token,
    )
    result = client.fold_all_atom(spi, config=config)
    text, suffix = result_structure_text(result)
    return text, suffix, result_metrics(result)


def safe_stem(path: Path) -> str:
    allowed = set(string.ascii_letters + string.digits + "._-")
    return "".join(ch if ch in allowed else "_" for ch in path.stem)


def write_metadata(
    path: Path,
    *,
    fasta: Path,
    backend: str,
    output_file: Path | None,
    chains: list[ProteinChain],
    metrics: dict[str, Any] | None,
    status: str,
    error: str | None = None,
    started_at: float,
) -> None:
    payload = {
        "fasta": str(fasta),
        "backend": backend,
        "output_file": str(output_file) if output_file else None,
        "chains": [
            {"id": chain.chain_id, "name": chain.name, "length": len(chain.sequence)}
            for chain in chains
        ],
        "metrics": metrics or {},
        "status": status,
        "error": error,
        "elapsed_seconds": round(time.time() - started_at, 3),
    }
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def predict(args: argparse.Namespace) -> int:
    started_at = time.time()
    fasta = Path(args.fasta)
    out_dir = Path(args.out)
    results_dir = Path(args.results)
    out_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    metadata_path = results_dir / f"{safe_stem(fasta)}.json"

    chains: list[ProteinChain] = []
    output_file: Path | None = None
    try:
        chains = load_chains(fasta)
        ensure_long_allowed(chains, args.long_sequence, args.allow_long)

        errors: list[str] = []
        backends = ["local", "biohub"] if args.backend == "auto" else [args.backend]
        
        for backend in backends:
            try:
                if backend == "local":
                    structure_text, suffix, metrics = run_local(chains, args)
                elif backend == "biohub":
                    structure_text, suffix, metrics = run_biohub(chains, args)
                else:
                    raise ValueError(f"Unsupported backend: {backend}")
                output_file = out_dir / f"{safe_stem(fasta)}{suffix}"
                output_file.write_text(structure_text, encoding="utf-8")
                write_metadata(
                    metadata_path,
                    fasta=fasta,
                    backend=backend,
                    output_file=output_file,
                    chains=chains,
                    metrics=metrics,
                    status="success",
                    started_at=started_at,
                )
                print(f"Wrote structure: {output_file}")
                print(f"Wrote metadata: {metadata_path}")
                return 0
            except RuntimeError as exc:
                errors.append(f"{backend}: {exc}")
                if args.backend != "auto":
                    raise

        raise RuntimeError("; ".join(errors) if errors else "No backend attempted.")
    except Exception as exc:
        message = str(exc)
        print(message, file=sys.stderr)
        if args.debug:
            traceback.print_exc()
        write_metadata(
            metadata_path,
            fasta=fasta,
            backend=args.backend,
            output_file=output_file,
            chains=chains,
            metrics=None,
            status="failed",
            error=message,
            started_at=started_at,
        )
        return 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Predict protein structures with ESMFold2.")
    parser.add_argument("--fasta", default="sequences/example.fasta", help="Input FASTA file.")
    parser.add_argument("--out", default="pdb", help="Output directory for .cif/.pdb files.")
    parser.add_argument("--results", default="results", help="Directory for JSON metadata.")
    parser.add_argument("--backend", choices=["auto", "local", "biohub"], default="auto")
    parser.add_argument("--model", default="biohub/ESMFold2", help="Hugging Face model id.")
    parser.add_argument("--biohub-model", default="esmfold2-fast-2026-05")
    parser.add_argument("--biohub-url", default="https://biohub.ai")
    parser.add_argument("--token", default=None, help="Biohub API token passed to the official client token argument.")
    parser.add_argument("--num-loops", type=int, default=3)
    parser.add_argument("--num-sampling-steps", type=int, default=50)
    parser.add_argument("--num-diffusion-samples", type=int, default=1)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--long-sequence", type=int, default=DEFAULT_LONG_SEQUENCE)
    parser.add_argument("--allow-long", action="store_true")
    parser.add_argument("--debug", action="store_true")
    return parser


def main(argv: list[str] | None = None) -> int:
    return predict(build_parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
