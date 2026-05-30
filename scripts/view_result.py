#!/usr/bin/env python3
"""Create a simple local index for predicted PDB/CIF files."""

from __future__ import annotations

import argparse
import html
from pathlib import Path


def discover_structures(pdb_dir: Path) -> list[Path]:
    files: list[Path] = []
    for pattern in ("*.pdb", "*.cif", "*.mmcif"):
        files.extend(pdb_dir.glob(pattern))
    return sorted(set(files))


def write_html(structures: list[Path], output: Path) -> None:
    rows = []
    for path in structures:
        rel = path.as_posix()
        rows.append(
            "<tr>"
            f"<td>{html.escape(path.name)}</td>"
            f"<td><a href='../{html.escape(rel)}'>{html.escape(rel)}</a></td>"
            "<td>Open with Mol* Viewer, PyMOL, or ChimeraX</td>"
            "</tr>"
        )
    body = "\n".join(rows) if rows else "<tr><td colspan='3'>No PDB/CIF files found.</td></tr>"
    document = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>ESMFold2 Results</title>
  <style>
    body {{ font-family: Arial, sans-serif; margin: 2rem; line-height: 1.5; }}
    table {{ border-collapse: collapse; width: 100%; }}
    th, td {{ border: 1px solid #ddd; padding: 0.5rem; text-align: left; }}
    th {{ background: #f3f3f3; }}
    code {{ background: #f5f5f5; padding: 0.1rem 0.25rem; }}
  </style>
</head>
<body>
  <h1>ESMFold2 Results</h1>
  <p>For browser viewing, use <a href="https://molstar.org/viewer/">Mol* Viewer</a>.
  Desktop options include <code>pymol file.cif</code> and <code>chimerax file.cif</code>.</p>
  <table>
    <thead><tr><th>File</th><th>Local link</th><th>Suggested viewers</th></tr></thead>
    <tbody>
      {body}
    </tbody>
  </table>
</body>
</html>
"""
    output.write_text(document, encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Print and index ESMFold2 output files.")
    parser.add_argument("--pdb-dir", default="pdb")
    parser.add_argument("--results-dir", default="results")
    args = parser.parse_args()

    pdb_dir = Path(args.pdb_dir)
    results_dir = Path(args.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    structures = discover_structures(pdb_dir)

    print("Structure files:")
    if structures:
        for path in structures:
            print(f"  {path}")
    else:
        print("  No .pdb/.cif/.mmcif files found.")

    print("\nSuggested viewers:")
    print("  Mol* Viewer: https://molstar.org/viewer/")
    print("  PyMOL: pymol pdb/example.cif")
    print("  ChimeraX: chimerax pdb/example.cif")

    output = results_dir / "view_results.html"
    write_html(structures, output)
    print(f"\nWrote HTML index: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
