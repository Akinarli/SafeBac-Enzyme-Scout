#!/usr/bin/env python3
"""Cluster candidate proteins together with reference characterized enzymes (MMseqs2).

Builds a combined FASTA (candidates + references) and runs ``mmseqs easy-cluster`` to
produce a ``*_cluster.tsv`` that :func:`safebac.ml.mmseqs_novelty.classify_novelty`
consumes. MMseqs2 lives in the ``dbcan`` conda env, so this shells out via ``conda run``.

Example::

    python scripts/run_mmseqs_novelty.py \
        --candidates outputs/bsubtilis_real/candidates_need_tm.faa \
        --references references_characterized.faa \
        --outdir outputs/bsubtilis_real/novelty \
        --min-seq-id 0.3 -c 0.5
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--references", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--conda-env", default="dbcan", help="conda env that provides mmseqs")
    ap.add_argument("--min-seq-id", type=float, default=0.3)
    ap.add_argument("-c", "--coverage", type=float, default=0.5)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    combined = outdir / "combined.faa"

    with open(combined, "wb") as out:
        for f in (args.references, args.candidates):
            out.write(Path(f).read_bytes())
            out.write(b"\n")

    prefix = outdir / "clusters"
    tmp = outdir / "mmseqs_tmp"
    cmd = [
        "conda", "run", "-n", args.conda_env, "mmseqs", "easy-cluster",
        str(combined), str(prefix), str(tmp),
        "--min-seq-id", str(args.min_seq_id), "-c", str(args.coverage),
    ]
    print("Running:", " ".join(cmd), flush=True)
    res = subprocess.run(cmd)
    if res.returncode != 0:
        print(f"mmseqs failed (exit {res.returncode})", flush=True)
        return res.returncode

    cluster_tsv = Path(f"{prefix}_cluster.tsv")
    print(f"Cluster TSV: {cluster_tsv}", flush=True)
    if tmp.exists():
        shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
