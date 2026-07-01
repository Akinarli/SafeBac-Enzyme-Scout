#!/usr/bin/env python3
"""Run DeepTMHMM (DTU/DeepTMHMM via BioLib) on a FASTA in chunks and merge the results.

DeepTMHMM cloud jobs have practical size limits, so a large candidate FASTA is split into
chunks of ``--chunk-size`` sequences, each submitted as a separate BioLib job, and the
``predicted_topologies.3line`` (and ``TMRs.gff3``) outputs are concatenated into one merged
file. Already-merged IDs are skipped on re-run, so the script is resumable.

Run inside the ``biolib`` conda env (must be logged in: ``biolib whoami``)::

    conda run -n biolib python scripts/run_deeptmhmm_batched.py \
        --fasta outputs/bsubtilis_real/candidates_need_tm.faa \
        --outdir outputs/bsubtilis_real/deeptmhmm_candidates \
        --chunk-size 100
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def read_fasta_records(path: Path):
    """Yield (header_line_without_gt, sequence) tuples."""
    pid = None
    seq: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(seq)
                pid = line[1:].strip()
                seq = []
            elif line.strip():
                seq.append(line.strip())
    if pid is not None:
        yield pid, "".join(seq)


def already_done_ids(merged_3line: Path) -> set[str]:
    done: set[str] = set()
    if merged_3line.exists():
        for line in merged_3line.read_text().splitlines():
            if line.startswith(">"):
                done.add(line[1:].split("|")[0].strip().split()[0])
    return done


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--chunk-size", type=int, default=100)
    ap.add_argument("--app", default="DTU/DeepTMHMM")
    args = ap.parse_args()

    import biolib

    fasta = Path(args.fasta)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    merged_3line = outdir / "predicted_topologies.3line"
    merged_gff = outdir / "TMRs.gff3"

    done = already_done_ids(merged_3line)
    records = [(p, s) for p, s in read_fasta_records(fasta) if p.split()[0] not in done]
    print(f"{len(records)} sekans işlenecek ({len(done)} zaten tamam).", flush=True)
    if not records:
        print("Yapılacak bir şey yok; birleşik dosya güncel.", flush=True)
        return 0

    app = biolib.load(args.app)

    import os

    outdir = outdir.resolve()
    merged_3line = outdir / "predicted_topologies.3line"
    merged_gff = outdir / "TMRs.gff3"
    # BioLib uploads file arguments to the remote container by *basename* only, so the
    # command must reference the FASTA by bare filename from the current directory.
    os.chdir(outdir)

    chunks = [records[i : i + args.chunk_size] for i in range(0, len(records), args.chunk_size)]
    for ci, chunk in enumerate(chunks, 1):
        chunk_name = f"chunk_{ci:03d}.faa"
        Path(chunk_name).write_text("".join(f">{p}\n{s}\n" for p, s in chunk))
        print(f"[{ci}/{len(chunks)}] {len(chunk)} sekans -> DeepTMHMM gönderiliyor...", flush=True)

        job = app.cli(args=f"--fasta {chunk_name}")
        if hasattr(job, "wait"):
            job.wait()

        exit_code = job.get_exit_code() if hasattr(job, "get_exit_code") else 0
        job_out = Path(f"chunk_{ci:03d}_out")
        job.save_files(str(job_out))

        c3 = next(job_out.rglob("predicted_topologies.3line"), None)
        if c3 is None:
            print(f"[{ci}/{len(chunks)}] HATA: çıktı yok (exit={exit_code}). stderr:", flush=True)
            try:
                print(job.get_stderr()[-1500:], flush=True)
            except Exception:
                pass
            return 2
        with open(merged_3line, "a") as out:
            out.write(c3.read_text())
        cg = next(job_out.rglob("TMRs.gff3"), None)
        if cg is not None:
            with open(merged_gff, "a") as out:
                out.write(cg.read_text())
        print(f"[{ci}/{len(chunks)}] tamam (exit={exit_code}) -> {merged_3line}", flush=True)

    total = len(already_done_ids(merged_3line))
    print(f"Bitti. Birleşik .3line içindeki toplam protein: {total}", flush=True)
    print(f"Merged: {merged_3line}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
