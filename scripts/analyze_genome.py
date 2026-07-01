#!/usr/bin/env python3
"""Run the full upstream bioinformatics toolchain for one Bacillus genome, then SafeBac.

Downloads a genome from NCBI (datasets), runs dbCAN / MEROPS / SignalP6 / FastANI / RGI /
VFDB / antiSMASH across the project's conda envs, then runs the SafeBac V1+V2 pipeline.
DeepTMHMM is left to a separate step (it is a BioLib cloud call); this script writes
``candidates_need_tm.faa`` so ``scripts/run_deeptmhmm_batched.py`` can be run on the
candidates afterwards, then re-run SafeBac with ``--deeptmhmm``.

Every step is resumable: a step whose output already exists is skipped. Run it as a
background job — it is slow (dbCAN/SignalP/RGI/antiSMASH are minutes each).

Example::

    python scripts/analyze_genome.py --taxon "Bacillus licheniformis" \
        --name blicheniformis --workdir ~/safebac_test/multi
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DB = Path(os.path.expanduser("~/bioinfo_dbs"))
DBCAN_DB = DB / "dbcan" / "db"
MEROPS_DMND = DB / "merops" / "merops_scan.dmnd"
VFDB_DMND = DB / "vfdb" / "vfdb_setA_pro.dmnd"
CARD_LOCALDB = DB / "card" / "localDB"
REFS_TXT = DB / "bacillus_refs" / "refs.txt"
DIAMOND_FMT = ["6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "stitle"]


def run(cmd, cwd=None, env_name=None, check=True):
    full = (["conda", "run", "-n", env_name] if env_name else []) + cmd
    print("  $", " ".join(str(c) for c in full), flush=True)
    r = subprocess.run([str(c) for c in full], cwd=cwd)
    if check and r.returncode != 0:
        raise RuntimeError(f"step failed (exit {r.returncode}): {' '.join(map(str, cmd))}")
    return r.returncode


def step(msg):
    print(f"[STEP] {msg}", flush=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--taxon", help='e.g. "Bacillus licheniformis"')
    g.add_argument("--accession", help="e.g. GCF_000011645.1")
    ap.add_argument("--name", required=True, help="short folder name, e.g. blicheniformis")
    ap.add_argument("--workdir", default="~/safebac_test/multi")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--skip-deeptmhmm", action="store_true",
                    help="skip the BioLib DeepTMHMM cloud step (membrane stays not_evaluated)")
    ap.add_argument("--with-signalp", action="store_true",
                    help="opt in to licensed SignalP6 (default OFF: secretion from DeepTMHMM SP, license-free)")
    ap.add_argument("--with-antismash", action="store_true",
                    help="use antiSMASH for BGC (default: GECCO, much faster)")
    ap.add_argument("--skip-novelty", action="store_true",
                    help="skip the MMseqs sequence-novelty step (vs data/reference_enzymes.faa)")
    args = ap.parse_args()

    base = Path(os.path.expanduser(args.workdir)) / args.name
    base.mkdir(parents=True, exist_ok=True)

    # 1. Download genome (protein + gff + genome) -------------------------------
    zip_path = base / "genome.zip"
    data_dir = base / "ncbi"
    if not data_dir.exists():
        step("download genome (NCBI datasets)")
        dl = ["datasets", "download", "genome",
              *(["taxon", args.taxon, "--reference"] if args.taxon else ["accession", args.accession]),
              "--include", "protein,gff3,genome", "--filename", str(zip_path)]
        run(dl, env_name="safebac")
        import zipfile
        zipfile.ZipFile(zip_path).extractall(data_dir)

    asm = next((data_dir / "ncbi_dataset" / "data").glob("GCF_*"))
    proteins = next(asm.glob("protein.faa"))
    gff = next(asm.glob("genomic.gff"))
    genome = next(asm.glob("*_genomic.fna"))
    print(f"  assembly: {asm.name}", flush=True)

    # Clean protein headers -> bare accession (first token).
    clean = base / "proteins_clean.faa"
    if not clean.exists():
        with open(proteins) as fin, open(clean, "w") as fout:
            for line in fin:
                fout.write((">" + line[1:].split()[0] + "\n") if line.startswith(">") else line)

    # 2. dbCAN -------------------------------------------------------------------
    dbcan_out = base / "dbcan_out"
    if not (dbcan_out / "overview.tsv").exists():
        step("dbCAN CAZyme annotation")
        run(["run_dbcan", "CAZyme_annotation", "--input_raw_data", clean, "--mode", "protein",
             "--output_dir", dbcan_out, "--db_dir", DBCAN_DB, "--threads", args.threads],
            env_name="dbcan")

    # 3. MEROPS (diamond) --------------------------------------------------------
    merops = base / "merops_hits.tsv"
    if not merops.exists():
        step("MEROPS diamond")
        run(["diamond", "blastp", "-q", clean, "-d", MEROPS_DMND, "-o", merops,
             "--outfmt", *DIAMOND_FMT, "-k", "1", "--quiet", "-p", args.threads], env_name="dbcan")

    # 4. SignalP6 (OFF by default; licensed). Secretion otherwise comes from DeepTMHMM.
    sp_out = base / "signalp6_out"
    sp_file = sp_out / "prediction_results.txt"
    if args.with_signalp and not sp_file.exists():
        step("SignalP6 (opt-in, licensed)")
        run(["signalp6", "--fastafile", clean, "--output_dir", sp_out,
             "--format", "none", "--mode", "fast", "--organism", "other"], env_name="signalp6")

    # 5. FastANI -----------------------------------------------------------------
    fastani = base / "fastani.tsv"
    if not fastani.exists() and REFS_TXT.exists():
        step("FastANI")
        run(["fastANI", "-q", genome, "--rl", REFS_TXT, "-o", fastani], env_name="fastani", check=False)

    # 6. RGI (needs localDB symlink in cwd) --------------------------------------
    rgi_txt = base / "rgi.txt"
    if not rgi_txt.exists():
        step("RGI / CARD")
        link = base / "localDB"
        if not link.exists():
            link.symlink_to(CARD_LOCALDB)
        run(["rgi", "main", "-i", genome, "-o", base / "rgi", "-t", "contigs",
             "-a", "DIAMOND", "--local", "--clean", "-n", args.threads], cwd=base, env_name="rgi", check=False)

    # 7. VFDB (diamond) ----------------------------------------------------------
    vfdb = base / "vfdb_hits.tsv"
    if not vfdb.exists():
        step("VFDB diamond")
        run(["diamond", "blastp", "-q", clean, "-d", VFDB_DMND, "-o", vfdb,
             "--outfmt", *DIAMOND_FMT, "-k", "1", "--quiet", "-p", args.threads], env_name="dbcan")

    # 8. BGC layer: GECCO by default (fast), antiSMASH only when --with-antismash ---
    as_out = base / "antismash"
    gecco_tsv = None
    if args.with_antismash:
        if not as_out.exists():
            step("antiSMASH (opt-in, slow)")
            run(["antismash", genome, "--output-dir", as_out, "--genefinding-tool", "prodigal",
                 "--cpus", args.threads], env_name="antismash-lite", check=False)
    else:
        gecco_dir = base / "gecco"
        gecco_tsv = next(gecco_dir.glob("*.clusters.tsv"), None) if gecco_dir.exists() else None
        if gecco_tsv is None:
            step("GECCO (fast BGC, default)")
            gecco_dir.mkdir(exist_ok=True)
            run(["gecco", "run", "-g", genome, "-o", gecco_dir, "--force-tsv"], env_name="gecco", check=False)
            gecco_tsv = next(gecco_dir.glob("*.clusters.tsv"), None)

    # 9. SafeBac pass 1 (identify candidates needing DeepTMHMM) ------------------
    sys.path.insert(0, str(REPO))
    from run_pipeline import run_pipeline
    from safebac.fasta_reader import read_fasta

    out_dir = base / "safebac_out"
    tm_3line = base / "deeptmhmm" / "predicted_topologies.3line"
    novelty_csv = base / "novelty" / "novelty.csv"

    def _safebac(deeptmhmm, novelty=None):
        return run_pipeline(
            fasta=str(clean), dbcan=str(dbcan_out / "overview.tsv"), merops=str(merops),
            signalp=str(sp_file) if sp_file.exists() else None, deeptmhmm=deeptmhmm,
            organism=args.name, output=str(out_dir), merops_thresholds=True,
            fastani=str(fastani) if fastani.exists() else None,
            rgi=str(rgi_txt) if rgi_txt.exists() else None,
            vfdb=str(vfdb) if vfdb.exists() else None,
            antismash=str(as_out) if (args.with_antismash and as_out.exists()) else None,
            gecco=str(gecco_tsv) if gecco_tsv else None,
            annotation=str(gff),
            novelty=str(novelty) if novelty else None,
        )

    if not args.skip_deeptmhmm and not tm_3line.exists():
        step("SafeBac pass 1 (identify candidates for DeepTMHMM)")
        res = _safebac(None)
        table = res["candidate_table"]
        cand_ids = set(table.loc[table["candidate_category"] != "not_candidate", "protein_id"])
        seqs = dict(zip(*[read_fasta(str(clean))[c] for c in ["protein_id", "sequence"]]))
        need_tm = base / "candidates_need_tm.faa"
        with open(need_tm, "w") as fout:
            for pid in sorted(cand_ids):
                if pid in seqs:
                    fout.write(f">{pid}\n{seqs[pid]}\n")

        # 10. DeepTMHMM on candidates (BioLib cloud) -----------------------------
        step(f"DeepTMHMM on {len(cand_ids)} candidates (BioLib cloud)")
        run(["python", REPO / "scripts" / "run_deeptmhmm_batched.py",
             "--fasta", need_tm, "--outdir", base / "deeptmhmm", "--chunk-size", "100"],
            env_name="biolib", check=False)

    # 10b. MMseqs sequence-novelty vs reference characterized enzymes ------------
    ref_faa = REPO / "data" / "reference_enzymes.faa"
    need_tm = base / "candidates_need_tm.faa"
    if not args.skip_novelty and ref_faa.exists() and need_tm.exists() and not novelty_csv.exists():
        step("MMseqs novelty (candidates vs reference enzymes)")
        nov_dir = base / "novelty"
        run(["python", REPO / "scripts" / "run_mmseqs_novelty.py",
             "--candidates", need_tm, "--references", ref_faa, "--outdir", nov_dir],
            env_name="dbcan", check=False)
        cluster_tsv = next(nov_dir.glob("*_cluster.tsv"), None)
        if cluster_tsv is not None:
            from safebac.ml.mmseqs_novelty import classify_novelty
            from safebac.ml.benchmark_schema import load_benchmark
            ref_ids = [ln[1:].split()[0] for ln in ref_faa.read_text().splitlines() if ln.startswith(">")]
            cand_ids = [ln[1:].split()[0] for ln in need_tm.read_text().splitlines() if ln.startswith(">")]
            classify_novelty(cluster_tsv, ref_ids, cand_ids, cand_ids).to_csv(novelty_csv, index=False)

    # 11. SafeBac final pass (with DeepTMHMM + novelty if available) -------------
    step("SafeBac final pass")
    res = _safebac(str(tm_3line) if tm_3line.exists() else None,
                   novelty=novelty_csv if novelty_csv.exists() else None)
    table = res["candidate_table"]

    counts = table["candidate_category"].value_counts().to_dict()
    gate = res["safety_summary"].get("overall_gate") if res["safety_summary"] else "not_evaluated"
    print(f"\n[DONE] {args.name}", flush=True)
    print(f"  proteins: {len(table)} | extracellular_industrial_candidate: "
          f"{counts.get('extracellular_industrial_candidate', 0)} | safety gate: {gate}", flush=True)
    print(f"  TM evaluated: {tm_3line.exists()} | report: {out_dir/'candidate_report.md'}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
