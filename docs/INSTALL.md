# Installation

SafeBac-EnzymeScout has **two usage tiers**. Pick the one you need.

---

## Tier 1 — Core (1 minute, no external tools) ✅ works anywhere

The `safebac` package parses pre-computed tool outputs and produces the candidate
report. It only needs Python + a few libraries, and the repo ships example inputs so you
can try it immediately.

```bash
conda create -n safebac python=3.11 -y
conda activate safebac
pip install -r requirements.txt      # or: pip install -e .

# run on the shipped examples (no external bioinformatics tools needed):
python run_pipeline.py \
  --fasta examples/example_proteins.faa \
  --dbcan examples/example_dbcan_overview.tsv \
  --merops examples/example_merops_hits.tsv \
  --signalp examples/example_signalp_prediction_results.txt \
  --deeptmhmm examples/example_deeptmhmm_topologies.3line \
  --organism "Bacillus subtilis 168" --merops-thresholds --output outputs/

pytest      # 80+ tests
```

This mode is what CI runs. If you already have your own tool outputs (dbCAN `overview.tsv`,
MEROPS DIAMOND hits, DeepTMHMM `.3line`, optionally SignalP), point the flags at them.

---

## Tier 2 — Full turnkey (runs the tools) ⚙️ needs setup

`scripts/analyze_genome.py` downloads a genome from NCBI and runs the whole toolchain, then
SafeBac. This needs the external tools + their databases installed. This is standard for a
bioinformatics pipeline — it is **not** a one-click install.

### Conda environments

| env | tools | purpose |
|-----|-------|---------|
| `safebac` | python, pandas, biopython, typer, jinja2, matplotlib, reportlab, `datasets` | app + orchestration + reports |
| `dbcan` | run_dbcan (dbCAN 5), diamond, hmmer, mmseqs | CAZymes, MEROPS/VFDB DIAMOND, novelty |
| `signalp6` | signalp6 *(optional, academic license)* | secretion (else DeepTMHMM fallback) |
| `biolib` | pybiolib | DeepTMHMM (cloud) |
| `fastani` | fastANI | taxonomy pre-check |
| `rgi` | rgi + CARD localDB | AMR markers |
| `antismash-lite` | antismash | BGC (optional; GECCO is the fast default) |
| `gecco` | gecco-tool | BGC (fast, default): `conda create -n gecco python=3.10 -y && conda run -n gecco pip install gecco-tool` |
| `safebac-ml` | scikit-learn, scipy, mapie, scikit-optimize | V3 modeling (`run_v3.py`) |

### Databases (download once; never committed to the repo)

- **dbCAN** DB (`CAZy.dmnd`, `dbCAN.hmm`, `dbCAN-sub.hmm`, `fam-substrate-mapping.tsv`) — https://bcb.unl.edu/dbCAN2/
- **MEROPS** scan lib → `diamond makedb` — https://www.ebi.ac.uk/merops/
- **CARD** (RGI localDB) — https://card.mcmaster.ca/
- **VFDB** `VFDB_setA_pro.fas` → `diamond makedb` — http://www.mgc.ac.cn/VFs/
- **Bacillus reference genomes** for FastANI (a small panel of `.fna` files)

### Run the turnkey pipeline (license-free defaults)

```bash
# SignalP OFF by default (license-free); GECCO for BGC by default; DeepTMHMM on candidates
python scripts/analyze_genome.py --taxon "Bacillus amyloliquefaciens" --name bamylo
# opt-in extras:  --with-signalp   --with-antismash   --skip-novelty
```

Outputs land in `<workdir>/<name>/safebac_out/`. Render a PDF with
`scripts/make_report_pdf.py`.

---

## License-free note

**SignalP is optional and not shipped.** Provide it with `--signalp`/`--with-signalp` for the
most accurate secretion call; otherwise secretion is derived conservatively from DeepTMHMM's
`SP` class (free). When SignalP is provided the result is identical to before. GECCO,
DeepTMHMM, dbCAN, FastANI, RGI/CARD, VFDB, MMseqs2 are all freely available.
