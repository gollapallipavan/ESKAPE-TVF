# Installing ESKAPE-TVF

## Option 1: pip, in a virtual environment (recommended)

```bash
git clone https://github.com/<your-username>/eskape-tvf.git
cd eskape-tvf
python3 -m venv .venv
source .venv/bin/activate       # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
eskape-tvf selftest
```

`selftest` runs the full 8-stage chain against the bundled synthetic
*S. aureus* data and checks the output counts. If it prints
`[selftest] all checks passed` and exits 0, the install is good.

## Option 2: pip, no virtual environment

```bash
git clone https://github.com/<your-username>/eskape-tvf.git
cd eskape-tvf
pip install --break-system-packages -e .
eskape-tvf selftest
```

`--break-system-packages` is only needed on distributions (Debian/Ubuntu
23.04+, some managed environments) that block `pip install` outside a
virtualenv by default.

## Option 3: Docker / Apptainer (no local Python setup at all)

```bash
docker build -t eskape-tvf:0.1.0 .
docker run --rm eskape-tvf:0.1.0 eskape-tvf selftest
```

The image installs NCBI BLAST+ alongside the Python dependencies and runs
`selftest` at build time, so a broken image never ships.

For HPC / shared clusters where Docker is unavailable or undesirable
(no root, no daemon), convert to Apptainer:

```bash
apptainer build eskape-tvf.sif docker-daemon://eskape-tvf:0.1.0
apptainer run eskape-tvf.sif eskape-tvf selftest
```

## What `pip install` gets you, and what it doesn't

`pip install -e .` installs every pure-Python dependency (pandas, numpy,
scikit-learn, xgboost, shap, networkx, matplotlib, requests, snakemake,
biopython, click, PyYAML) and the `eskape-tvf` command itself. It does
**not** install:

- **NCBI BLAST+** (`blastp`, `makeblastdb`) -- required for `ttd-blast`
  and `host-selectivity` unless you use their `--mock-blast-tsv` flags
  (as `eskape-tvf selftest` / `run-all --mock` do). Install via your
  system package manager (e.g. `apt install ncbi-blast+`,
  `conda install -c bioconda blast`) or use the Docker image, which
  bundles it.
- **InterProScan** -- required to *generate* the Pfam TSV that
  `domain-dvi` consumes. It sits upstream of this pipeline and is not
  wrapped by it; see README.md "Running for real".
- **Network access to `string-db.org`** -- required by `ppi-network`
  unless you use `--mock-edges-csv`.
- **AlphaFold Server / local AlphaFold2 / ColabFold** -- required to
  produce the `--structure-csv` input to `composite-score`; if omitted,
  `composite-score` still runs and clearly logs that the structural
  sub-score was imputed as 0.

None of these are needed to run `eskape-tvf selftest` or
`run-all --mock` against the bundled `test_data/` -- only for a real run
against your own genomes.

## Troubleshooting

- **`eskape-tvf: command not found` after `pip install -e .`** -- your
  virtualenv's `bin/` (or `~/.local/bin` for a `--user`/no-venv install)
  is not on `PATH`. Activate the venv, or add that directory to `PATH`.
- **`blastp not found on PATH`** -- expected if you have not installed
  BLAST+; use `--mock-blast-tsv` for a dry run of the parsing/merge logic,
  or install BLAST+ for a real run (see above).
- **`ImportError` for xgboost/shap on an unusual platform** -- these ship
  prebuilt wheels for common platforms only; on an uncommon architecture,
  install from conda-forge instead (`conda install -c conda-forge xgboost
  shap`) inside the same environment before `pip install -e .`.
