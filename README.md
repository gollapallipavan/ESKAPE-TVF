# ESKAPE-TVF

Reproducible computational mapping of the ESKAPE pathogen vulnerabilome:
domain-architecture scoring, target-database and human-proteome BLASTp
filtering, PPI network analysis, and machine-learning essentiality
scoring, driven from a single CLI.

ESKAPE-TVF does four things.

**Score domain architecture.** Parse InterProScan Pfam output for a
genome's hypothetical proteins and compute a Domain Versatility Index per
domain and per protein, then keep only the proteins whose domains clear
both a genome-specific abundance and DVI threshold.

**Filter for druggability and selectivity.** BLASTp the surviving
"priority" proteins against the Therapeutic Target Database to flag known
target homology, and against the human proteome to flag and score
off-target risk.

**Score essentiality and network position.** Score each candidate with an
XGBoost classifier trained on labelled essential/non-essential genes, and
compute STRING PPI centrality with a hub bonus.

**Rank.** Combine all of the above with an AlphaFold2 structural
confidence term into one explicit, weighted Final Score, and render the
benchmark figure.

## Why a reconstruction, not the original code

The source manuscript lists nine scripts in its Supplementary File List,
each identified only by filename and a one-line description. No source
code is embedded in the manuscript, and its stated repository
(`github.com/ESKAPE-TVF`) does not resolve publicly. A tool that only
exists as a filename in a PDF is not runnable, so every script under
`src/eskape_tvf/pipeline/` here is an independent, from-scratch
reimplementation, written to match the manuscript's stated parameters,
thresholds, and formulas as closely as the prose specifies them. None of
it was extracted or decompiled from the original authors' work, and each
script's docstring says so and cites the exact Methods subsection it
implements. Two formulas the manuscript names but does not spell out --
the DVI combination and the selectivity-score interpolation -- are this
reconstruction's own documented, swappable choices, not manuscript
values; see "Formulas given vs. formulas defined here" below before
treating any number as bit-for-bit reproduction.

## Reproducibility

The goal is that a run on your machine and a run on someone else's
produce the same numbers.

- **Pinned dependencies.** Every Python dependency and version floor is
  in `pyproject.toml`. The `Dockerfile` additionally pins NCBI BLAST+
  through the base image's package manager.
- **Fixed seeds where the manuscript specifies one.** XGBoost, Random
  Forest, and every other benchmarked classifier use `random_state=42`,
  matching the manuscript's stated hyperparameters exactly.
- **Nothing silent.** Every externally-dependent step -- BLASTp, the
  STRING API, AlphaFold Server submission -- either runs for real or is
  explicitly mocked via a `--mock-*` flag that logs to stderr that it did
  so. There is no code path that substitutes a default and says nothing.
- **Verification.** `eskape-tvf selftest` runs the full 8-stage chain
  against a bundled synthetic genome and checks the results against
  known-good counts. CI runs it on a clean machine on every commit, and
  the Docker image runs it at build time, so a broken image never ships.

## Install

```
git clone https://github.com/<your-username>/eskape-tvf.git
cd eskape-tvf
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
eskape-tvf selftest
```

See `INSTALL.md` for a no-venv path and for what to install if you want
real BLASTp/STRING/AlphaFold runs rather than the bundled smoke test.

For HPC clusters, a container is available. Build it once and convert to
an Apptainer image, which, unlike Docker, runs rootless on shared
systems:

```
docker build -t eskape-tvf:0.1.0 .
apptainer build eskape-tvf.sif docker-daemon://eskape-tvf:0.1.0
```

## Quickstart

```
# 0. One stage at a time -- each stage's own --help documents its full,
#    unmodified argument list
eskape-tvf domain-dvi --fasta test_data/S_aureus_hypothetical.faa \
    --pfam-tsv test_data/S_aureus_interproscan_pfam.tsv \
    --genome S_aureus --outdir out/stage1

# 1. Or the whole 8-stage chain for one genome, offline, against the
#    bundled synthetic fixtures -- no BLAST+, InterProScan, or network
#    access needed
eskape-tvf run-all --config config.yaml --genome S_aureus --outdir out/ --mock

# progress, and every stage's own log lines, print to stderr as it runs

# 2. Top-ranked candidates
column -s, -t out/stage7_final/S_aureus_final_scores.csv | less -S

# or verify the whole install end to end against known-good numbers
eskape-tvf selftest
```

Drop `--mock` and point `config.yaml`'s `ttd_db` / `human_db` at real
local BLAST+ databases and `--taxon-id` at a real NCBI taxon ID to run
for real -- see "Running for real" below.

Or drive the same 8-rule DAG through Snakemake directly, which remains
the authoritative workflow definition for multi-genome runs:

```
snakemake -n --configfile config.yaml          # dry-run, see the planned DAG
snakemake --cores 8 --configfile config.yaml    # real run (needs blastp + DBs)
```

### Selectivity has to run before essentiality scoring

The manuscript numbers "Module 1" as essentiality scoring and "Module 3"
as host selectivity filtering, in that order. But the essentiality
classifier's own feature vector includes "human selectivity score" as one
of its ten inputs -- so selectivity must be computed first, not third, or
that feature does not exist yet when it is needed. `run-all` and the
Snakefile both run `host-selectivity` before `ml-score`; this deviation
from the manuscript's module numbering is called out here, in the
Snakefile's header comment, and in `host_selectivity_filter.py`'s own
docstring, rather than silently resolved.

## A no-hit is not a discovery

`ttd-blast` will, for some genomes, return zero significant hits against
the Therapeutic Target Database. It is tempting to read that as "these
proteins are novel, undrugged targets nobody has found yet." The
manuscript is explicit that this reads the data backwards: a no-hit most
often reflects that genome being under-represented in the reference
database, not confirmed target novelty. `ttd-blast` prints this caveat to
stderr every time a genome comes back with zero hits, and recommends a
confirmatory HMM/PSI-BLAST or HHpred search against broader
remote-homology databases before calling any of those candidates
first-in-class.

The composite Final Score has a related, quieter trap: its six weights
were fit on the same reference data later used to benchmark the whole
framework, so the headline precision number is a best-case, in-sample
estimate, not an independent one. `composite-score` prints this on every
run, and `figures` renders it as a footnote directly on the benchmark
figure, so it survives being separated from the log.

## Stages

| Command             | Manuscript stage                          |
|-----------------------|----------------------------------------------|
| `domain-dvi`         | Pfam domain parsing + Domain Versatility Index |
| `priority-filter`    | dual-threshold priority filtering             |
| `ttd-blast`          | Therapeutic Target Database BLASTp            |
| `host-selectivity`   | human-proteome BLASTp / selectivity scoring   |
| `ml-score`           | XGBoost essentiality scoring                  |
| `ppi-network`        | STRING PPI network analysis                   |
| `composite-score`    | composite Final Score                         |
| `figures`            | benchmark figure                              |
| `run-all` / `selftest` | this tool's own convenience wrappers        |

`ad4`-style engine choices don't apply here -- there is one scoring path
per stage, exactly as the manuscript states it. What varies by stage is
which external tool it leans on: `ttd-blast` and `host-selectivity` call
`blastp`, `ppi-network` calls the STRING API, and `composite-score`
accepts (but does not compute) AlphaFold2 pLDDT. Every one of those three
accepts a `--mock-*` input so the parsing and scoring logic downstream of
the external call can be exercised without it -- this is how `selftest`
runs fully offline.

## Formulas given vs. formulas defined here

**Given explicitly in the manuscript** (implemented exactly):
- `Final Score = 0.25*MLScore + 0.20*DVIScore + 0.20*TTDScore + 0.15*NetworkScore + 0.12*StructureScore + 0.08*SelectivityScore`
- XGBoost(n_estimators=200, max_depth=6, learning_rate=0.05), Random
  Forest(n_estimators=500, max_features=3), SVM(RBF, C=1.0),
  MLP(256-128-64, ReLU, Adam), 10-fold stratified cross-validation
- STRING v12.0, combined score threshold 0.4, hub = degree >= mean + 2 SD,
  +0.10 hub bonus
- host selectivity: identity > 30% AND coverage > 60% = off-target
- AlphaFold gating: mean pLDDT < 60 OR high-confidence-residue % < 50 =
  de-prioritised

**Not given explicitly** -- an explicit, documented, swappable choice was
made instead (see the relevant script's docstring for the exact
function):
- the combination of (log10 N, neighbour count, co-occurrence frequency,
  triplet score) into `DVI_domain` -- `domain-dvi` uses an equal-weighted
  mean of min-max-normalised indices
- the interpolation of partial selectivity scores between the 30%
  identity cutoff and 100% identity -- `host-selectivity` uses a
  documented linear mapping

## Output

`<genome>_final_scores.csv` has one ranked row per candidate protein:

```
genome, protein_id, n_domains, pfam_domains, Global_DVI,
priority_domain_hits, ttd_hit, ttd_identity, human_best_identity,
off_target, selectivity_score, ml_probability, ml_score,
high_confidence_target, degree, network_score, is_hub,
network_score_bonus, MLScore, DVIScore, TTDScore, NetworkScore,
StructureScore, SelectivityScore, structure_score_imputed,
Final_Score, rank
```

Every intermediate stage also writes its own CSV (domain-level DVI,
priority-domain/protein flags, raw BLASTp and PPI-edge tables, per-node
centrality) into its own subdirectory, so any stage can be re-run or
inspected without re-running the ones before it.

## Test data

`test_data/` is a small synthetic *S. aureus* fixture -- 6 proteins, 5
Pfam domains, sized so the dual-threshold filter, the TTD-hit logic, and
the off-target logic each produce a genuine mix of passes and failures --
plus mock BLASTp/PPI outputs and a 30-row balanced training set. It is
not real biological data and its AUC numbers are not meaningful; it
exists so `eskape-tvf selftest` and `run-all --mock` can exercise the
pipeline's logic end to end without BLAST+, InterProScan, or network
access. See `CHANGELOG.md` for exactly what each fixture file contains.

## Running for real

You will need, beyond what `pip install` gives you:
- NCBI BLAST+ v2.14 (`blastp`, `makeblastdb`) on PATH -- bundled in the
  Docker image, otherwise install separately
- InterProScan v5.74-105.0 (`interproscan.sh -appl Pfam -f TSV`) to
  generate the Pfam TSV that `domain-dvi` consumes -- upstream of this
  pipeline, not wrapped by it
- a local TTD protein BLAST database (`makeblastdb -dbtype prot`)
- a local UniProt human proteome (UP000005640) BLAST database
- network access to `string-db.org` for `ppi-network`
- AlphaFold Server (or local AlphaFold2/ColabFold) output, supplied to
  `composite-score --structure-csv`, for the structural sub-score --
  omitted, the structural sub-score is imputed as 0 and this is logged,
  never silent

`config.full6.yaml` documents the genome / assembly / taxon-ID mapping
for all six ESKAPE organisms as a template; it is not runnable as-is,
since only *S. aureus* has bundled FASTA/Pfam-TSV input here.

## Credits

ESKAPE-TVF stands on the tools and databases the manuscript names:
NCBI BLAST+, InterProScan / Pfam, the Therapeutic Target Database, the
STRING database and NetworkX, XGBoost / scikit-learn / SHAP, and
AlphaFold2. Each script's own docstring cites the exact Methods
subsection it reconstructs.

## License

MIT. See `LICENSE`. This covers the reconstruction code in this
repository only -- it says nothing about the license of the manuscript
itself, or of any third-party database (TTD, STRING, UniProt) or tool
(BLAST+, InterProScan, AlphaFold) it calls out to. Check those separately
before redistributing their outputs.
