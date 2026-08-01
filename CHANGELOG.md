# Changelog

## 0.1.0 -- packaged as the `eskape-tvf` CLI tool

This update packages the eight reconstructed Stage scripts (unchanged) as
an installable tool, `eskape-tvf`, modelled on the layout of
[drydock](https://github.com/avinashkarkada/drydock) (`src/<pkg>/` layout,
`pyproject.toml`, `Dockerfile`, `INSTALL.md`, `CITATION.cff`, GitHub
Actions CI, a `selftest` command with known-good numbers checked on every
run). Nothing about any formula, threshold, or script's own CLI contract
changed; see the entry below for what *did* change in the underlying
pipeline logic during the manuscript-alignment update this package is
built on.

What's new in this packaging pass, specifically:
- `src/eskape_tvf/pipeline/` -- the eight Stage scripts, unmodified, now
  importable/runnable as part of a proper Python package.
- `src/eskape_tvf/cli.py` -- a single `eskape-tvf` command with one
  subcommand per stage (each a pass-through to that stage's own,
  unmodified argparse CLI), plus two new convenience commands not in the
  manuscript's Supplementary File List: `run-all` (drives the full
  8-stage chain for one genome from a `config.yaml`) and `selftest` (runs
  `run-all --mock` against `test_data/` and asserts the known-good smoke
  numbers -- 4/6 priority proteins, 2/4 TTD hits, 1/6 off-target).
- `test_data/` -- regenerated from scratch as a small synthetic
  *S. aureus* fixture (the previous `test_data/` upload arrived empty);
  sized so the priority filter, TTD-hit logic, and off-target logic each
  produce a genuine mix of pass/fail outcomes, matching the counts this
  README and CHANGELOG describe.
- `Snakefile` -- rule bodies now call the installed `eskape-tvf <stage>`
  console-script subcommands instead of `python <script>.py`, so the
  workflow runs correctly regardless of the working directory Snakemake
  is invoked from. The rule graph, stage ordering, and every input/output
  path pattern are otherwise unchanged.
- `pyproject.toml`, `Dockerfile`, `.github/workflows/ci.yml`,
  `INSTALL.md`, `CITATION.cff`, `LICENSE` (MIT), `tests/test_selftest.py`
  -- new packaging/CI/legal scaffolding; no pipeline logic lives here.

---

# Changelog: aligning this codebase with the revised manuscript

This update brings the reconstructed pipeline scripts in line with the
peer-review revision of the manuscript (the version with the added
Limitations §4.6, the benchmarking data-leakage caveat, the cross-organism
extrapolation caveat, and the corrected reference list). Nothing in the
formulas, thresholds, or CLI contracts of any script changed -- only
naming, documentation, runtime warnings, and test data.

## 1. Rebranding: `ESKAPETargetDB` -> `ESKAPE-TVF`

The revised manuscript's title and running name is **ESKAPE-TVF (Target
Vulnerability Framework)**, not "ESKAPETargetDB". Every docstring, code
comment, print-statement prefix, README reference, and GitHub URL
(`https://github.com/ESKAPETargetDB` -> `https://github.com/ESKAPE-TVF`)
was updated across all 8 scripts, the Snakefile, requirements.txt, and
README.md. References to **ESKAPE-DVTD** (the prior, foundational pipeline
that ESKAPE-TVF builds on) were left unchanged -- that name is correct and
unrelated to the rebrand.

README.md's manuscript-title quote and Data Availability description were
also corrected to match the revised manuscript's actual title and its
current DOI status (placeholder Zenodo DOI removed pending an actual
archival deposit, not merely "left unfilled").

## 2. Three new runtime caveats, matching the manuscript's revision

The revision added several "we now flag this as a limitation, not a
resolved result" passages to the manuscript. These are now enforced in
code as explicit stderr warnings, not left as prose the code silently
ignores:

- **`ml_essentiality_scoring.py`**: warns when `--genome` is not one of the
  three organisms with labelled DEG/OGEE training data (*S. aureus*,
  *K. pneumoniae*, *P. aeruginosa*), per Limitations §4.4/§4.6's
  cross-organism-extrapolation caveat.
- **`extract_domain_fastas.py`**: warns when a genome's TTD BLASTp search
  returns zero significant hits, per Results §3.3/Discussion §4.1's
  caveat that this indicates database under-representation, not confirmed
  target novelty, and recommends a confirmatory HMM/PSI-BLAST search.
- **`composite_scoring.py`**: prints the Methods §2.6/§2.8/Limitations
  §4.6 data-leakage caveat (composite weights optimised on the same data
  later used for benchmarking) alongside every Final Score summary.
- **`generate_figures.py`**: the same data-leakage caveat is now rendered
  as a visible footnote directly on the benchmark figure itself, not just
  printed to a log a reader of the figure would never see.

All three were individually tested and confirmed to fire (see README
"Re-executability").

## 3. `test_data/` was empty; it now actually contains a working smoke test

The README, Snakefile, and every script's docstring reference `test_data/`
extensively, but the folder shipped empty. This update adds:

- `S_aureus_hypothetical.faa`, `S_aureus_interproscan_pfam.tsv` -- a
  6-protein, 5-Pfam-domain synthetic genome, sized to exercise the
  dual-threshold priority filter (some proteins pass, some don't).
- `S_aureus_mock_ttd_blastp.tsv`, `S_aureus_mock_human_blastp.tsv`,
  `S_aureus_mock_ppi_edges.csv` -- mock external-tool outputs so Stages
  5, 6, and the PPI stage run offline via each script's `--mock-*` flag.
- `mock_training_set.csv` -- a synthetic 30-row balanced essential/
  non-essential training table for `ml_essentiality_scoring.py`.

The full chain (S1 -> S2 -> S3 -> S6 -> S4 -> S5 -> S7 -> S8) was re-run
end-to-end against this data as part of this update; see README "Quick
start" for the exact commands and expected behaviour (4/6 proteins pass
priority filtering, 2/4 get TTD hits, 1/6 is flagged off-target, etc.).

## 4. Six-genome config

`config.yaml` remains the runnable single-genome smoke-test config
(pointing at `test_data/`). A new `config.full6.yaml` documents the
correct `genomes` / `taxon_ids` / RefSeq-assembly mapping for all six
ESKAPE organisms exactly as given in Methods §2.1, as a template for a
real run -- it is not runnable as-is (no bundled FASTA/Pfam-TSV for the
five non-*S. aureus* organisms). The genome-to-accession-to-taxon-ID table
is also now in README.md.

## What did *not* change

- All formulas, thresholds, and default CLI arguments (Final Score
  weights, STRING score threshold, host-selectivity identity/coverage
  cutoffs, AlphaFold pLDDT gates, classifier hyperparameters) are
  unchanged -- the manuscript's revision did not change any of these
  numbers, only how confidently the manuscript now describes them.
- The Snakefile's rule graph and stage ordering are unchanged (the
  host-selectivity-before-ML-scoring fix already existed).
- No nested-cross-validation redesign was implemented (the manuscript
  explicitly describes this as planned future work, not something already
  done -- see Limitations §4.6 / Future Directions §4.7). Implementing it
  here would misrepresent the manuscript's own stated status of that work.
