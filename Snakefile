# Snakefile
# Script S9 -- ESKAPE-TVF complete Snakemake workflow specification
#
# RECONSTRUCTION NOTICE: the source manuscript states ESKAPE-TVF "was
# implemented as a modular Python package with a Snakemake workflow manager
# orchestrating sequential module execution" (Methods 2.7), but the
# manuscript's Supplementary File List names this file ("Script S9") without
# embedding its contents. This is an independent Snakemake workflow written
# from scratch to orchestrate the eight reconstructed scripts (S1-S8) in
# this repository, in the order their data dependencies require.
#
# PIPELINE-ORDER NOTE: the manuscript's Methods numbers Module 1 = ML
# essentiality scoring (2.3), Module 2 = PPI network analysis (2.4), and
# Module 3 = host selectivity filtering (2.5) -- but the ML feature vector
# (2.3) explicitly includes "human selectivity score" as one of its ten
# inputs. This workflow therefore runs host_selectivity_filter.py (Script
# S6) BEFORE ml_essentiality_scoring.py (Script S4), which is the only
# ordering consistent with the stated feature dependency; PPI network
# analysis (Script S5) has no such dependency and is left where the
# manuscript's module numbering (2.4) implies, after ML scoring. This
# deviation from the Script-S-number order is documented here rather than
# silently resolved.
#
# PACKAGING NOTE: this Snakefile calls the `eskape-tvf` console-script
# subcommands (installed via `pip install -e .` from the repo root) rather
# than `python <script>.py` directly, so it works regardless of the
# directory Snakemake is invoked from. Each subcommand is a thin
# pass-through to the identically-behaved script under
# src/eskape_tvf/pipeline/ -- see eskape_tvf/cli.py.
#
# Requires: Snakemake >= 7 (`pip install snakemake`), plus the standalone
# dependencies of each stage (see requirements.txt): NCBI BLAST+ v2.14 and
# InterProScan v5.74-105.0 as external, non-pip binaries (per Methods 2.7),
# and the Python packages used by S1-S8.
#
# Usage
# -----
#   snakemake --cores 8 --configfile config.yaml
#
# `config.yaml` must define:
#   genomes:            list of genome labels, e.g. [E_faecium, S_aureus, ...]
#   fasta_dir:           directory containing <genome>_hypothetical.faa
#   pfam_tsv_dir:        directory containing <genome>_interproscan_pfam.tsv
#   ttd_db:               path prefix of the local TTD BLAST database
#   human_db:             path prefix of the local human-proteome BLAST database
#   human_fasta:          human proteome FASTA (for subject-coverage calc)
#   training_csv:         labelled DEG/OGEE training table (Methods 2.3)
#   taxon_ids:            dict[genome] -> NCBI taxon ID, for the STRING query
#   structure_csv:         (optional) AlphaFold2 pLDDT summary table
#   outdir:               root output directory

configfile: "config.yaml"

GENOMES = config["genomes"]
OUTDIR = config["outdir"]


rule all:
    input:
        expand(f"{OUTDIR}/stage7_final/{{genome}}_final_scores.csv", genome=GENOMES),
        f"{OUTDIR}/figures/Figure10_benchmark.jpg"


# ---------------------------------------------------------------------
# Stage 2-3: Pfam domain annotation & Domain Versatility Index (Script S1)
# ---------------------------------------------------------------------
rule domain_dvi:
    input:
        fasta=lambda wc: f"{config['fasta_dir']}/{wc.genome}_hypothetical.faa",
        pfam_tsv=lambda wc: f"{config['pfam_tsv_dir']}/{wc.genome}_interproscan_pfam.tsv",
    output:
        domain_csv=f"{OUTDIR}/stage2_3/{{genome}}_domain_dvi.csv",
        protein_csv=f"{OUTDIR}/stage2_3/{{genome}}_protein_dvi.csv",
    shell:
        "eskape-tvf domain-dvi "
        "--fasta {input.fasta} --pfam-tsv {input.pfam_tsv} "
        "--genome {wildcards.genome} --outdir {OUTDIR}/stage2_3"


# ---------------------------------------------------------------------
# Stage 4: Dual-threshold priority filtering (Script S2)
# ---------------------------------------------------------------------
rule priority_filtering:
    input:
        domain_csv=rules.domain_dvi.output.domain_csv,
        protein_csv=rules.domain_dvi.output.protein_csv,
    output:
        priority_csv=f"{OUTDIR}/stage4/{{genome}}_priority_proteins.csv",
    shell:
        "eskape-tvf priority-filter "
        "--domain-csv {input.domain_csv} --protein-csv {input.protein_csv} "
        "--genome {wildcards.genome} --outdir {OUTDIR}/stage4"


# ---------------------------------------------------------------------
# Stage 5: TTD BLASTp mapping (Script S3)
# ---------------------------------------------------------------------
rule ttd_mapping:
    input:
        fasta=lambda wc: f"{config['fasta_dir']}/{wc.genome}_hypothetical.faa",
        priority_csv=rules.priority_filtering.output.priority_csv,
    output:
        ttd_csv=f"{OUTDIR}/stage5/{{genome}}_priority_proteins_ttd.csv",
        priority_faa=f"{OUTDIR}/stage5/{{genome}}_priority.faa",
    params:
        ttd_db=config["ttd_db"],
    shell:
        "eskape-tvf ttd-blast "
        "--fasta {input.fasta} --priority-csv {input.priority_csv} "
        "--ttd-db {params.ttd_db} --genome {wildcards.genome} --outdir {OUTDIR}/stage5"


# ---------------------------------------------------------------------
# Module 3 / host selectivity (Script S6) -- run BEFORE ML scoring; see
# PIPELINE-ORDER NOTE at the top of this file.
# ---------------------------------------------------------------------
rule host_selectivity:
    input:
        priority_faa=rules.ttd_mapping.output.priority_faa,
        priority_csv=rules.ttd_mapping.output.ttd_csv,
    output:
        selectivity_csv=f"{OUTDIR}/stage_selectivity/{{genome}}_priority_proteins_selectivity.csv",
    params:
        human_db=config["human_db"],
        human_fasta_flag=lambda wc: (
            f"--human-fasta {config['human_fasta']}" if config.get("human_fasta") else ""
        ),
    shell:
        "eskape-tvf host-selectivity "
        "--priority-fasta {input.priority_faa} --priority-csv {input.priority_csv} "
        "--human-db {params.human_db} {params.human_fasta_flag} "
        "--genome {wildcards.genome} --outdir {OUTDIR}/stage_selectivity"


# ---------------------------------------------------------------------
# Module 1 / ML essentiality scoring (Script S4)
# ---------------------------------------------------------------------
rule ml_scoring:
    input:
        score_csv=rules.host_selectivity.output.selectivity_csv,
    output:
        ml_csv=f"{OUTDIR}/stage_ml/{{genome}}_ml_scored.csv",
    params:
        training_csv=config["training_csv"],
    shell:
        "eskape-tvf ml-score "
        "--training-csv {params.training_csv} --score-csv {input.score_csv} "
        "--genome {wildcards.genome} --outdir {OUTDIR}/stage_ml"


# ---------------------------------------------------------------------
# Module 2 / PPI network analysis (Script S5)
# ---------------------------------------------------------------------
rule ppi_network:
    input:
        ml_csv=rules.ml_scoring.output.ml_csv,
    output:
        ppi_csv=f"{OUTDIR}/stage_ppi/{{genome}}_ppi_scored.csv",
    params:
        taxon_id=lambda wc: config["taxon_ids"][wc.genome],
    shell:
        "eskape-tvf ppi-network "
        "--protein-ids-csv {input.ml_csv} --taxon-id {params.taxon_id} "
        "--genome {wildcards.genome} --outdir {OUTDIR}/stage_ppi"


# ---------------------------------------------------------------------
# Module 4 / Composite Final Score (Script S7)
# ---------------------------------------------------------------------
rule composite_scoring:
    input:
        ppi_csv=rules.ppi_network.output.ppi_csv,
    output:
        final_csv=f"{OUTDIR}/stage7_final/{{genome}}_final_scores.csv",
    params:
        structure_flag=lambda wc, input: (
            f"--structure-csv {config['structure_csv']}" if config.get("structure_csv") else ""
        ),
    shell:
        "eskape-tvf composite-score "
        "--ppi-csv {input.ppi_csv} "
        "{params.structure_flag} "
        "--genome {wildcards.genome} --outdir {OUTDIR}/stage7_final"


# ---------------------------------------------------------------------
# Manuscript figure generation (Script S8) -- benchmarking figure only;
# see generate_figures.py docstring for scope notes.
# ---------------------------------------------------------------------
rule figures:
    input:
        expand(rules.composite_scoring.output.final_csv, genome=GENOMES),
    output:
        f"{OUTDIR}/figures/Figure10_benchmark.jpg",
    params:
        benchmark_flag=lambda wc, input: (
            f"--benchmark-csv {config['benchmark_csv']}" if config.get("benchmark_csv") else ""
        ),
    shell:
        "eskape-tvf figures "
        "{params.benchmark_flag} "
        "--outdir {OUTDIR}/figures --dpi 600"
