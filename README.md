Plasmid Deletion Analysis Pipeline

This repository contains the bioinformatics pipeline used to verify the ΔoriT deletion in Escherichia coli MC1061 harboring the 88.5 kb IncI1 plasmid pESBL-EA11 (GenBank: NC_018659) from Oxford Nanopore Technologies (ONT) sequencing data.

Overview

The primary workflow (src/map_and_verify_oriT.py) performs reference-guided read alignment with minimap2 against pESBL-EA11 (NC_018659) to verify the 121-bp oriT deletion (70,316–70,436 bp), confirm retention of blaCTX-M-15, blaTEM-1, and the IncI1 transfer backbone (nikB, traY), and generate coverage figures and summary tables.

An earlier exploratory reference-free k-mer (k = 31) subtraction workflow (src/analyze_plasmid.py) is retained in the repository for archival transparency.

Key Features (Primary Reference-Guided Pipeline):

minimap2 (-ax map-ont --secondary=no) alignment of ONT R10.4.1 reads against NC_018659.

Exact base-level read depth and breadth calculation across key plasmid loci (repA, blaCTX-M-15, ISEcp1, blaTEM-1, parB, oriT, nikB, traY).

Single-read junction verification (MAPQ = 60 spanning reads) across the 121-bp ΔoriT locus.

Publication-ready two-panel verification figure (results/pESBL_oriT_verification.png and .pdf) and feature-level summary table (results/pESBL_sequencing_summary.csv).

Project Structure

├── src/
│   ├── map_and_verify_oriT.py       # Primary reference-guided minimap2 verification script
│   ├── analyze_plasmid.py           # Legacy reference-free k-mer (k=31) script
│   ├── check_candidate.py           # Legacy k-mer candidate sequence check
│   ├── analyze_sequences.py         # Sequence comparison utilities
│   └── debug_alignment.py           # Debugging utilities
├── data/                            # Input FASTQ files and reference FASTA (not tracked in repo)
├── results/
│   ├── pESBL_oriT_verification.png  # Two-panel coverage & single-read ΔoriT figure
│   ├── pESBL_oriT_verification.pdf  # Vector version of verification figure
│   ├── pESBL_sequencing_summary.csv # Feature-level depth and breadth summary
│   └── report.html                  # Legacy k-mer HTML dashboard
├── docs/
│   ├── methods_reference_guided.md  # Methods writeup for the minimap2 verification pipeline
│   └── methods.md                   # Legacy k-mer methods writeup
└── README.md                        # This file


Usage

1. Primary Reference-Guided Verification

Prepare Inputs: Place the pESBL-EA11 reference (NC_018659.fasta), wild-type reads (wt_combined.fastq.gz, barcode08), and ΔoriT reads (transformant_combined.fastq.gz, barcode07) in your working directory (or data/).

Run Verification:

python src/map_and_verify_oriT.py NC_018659.fasta wt_combined.fastq.gz transformant_combined.fastq.gz results


Outputs: Inspect results/pESBL_oriT_verification.png, results/pESBL_oriT_verification.pdf, and results/pESBL_sequencing_summary.csv.

2. Legacy Reference-Free K-mer Pipeline (Archival)

python src/analyze_plasmid.py
python src/check_candidate.py


Methods

For the reference-guided verification methodology and summary statistics, see docs/methods_reference_guided.md. The archival k-mer approach is documented in docs/methods.md.

Requirements

minimap2 (≥ 2.24) on PATH

Python 3.8+

numpy, matplotlib (for src/map_and_verify_oriT.py)
