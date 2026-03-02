# Plasmid Deletion Analysis Pipeline

This repository contains a bioinformatics pipeline designed to analyze Nanopore sequencing data to verify plasmid deletions without a reference genome.

## Overview

The pipeline uses a K-mer based approach (k=31) to identify sequences that are unique to the Wild Type (deleted regions) and unique to the Transformant (new junctions). It then performs *de novo* assembly of these unique k-mers to reconstruct the deleted and inserted sequences.

**Key Features:**
- Reference-free identification of structural variants.
- Custom greedy dictionary-based assembly.
- Fuzzy string matching (Levenshtein) to map variations to local assemblies.
- **Enhanced Visualization:** Interactive HTML report (`results/report.html`) featuring:
    - Gene Map Schematic (Visualization of deletion/insertion).
    - Interactive K-mer distribution charts.
    - Candidate sequence validation dashboard.
    - Tabbed interface for sequences and alignments.

## Project Structure

```
├── src/                # Python scripts for analysis
│   ├── analyze_plasmid.py    # Main analysis logic (K-mer counting, assembly)
│   ├── check_candidate.py    # Verification script for candidate sequences
│   ├── analyze_sequences.py  # Sequence comparison utilities
│   └── debug_alignment.py    # Debugging tools
├── data/               # Input FASTQ files (not included in repo)
├── results/            # Output files and reports
│   └── report.html           # Interactive dashboard of findings
├── docs/               # Documentation
│   └── methods.md            # Detailed methodology writeup
└── README.md           # This file
```

## Usage

1.  **Prepare Data:** Place your combined FASTQ files (`wt_combined.fastq.gz` and `transformant_combined.fastq.gz`) in the root directory.
2.  **Run Analysis:**
    ```bash
    python src/analyze_plasmid.py
    ```
3.  **View Results:** Open `results/report.html` in your web browser to see the visualization of k-mer counts, sequence alignments, and identified mutations.
4.  **Verify Candidates:** To check a specific candidate sequence against the findings:
    ```bash
    python src/check_candidate.py
    ```

## Methods
For a detailed description of the algorithms and approach used, see [docs/methods.md](docs/methods.md).

## Requirements
- Python 3.x
- `gzip`, `collections`, `difflib` (Standard Library)
