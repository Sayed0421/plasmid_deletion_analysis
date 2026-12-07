# Plasmid Deletion Analysis Pipeline

Bioinformatics pipeline used to verify the ΔoriT deletion in *Escherichia coli* MC1061 harbouring
the 88.5 kb IncI1 plasmid pESBL-EA11 (GenBank: NC_018659) from Oxford Nanopore Technologies (ONT)
sequencing data.

This repository supports the sequencing verification reported in the manuscript *"Vesicle-associated
ESBL plasmid transfer persists after UV-C disinfection but is suppressed by optimized UV-C/H₂O₂
treatment"* (Sayed, Chatzimichail and Fatta-Kassinos).

## Overview

`src/map_and_verify_oriT.py` performs reference-guided read alignment with minimap2 against
pESBL-EA11 (NC_018659) in order to:

- verify the 121-bp oriT deletion (70,316–70,436 bp) from single-read evidence;
- confirm retention of blaCTX-M-15, blaTEM-1, and the IncI1 transfer backbone (nikB, traY);
- recompute the read-level QC figures quoted in the manuscript methods directly from the FASTQ files;
- test the deletion junction against a scarless deletion, to distinguish a clean knockout from one
  retaining a scar or cassette;
- scan the whole plasmid for structural differences of >= 20 bp, not only the oriT window;
- generate the coverage figure and the summary tables.

An earlier exploratory reference-free k-mer (k = 31) subtraction workflow
(`src/analyze_plasmid.py`) is retained for archival transparency. It predates the availability of
the NC_018659 reference and is not the basis of any claim in the manuscript. **Its sizing of the
deletion is wrong**: it concluded that ~400 bp was deleted and replaced by ~480 bp of novel
junction sequence, which the reference-guided alignment contradicts. See the note at the head of
[`docs/methods.md`](docs/methods.md) for why, and for the one result in that workflow that does
stand.

## Verification results

Feature-level depth and breadth are in `results/pESBL_sequencing_summary.csv`. Headline figures:

| | Wild-type (barcode08) | ΔoriT (barcode07) |
| --- | --- | --- |
| Reads base-called | 3,099 (1.16 Mb) | 9,262 (2.63 Mb) |
| Reads ≥ 200 bp | 670 | 2,429 |
| Mean Q | 23.4 | 22.4 |
| Reads mapped to pESBL-EA11 | 160 (191,327 bp) | 302 (349,365 bp) |
| Breadth ≥ 1× / mean depth | 87.3% / 2.15× | 97.8% / 3.91× |
| Deleted locus (70,316–70,436) | 2.96× / 100% breadth | 0.02× / 2.5% breadth |
| Reads spanning oriT core, MAPQ = 60 | 3 (2,113–5,056 bp, intact) | 6 (1,080–5,704 bp, Δ121 bp) |
| Junction identity to a scarless deletion | n/a | 94.2–100% across all 6 reads |
| Structural differences ≥ 20 bp with ≥ 2 reads | none | the 121-bp oriT deletion only |

Mean Q is reported here as the manuscript states it. See the note in
[`docs/methods_reference_guided.md`](docs/methods_reference_guided.md): recomputed with
error-probability averaging these libraries are Q11.0 and Q10.3, and the higher figures come from
averaging Phred scores arithmetically.

The deletion call rests on single-read evidence rather than on depth ratios: individual reads
align either side of the locus at MAPQ = 60 and carry a 121-bp deletion in their CIGAR string,
and no read in the ΔoriT library supports the intact locus. Per-read evidence is written to
`results/pESBL_orit_spanning_reads.csv`.

Mean depth is low in both libraries (2.15× and 3.91×), which is adequate for this structural
question but not for base-level variant calling. One consequence is worth noting: across the full
861-bp blaTEM-1 gene the ΔoriT library reaches 66.2% breadth at 1.12× mean depth, while the 113-bp
qPCR amplicon used throughout the study is covered at 100% breadth and 2.00× in both libraries. No
read carries a deletion within blaTEM-1. Claims about blaTEM-1 retention in the ΔoriT derivative
are therefore made at amplicon level in `docs/methods_reference_guided.md`.

## Project structure

```
├── src/
│   ├── map_and_verify_oriT.py       # Primary reference-guided minimap2 verification script
│   ├── analyze_plasmid.py           # Legacy reference-free k-mer (k=31) script
│   ├── check_candidate.py           # Legacy k-mer candidate sequence check
│   ├── analyze_sequences.py         # Sequence comparison utilities
│   └── debug_alignment.py           # Debugging utilities
├── scripts/
│   └── fetch_reference.sh           # Downloads NC_018659 from NCBI into data/
├── data/                            # Reference FASTA and input FASTQ (not tracked; see data/README.md)
├── results/
│   ├── pESBL_oriT_verification.png  # Two-panel coverage & single-read ΔoriT figure
│   ├── pESBL_sequencing_summary.csv # Feature-level depth and breadth summary
│   ├── pESBL_sequencing_summary.xlsx
│   └── report.html                  # Legacy k-mer HTML dashboard
├── docs/
│   ├── methods_reference_guided.md  # Methods for the minimap2 verification pipeline
│   ├── methods_reference_guided.docx
│   └── methods.md                   # Legacy k-mer methods writeup
├── requirements.txt
└── README.md
```

Running the pipeline also writes `results/pESBL_read_stats.csv`,
`results/pESBL_orit_spanning_reads.csv`, `results/pESBL_structural_variants.csv`,
`results/pESBL_orit_junction.csv`, `results/pESBL_orit_junction.fasta`, the vector figure
`results/pESBL_oriT_verification.pdf`, and the intermediate SAM files.

## Usage

### 1. Reference-guided verification

Fetch the reference and place the FASTQ files in `data/` as described in
[`data/README.md`](data/README.md), then:

```bash
pip install -r requirements.txt     # numpy, matplotlib
bash scripts/fetch_reference.sh     # writes data/NC_018659.fasta

python src/map_and_verify_oriT.py \
  data/NC_018659.fasta \
  data/wt_combined.fastq.gz \
  data/transformant_combined.fastq.gz \
  results
```

The script prints the per-library read, mapping and spanning-read figures to stdout so they can be
compared against the table above.

### 2. Legacy reference-free k-mer pipeline (archival)

```bash
python src/analyze_plasmid.py
python src/check_candidate.py
```

## Methods

The reference-guided methodology and summary statistics are in
[`docs/methods_reference_guided.md`](docs/methods_reference_guided.md). The archival k-mer
approach is documented in [`docs/methods.md`](docs/methods.md).

## Requirements

- minimap2 ≥ 2.24 on PATH
- Python 3.8+ with numpy and matplotlib (`requirements.txt`)

## Data availability

The ONT read files are not tracked here and are not yet deposited in a public sequence archive.
See [`data/README.md`](data/README.md).

## Licence

MIT, see [LICENSE](LICENSE).
