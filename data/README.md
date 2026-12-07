# Input data

Sequence data are not tracked in this repository (see `.gitignore`). Two inputs are needed to
reproduce the analysis.

## 1. Reference plasmid

pESBL-EA11, GenBank accession **NC_018659** (88,544 bp). Fetch it with:

```bash
bash scripts/fetch_reference.sh
```

This writes `data/NC_018659.fasta` and checks the length is 88,544 bp. Every feature coordinate
in `src/map_and_verify_oriT.py` is defined against this accession, so substituting a different
assembly of the same plasmid will silently shift the reported loci.

## 2. Oxford Nanopore reads

| File | Library | Barcode |
| --- | --- | --- |
| `wt_combined.fastq.gz` | wild-type *E. coli* MC1061-pESBL | barcode08 |
| `transformant_combined.fastq.gz` | MC1061-pESBL ΔoriT | barcode07 |

Libraries were prepared with the ONT Rapid Barcoding Kit (SQK-RBK114.24, 10 ng input per sample),
sequenced on a MinION R10.4.1 flow cell (FBA33774), and base-called in high-accuracy mode
(`dna_r10.4.1_e8.2_400bps_hac@v5.0.0`).

**Availability:** these FASTQ files are not yet deposited in a public sequence archive. Before
submission they should be deposited in ENA or SRA and the accession recorded here and in the
manuscript's data availability statement, since a GitHub repository is not an accepted archive
for raw sequence data.

Place both FASTQ files in this directory and run:

```bash
python src/map_and_verify_oriT.py \
  data/NC_018659.fasta \
  data/wt_combined.fastq.gz \
  data/transformant_combined.fastq.gz \
  results
```
