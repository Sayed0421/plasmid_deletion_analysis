# Methods: Reference-Guided Verification of the pESBL-EA11 ΔoriT Deletion

## Sequencing and base-calling

Plasmid DNA from wild-type *E. coli* MC1061-pESBL (barcode08, `wt_combined.fastq.gz`) and the
MC1061-pESBL ΔoriT derivative (barcode07, `transformant_combined.fastq.gz`) was prepared using
the ONT Rapid Barcoding Kit (SQK-RBK114.24, 10 ng input per sample) and sequenced on a MinION
R10.4.1 flow cell (FBA33774). Base-calling was performed in high-accuracy mode
(`dna_r10.4.1_e8.2_400bps_hac@v5.0.0`), yielding 3,099 reads (1.16 Mb; 670 reads ≥ 200 bp,
mean Q23.4) for wild-type and 9,262 reads (2.63 Mb; 2,429 reads ≥ 200 bp, mean Q22.4) for ΔoriT.

These read-level figures are recomputed from the FASTQ files at run time by
`src/map_and_verify_oriT.py` and written to `results/pESBL_read_stats.csv`, so the values quoted
in the manuscript can be checked against the code output rather than taken on trust.

## Reference-guided mapping and structural verification

Reads were aligned to the pESBL-EA11 reference sequence (GenBank: NC_018659, 88,544 bp) using
minimap2 (v2.24, `-ax map-ont --secondary=no`) via `src/map_and_verify_oriT.py`.

**Wild-type (barcode08).** 160 reads (191,327 bp) mapped to pESBL-EA11, yielding 87.3% breadth
at ≥ 1× and 2.15× mean depth. Three long reads (2,113–5,056 bp, MAPQ = 60) spanned the 89-bp
oriT locus (70,348–70,436 bp) with no deletion.

**ΔoriT (barcode07).** 302 reads (349,365 bp) mapped to pESBL-EA11, yielding 97.8% breadth at
≥ 1× and 3.91× mean depth. Six independent long reads (1,080–5,704 bp, MAPQ = 60) spanned the
oriT locus and confirmed a clean 121-bp deletion at 70,316–70,436 bp, while retaining repA
(2.18×), blaCTX-M-15 (2.15×, 99.9% breadth), blaTEM-1 (2.00× across the 113-bp qPCR amplicon),
nikB (6.70×), and traY (5.80×).

## Coverage depth and the basis of the deletion call

Mean depth over the whole plasmid is low in both libraries (2.15× and 3.91×), which is expected
for a rapid-barcoding run on a shared flow cell and is sufficient for the structural question
asked here but not for base-level variant calling. The deletion call therefore does not rest on
depth ratios across the locus. It rests on single-read evidence: individual reads of 1,080–5,704 bp
that align on both sides of the locus at MAPQ = 60 and carry a 121-bp deletion in their CIGAR
string, with no read in the ΔoriT library supporting the intact locus. Coverage over the deleted
interval falls to 0.02× mean depth and 2.5% breadth in ΔoriT against 2.96× and 100% in wild-type.

Per-read evidence for every read crossing the locus — read identifier, length, MAPQ, aligned
reference span, and the size and coordinates of any deletion ≥ 20 bp — is written to
`results/pESBL_orit_spanning_reads.csv`.

### Circularity of the reference

pESBL-EA11 is a circular plasmid, but NC_018659 is distributed and used here as a linear
sequence. Reads crossing the arbitrary origin of the reference are therefore split or soft-clipped
by minimap2 rather than aligned end to end, which depresses breadth at both ends of the coordinate
space and accounts for part of the shortfall from 100% breadth in the wild-type library. It also
explains small differences between mean depth computed from the coverage array (2.15× and 3.91×)
and mapped bases divided by reference length (2.16× and 3.95×): aligned blocks running past
position 88,544 are truncated. The oriT locus sits at ~70.3 kb, far from the origin, so this does
not affect the deletion call.

### A note on blaTEM-1 breadth in the ΔoriT library

Across the full 861-bp blaTEM-1 gene, the ΔoriT library reaches 1.12× mean depth and 66.2%
breadth at ≥ 1× (see `results/pESBL_sequencing_summary.csv`), against 2.80× and 100% in
wild-type. The 113-bp qPCR amplicon used throughout the study (48,919–49,031 bp) is covered at
2.00× and 100% breadth in both libraries. The gaps in gene-level breadth are a consequence of
sparse read placement at this depth rather than evidence of sequence loss: no read carries a
deletion within blaTEM-1, and the gene is covered end to end in wild-type. Statements about
blaTEM-1 retention in the ΔoriT derivative should be made at amplicon level, or qualified by the
breadth figure, rather than asserted as whole-gene coverage.

## Software

- minimap2 v2.24 (`-ax map-ont --secondary=no`)
- Python 3.8+, numpy, matplotlib (see `requirements.txt`)

Coverage arrays are built directly from SAM CIGAR strings; secondary and supplementary
alignments (SAM flags 256 and 2048) are discarded, and deletions ≥ 20 bp are treated as
structural breaks rather than aligned bases.
