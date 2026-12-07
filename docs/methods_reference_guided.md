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

**The quoted mean Q values do not survive that check.** Phred scores are logarithmic, so they
must be averaged over error probabilities, not arithmetically. Averaging error probabilities
across all bases gives Q11.0 (wild-type) and Q10.3 (ΔoriT). Computing a mean Q per read and
averaging those gives Q8.9 and Q9.0 across all reads, or Q11.5 and Q10.8 restricted to reads
≥ 200 bp. The values of Q23.4 and Q22.4 are reproduced only by taking a straight arithmetic mean
of the Phred characters (Q23.8 and Q23.2), which overstates quality because it averages
exponents rather than error rates. The run is dominated by short low-quality reads: 78% of
wild-type and 74% of ΔoriT reads are under 200 bp, with a mean per-read quality near Q8.
`fastq_stats()` in this repository reports the error-weighted value.

This does not affect the deletion call. Alignment at MAPQ 60 over reads of 1,080–5,704 bp and a
121-bp structural event are robust to base-level error rates of this magnitude, and the junction
comparison above is scored against that error rate rather than assuming accuracy.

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

### Junction sequence and the scarless-deletion test

Coordinates alone cannot distinguish a scarless deletion from one that retains an FRT scar, a
loxP site, or a residual selection cassette, and that distinction matters here: if the ΔoriT
plasmid differs from wild-type by more than the absence of oriT, the conjugation-independence
control is no longer a one-variable comparison.

For every ΔoriT read carrying the deletion, `src/map_and_verify_oriT.py` extracts the query bases
60 bp either side of the breakpoint and compares them with the junction predicted by a scarless
deletion of 70,316–70,436 bp, reporting the edit distance and percent identity per read in
`results/pESBL_orit_junction.csv`. The read sequences and the predicted junction are written to
`results/pESBL_orit_junction.fasta` for inspection or alignment.

Interpretation: identities clustering at the single-read accuracy of the run indicate a clean
deletion. A consistent drop across independent reads, accompanied by excess query bases at the
breakpoint, indicates retained sequence. On synthetic test alignments the comparison separates the
two cases cleanly: a scarless deletion returns 100% identity, and a 34-bp insertion at the
breakpoint returns 74%.

**Result.** All six ΔoriT reads crossing the locus carry the deletion. Two of the six match the
predicted scarless junction exactly (edit distance 0 over a 120-bp window); the remaining four
score 94.2–96.7%, within single-read error for this run. Called deletion sizes are 121 bp in four
reads and 119 and 122 bp in the other two, consistent with one 121-bp event plus indel noise at
the breakpoint. No read shows excess sequence at the junction. The deletion is therefore scarless:
no FRT scar, loxP site or residual selection cassette is retained, and the ΔoriT derivative
differs from wild-type at this locus by the absence of 121 bp and nothing else.

### Structural differences elsewhere on the plasmid

Deletions and insertions of ≥ 20 bp are collected from CIGAR strings across the whole 88,544 bp
reference, not only in the oriT window, clustered by type, size and position, and written with
their supporting read counts to `results/pESBL_structural_variants.csv`. The 20 bp threshold sits
well above the 1–5 bp indel noise characteristic of R10.4.1 reads. This is what supports the
statement that the two plasmids differ only at oriT: any other event of comparable size would
appear in that table. Coverage here does not permit single-nucleotide variant calling, and none is
attempted or claimed.

**Result.** The 121-bp deletion at 70,316–70,436 bp in the ΔoriT library is the only event
supported by more than one read in either library (6 reads, all MAPQ 60). Every other event in
`results/pESBL_structural_variants.csv` is supported by a single read and is not callable at this
coverage. Three observations about those singletons are worth recording. A ~581-bp deletion near
20.6 kb appears once in each library (20,611–21,191 in wild-type, 20,602–21,183 in ΔoriT), so it
is not a difference between the strains. Insertions near 67,242 bp appear in both libraries as
well, and are consistent with alignment artefacts at a repeated element. One ΔoriT read
(fe8f252d) carries three large events at once and is most likely chimeric. A single ΔoriT read
(cbcb43ca) carries a 281-bp deletion at 49,420–49,700 bp, inside the 861-bp blaTEM-1 gene; this is
one read at 1.12x coverage and is not callable, and it falls outside the 113-bp qPCR amplicon
(48,919–49,031 bp), which is covered end to end in both libraries. A targeted PCR across blaTEM-1
in the ΔoriT strain would settle it if certainty is wanted.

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

- minimap2 (`-ax map-ont --secondary=no`); results reproduce identically under v2.24 and v2.31
  (same mapped read counts, breadth and mean depth; mapped base counts differ by under 1%)
- Python 3.8+, numpy, matplotlib (see `requirements.txt`)

Coverage arrays are built directly from SAM CIGAR strings; secondary and supplementary
alignments (SAM flags 256 and 2048) are discarded, and deletions ≥ 20 bp are treated as
structural breaks rather than aligned bases.
