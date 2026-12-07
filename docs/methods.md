# Methods: Identification of Plasmid Deletion using K-mer Analysis

> **Superseded. Retained for transparency only; not the basis of any claim in the manuscript.**
>
> This document describes an exploratory reference-free workflow carried out before the
> NC_018659 reference was used. Its sizing of the deletion is wrong. It concluded that
> approximately 400 bp was deleted and replaced by approximately 480 bp of novel junction
> sequence. Reference-guided alignment of the same reads (see
> [`methods_reference_guided.md`](methods_reference_guided.md)) shows a 121-bp deletion at
> 70,316–70,436 bp with no insertion, supported by six independent reads of 1,080–5,704 bp at
> MAPQ = 60 that align either side of the locus.
>
> The discrepancy is a limitation of the method, not of the data: greedy k-mer extension and
> fuzzy flank matching by Levenshtein distance are not reliable for sizing a structural event at
> 2–4x coverage of error-prone reads, because spurious extensions inflate contig length and the
> flank anchors can be placed tens to hundreds of bases away from the true breakpoint.
>
> One result in this document does stand, because it does not depend on the assembly step: the
> k-mer presence test of the 89-bp candidate sequence (50 of 59 constituent 31-mers present in
> wild-type reads, 0 of 59 in the ΔoriT reads). That is alignment-independent evidence that the
> sequence is absent from the mutant. If the candidate was the 89-bp oriT core
> (70,348–70,436 bp), this test corroborates the deletion call by an orthogonal route; confirm
> the identity of the candidate sequence before citing it as such.

## Genomic DNA Sequencing and Data Preprocessing
Plasmid DNA from both the Wild Type (WT) and the putative deletion transformant was sequenced using the Oxford Nanopore Technologies (ONT) platform. The raw sequencing data, provided as FASTQ files, were quality-checked and aggregated into single files for each sample (`wt_combined.fastq.gz` and `transformant_combined.fastq.gz`). No additional read trimming or filtering was performed prior to k-mer analysis.

## De Novo identification of Structural Variants
Due to the absence of a high-quality reference genome for the specific plasmid backbone in this context, a reference-free, k-mer-based assembly approach was employed to identify structural variants.

### K-mer Counting and Filtering
All 31-mer sequences (subsequences of length k=31) were counted in both the WT and Transformant datasets using a custom Python script. To mitigate sequencing errors characteristic of Nanopore data, a minimum occurrence threshold (coverage ≥ 3) was applied. 
- **Unique K-mer Identification:** Two sets of unique k-mers were generated:
    1.  **WT-Specific k-mers:** Present in WT (≥3x) but absent or low-abundance (<3x) in the Transformant. These represent the deleted sequence.
    2.  **Transformant-Specific k-mers:** Present in Transformant (≥3x) but absent in WT. These represent the novel junction sequence formed after deletion.

### Targeted De Novo Assembly
The identified unique k-mers were assembled into longer contiguous sequences (contigs) using a greedy extension algorithm.
1.  **Deletion Contig Assembly:** WT-specific k-mers were assembled to reconstruct the sequence missing in the transformant. This yielded a primary contig of approximately 400 bp (Deleted Contig 1).
2.  **Junction Contig Assembly:** Transformant-specific k-mers were assembled to reconstruct the novel sequence at the mutation site. This yielded a primary contig of approximately 480 bp (Junction Contig 808).

### Structural Verification and Flank Mapping
To determine the precise genomic location of the deletion, a local *de novo* assembly of the transformant plasmid was performed using all high-abundance k-mers from the transformant dataset. This produced a 932 bp contig spanning the mutation site.
The flanking regions of the "Deleted Contig" were mapped to this 932 bp local assembly using a fuzzy string matching algorithm (Levenshtein distance) to account for sequencing errors. 
- The **Start Flank** of the deletion mapped to position 235 of the local assembly.
- The **End Flank** of the deletion mapped to position 745 of the local assembly.
This confirmed that the ~400 bp deleted region was replaced by the identified ~480 bp junction sequence at this specific locus.

## Validation of Candidate Sequences
To verify the origin of specific sequences of interest (e.g., user-provided candidate sequences), a k-mer coverage analysis was performed.
1.  **Sequence Decomposition:** The candidate sequence (89 bp) was decomposed into its constituent 31-mers ($L - k + 1 = 59$ k-mers).
2.  **Raw Read Search:** Each constituent 31-mer was searched against the full raw read datasets for both Wild Type and Transformant. This approach is robust to sequencing errors, as it requires only short identical matches rather than full-length alignment.
3.  **Result:** 
    - In the **Wild Type** dataset, 50 out of 59 (85%) of the candidate's k-mers were found, confirming its presence.
    - In the **Transformant** dataset, 0 out of 59 (0%) k-mers were found.
    
This differential abundance (High in WT, Zero in Transformant) definitively assigns the candidate sequence to the **Deleted Region**, confirming it was successfully excised during the mutagenesis technique.
