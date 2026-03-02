def needleman_wunsch(seq1, seq2):
    # Simplified wrapper or just use difflib for close matches if sequences are clean
    # For now, let's just use string finding if valid, or a simple aligner
    pass

def find_overlap(s1, s2, min_len=15):
    """Finds the longest suffix of s1 that matches a prefix of s2."""
    max_ov = 0
    for i in range(min_len, min(len(s1), len(s2)) + 1):
        if s1.endswith(s2[:i]):
            max_ov = i
    return max_ov

# We have:
# Deleted Contig 1 (WT specific): 
# CTGCAGGCT... (400bp) ... GACGGGA
#
# Junction Contig 1 (Transformant specific):
# AAAACT...
#
# This is tricky without a full reference. 
# The "Deleted Contig" represents the sequence present in WT but missing in Transformant.
# The "Junction Contig" represents the sequence spanning the deletion in the Transformant.
#
# So, the FLANKING sequences of the "Deleted Contig" in the WT should match the FLANKING sequences of the "Junction Contig".
#
# Let's save the contigs to files to manually inspect or run a more complex python alignment script.

deleted_1 = "CTGCAGGCTGTTGTTGCTTTTCCGGAGTGTCCGGAATATCAAGCCCCTGTGGAAGACTGGCAATGAACGTCTGATTATTGCGGGCTGCAGCTGCGGCCCCTCGTTCATTATCCGCTCTTAACAGTTCACGATAGTGAGGCGTTTCGGTAACGCTGCGCGTTCCGCCGCTTGCTGCACTGTTAATGTTCACGGCTGACTGCATATCGCTGTTACTCCCTGATAGTTTGGAAAACGCGATATAGCCGCCGCCAAATAAGATGATGCTGCCCAGTCCAAGCAGGGCAGCCAGTTTCTTTCCGGATTTACCGGCATCCTGTTCAGCACTCATGATTACTCCAGTTCTGGTGTCACGTGAACGGACTGGCCATTCACAGAGAAAGTCAGTAGTGGGGTGACGGGA"

junction_1 = "AAAACTCAGCCGTGCCTGCCGTGAGCTTGAACTGAAGCATGGTTTTGCTCCGGATAACGGTTGCTGGGTCCATGCGCCGGGAAATCGTATCGTTCGCAAAACTGCCGTTGAACGTGATCGCCAGAACGCCTGGACACGCGGAAAAAAACAAACTTTTCGCGAGTATGTTGCGCAGACAGCGGTCGCTGGTTTACGCAGTGAACCTGTACATGACTGGTTATCCCTGCATCGTCGTCTTGCGGAAGATGGTCTGTACCTGTCTCAGATGGACGGAAAATTTCTGGTGATGGATGGCTGGGATCGCAACAGGGGAGGTGTACAGCTTGACTCGTTTGGTCCCTCCTGGTGTGCAGAAAAACTCATGAAAAAAATGGGTGACTACACGCCAGTACCAAAAGACATTTTCAGCCAGGTGGAAGCACCAGGACGCTATAATCCGGACTTCATTGCCGCTGATGTTCGCCCGGAAAAAATCGCTGAAACAGAAAGTCTGCAGCAGTATGCCTGTCGTCACCTTGGAGAACGTCTGCCGGAAATGGCACGGGAAGGACGGCTGGAAAACTGCCAGGCTATTCACCGCACACTGGCTGAAGCGGGATTATGGATGCGTGTTCAGCAT"

# The "Deleted Contig" is a chunk OF the deletion, or potentially the WHOLE deletion. 
# If it's the whole deletion, its ends should align to the junction. 
# But wait, the "Junction" contig is sequences present in Transformant but NOT in WT (because it bridges the gap, creating a new k-mer context across the junction).
# Actually, the Junction Contig from the k-mer assembler (Greedy) is built from k-mers UNIQUE to the transformant. 
# These unique k-mers only exist AT the junction boundary (20-30bp).
# If the assembler built a 619bp contig, that implies a very large unique region. 
# Possibility 1: The "Junction" is actually a region that was misassembled or is indeed a novel insertion/rearrangement.
# Possibility 2: The deletion brought two distant regions together, creating a new long ORF or sequence context that the assembler extended far.

print("Deleted Contig Length:", len(deleted_1))
print("Junction Contig Length:", len(junction_1))

# Let's check if the ends of 'Deleted Contig 1' appear in 'Junction Contig 1'.
# They shouldn't, because Deleted Contig is unique to WT.
# BUT, the FLANKS should be shared.
# The standard k-mer subtraction removes shared k-mers. 
# So 'Deleted Contig' essentially IS the deletion (plus/minus k-1 bases).
# And 'Junction Contig' IS the new sequence (plus/minus k-1 bases).
#
# If it's a clean deletion:
# WT:   [Left Flank] [Deleted Region] [Right Flank]
# Trans:[Left Flank] [Junction]       [Right Flank]
#
# Unique WT: [Deleted Region] (mostly)
# Unique Trans: [Junction] (mostly)
#
# If the deletion is simple (A--Del--B becomes A--B), the "Junction" is just the boundary A-B.
# The k-mers spanning A-B are unique.
# With k=31, we expect a Junction Contig of length ~60bp (30bp Left + 30bp Right).
#
# Why is Junction Contig 1 619bp long?
# - Maybe the Transformant isn't just a deletion.
# - Maybe it's a circularization artifacts.
# - Maybe the "Unique" filter failed (min_count=3 might be too low/high?).
#
# Let's try to verify if Junction Contig 1 contains the 20bp flanks of the Deletion.
