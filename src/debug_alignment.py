def main():
    # Deleted Contig 1
    del_seq = "CTGCAGGCTGTTGTTGCTTTTCCGGAGTGTCCGGAATATCAAGCCCCTGTGGAAGACTGGCAATGAACGTCTGATTATTGCGGGCTGCAGCTGCGGCCCCTCGTTCATTATCCGCTCTTAACAGTTCACGATAGTGAGGCGTTTCGGTAACGCTGCGCGTTCCGCCGCTTGCTGCACTGTTAATGTTCACGGCTGACTGCATATCGCTGTTACTCCCTGATAGTTTGGAAAACGCGATATAGCCGCCGCCAAATAAGATGATGCTGCCCAGTCCAAGCAGGGCAGCCAGTTTCTTTCCGGATTTACCGGCATCCTGTTCAGCACTCATGATTACTCCAGTTCTGGTGTCACGTGAACGGACTGGCCATTCACAGAGAAAGTCAGTAGTGGGGTGACGGGA"
    
    # Junction Contig 1
    junc_seq = "AAAACTCAGCCGTGCCTGCCGTGAGCTTGAACTGAAGCATGGTTTTGCTCCGGATAACGGTTGCTGGGTCCATGCGCCGGGAAATCGTATCGTTCGCAAAACTGCCGTTGAACGTGATCGCCAGAACGCCTGGACACGCGGAAAAAAACAAACTTTTCGCGAGTATGTTGCGCAGACAGCGGTCGCTGGTTTACGCAGTGAACCTGTACATGACTGGTTATCCCTGCATCGTCGTCTTGCGGAAGATGGTCTGTACCTGTCTCAGATGGACGGAAAATTTCTGGTGATGGATGGCTGGGATCGCAACAGGGGAGGTGTACAGCTTGACTCGTTTGGTCCCTCCTGGTGTGCAGAAAAACTCATGAAAAAAATGGGTGACTACACGCCAGTACCAAAAGACATTTTCAGCCAGGTGGAAGCACCAGGACGCTATAATCCGGACTTCATTGCCGCTGATGTTCGCCCGGAAAAAATCGCTGAAACAGAAAGTCTGCAGCAGTATGCCTGTCGTCACCTTGGAGAACGTCTGCCGGAAATGGCACGGGAAGGACGGCTGGAAAACTGCCAGGCTATTCACCGCACACTGGCTGAAGCGGGATTATGGATGCGTGTTCAGCAT"

    def reverse_complement(seq):
        complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
        return "".join(complement.get(base, base) for base in reversed(seq))
        
    rc_del = reverse_complement(del_seq)
    
    print(f"Deleted Len: {len(del_seq)}")
    print(f"Junction Len: {len(junc_seq)}")
    
    # Check for shorter k-mer matches to see if we have ANY overlap
    k = 15
    print(f"\nChecking for {k}-mer overlaps between Deleted Contig 1 and Junction Contig 1:")
    
    found_overlap = False
    for i in range(len(del_seq) - k + 1):
        kmer = del_seq[i:i+k]
        if kmer in junc_seq:
            print(f"MATCH (Del): Pos {i} in Del -> Pos {junc_seq.find(kmer)} in Junc. Seq: {kmer}")
            found_overlap = True
            
    if not found_overlap:
        print("No overlap found with Forward Deleted Sequence.")
        
    print(f"\nChecking for {k}-mer overlaps between RC Deleted Contig 1 and Junction Contig 1:")
    
    found_rc_overlap = False
    for i in range(len(rc_del) - k + 1):
        kmer = rc_del[i:i+k]
        if kmer in junc_seq:
            print(f"MATCH (RC Del): Pos {i} in RC Del -> Pos {junc_seq.find(kmer)} in Junc. Seq: {kmer}")
            found_rc_overlap = True

    if not found_rc_overlap:
        print("No overlap found with RC Deleted Sequence.")
        
    # Maybe check OTHER filtered contigs?
    # Maybe the "Deleted Contig" is from a different part of the plasmid that is also missing (unlikely if unique count is good).
    # Or maybe the "Junction" is too short to cover the flanks.
    
    # Let's brute force check ALL Deleted Contigs vs ALL Junction Contigs (top 5)
    # But for now, this script is just checking the top 1.

if __name__ == "__main__":
    main()
