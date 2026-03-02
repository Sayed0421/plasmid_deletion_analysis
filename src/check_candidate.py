def main():
    # User's Candidate
    user_seq = "GAAAAACGGGACAGGATGTGTAATTGTAATACCGTCACACGCGACGCTATTACAATTACCATCTGGTCAGGGCTTCGCCCCGACACCCC"
    
    # My Findings (from walkthrough.md/analysis)
    
    # 1. Deleted Sequence (WT Unique)
    deleted_seq = "CTGCAGGCTGTTGTTGCTTTTCCGGAGTGTCCGGAATATCAAGCCCCTGTGGAAGACTGGCAATGAACGTCTGATTATTGCGGGCTGCAGCTGCGGCCCCTCGTTCATTATCCGCTCTTAACAGTTCACGATAGTGAGGCGTTTCGGTAACGCTGCGCGTTCCGCCGCTTGCTGCACTGTTAATGTTCACGGCTGACTGCATATCGCTGTTACTCCCTGATAGTTTGGAAAACGCGATATAGCCGCCGCCAAATAAGATGATGCTGCCCAGTCCAAGCAGGGCAGCCAGTTTCTTTCCGGATTTACCGGCATCCTGTTCAGCACTCATGATTACTCCAGTTCTGGTGTCACGTGAACGGACTGGCCATTCACAGAGAAAGTCAGTAGTGGGGTGACGGGA"
    
    # 2. Junction/Gap Sequence (Transformant Unique)
    junction_seq = "TGTCTGTCCTTCTATACGTTCCTGGTCCTGTGCCGTCAAAATCAGAGCAAAATCCAGTGAACGCACCTGAGTGGCTTCCACAGCAATACGGTCCGTATAGTATGCCCCCACTTCATCAAGGAAACACAGATAAGGGAAACGCCCCTTATATTTTTTGACTTCCAGTGCATCGGAATCAGTTCCTTCGAGGCGGTAGCCCAAATCACGGGCGAGAATCATACTTTTCTGGGTGATAAACATTCGTCCCAGAGCAGACGTTGTATGCGCTGATGTATCCAGAGCGGGGATCATTACCATCAGAATCCTGTCGCTGTGAATGCTGTCACGGATATCGATATCACCGGAATCTTCAGCAAAAATATCCCCGAATGCTTCCGTGAATGTGCTGAAAGTTTCAGAAAACTGCCCGGAGAGATAAGCATGTTGTTTTCTGGGTTCTTCCGTCCAGGCTGATGGTGTCCTGACCAGCGACAGGTCGAA"

    def reverse_complement(seq):
        complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
        return "".join(complement.get(base, base) for base in reversed(seq))

    print(f"User Sequence ({len(user_seq)} bp): {user_seq}")
    
    # Check 1: Is it in the Deleted Sequence?
    print("\n--- Checking vs Deleted Sequence ---")
    if user_seq in deleted_seq:
        print("MATCH FOUND: User sequence is part of the DELETED region (Forward).")
    elif reverse_complement(user_seq) in deleted_seq:
        print("MATCH FOUND: User sequence is part of the DELETED region (Reverse Complement).")
    else:
        # Fuzzy check
        import difflib
        s = difflib.SequenceMatcher(None, user_seq, deleted_seq)
        match = s.find_longest_match(0, len(user_seq), 0, len(deleted_seq))
        print(f"Longest partial match: {match.size} bp")
        if match.size > 20:
             print(f"  Seq: {user_seq[match.a:match.a+match.size]}")

    # Check 2: Is it in the Junction Sequence?
    print("\n--- Checking vs Junction/Gap Sequence ---")
    if user_seq in junction_seq:
        print("MATCH FOUND: User sequence is part of the NEW JUNCTION region (Forward).")
    elif reverse_complement(user_seq) in junction_seq:
        print("MATCH FOUND: User sequence is part of the NEW JUNCTION region (Reverse Complement).")
    else:
        # Fuzzy check
        s = difflib.SequenceMatcher(None, user_seq, junction_seq)
        match = s.find_longest_match(0, len(user_seq), 0, len(junction_seq))
        print(f"Longest partial match: {match.size} bp")
        if match.size > 20:
             print(f"  Seq: {user_seq[match.a:match.a+match.size]}")
             
    print("\n--- Extended Search in ALL Contigs ---")
    # We don't have all contigs loaded here. 
    # Let's write a small finder in analyze_plasmid.py instead or paste the contigs here.
    # For now, let's paste the 'Junction Contigs' from the log to see if it matches any other candidate.
    
    extra_junctions = [
        "GGCTGCTGTATCGCAGTTGAGAGGCTGGGATTATCGCGATCGCCGTAAAGACAGGTCACGCACAACGACGACAGACCGCTGTGTCGTGCTTTGTGAACCGGGCGGAACGCCGGTATACGGTAATACCGGTGATCTCGAGGCCCGTCTGCAGAAGAACGGGAGTGTTCGTTTCCGTGACCGTCGGACGGGAGAGTTTGTCTGTACGGATTATGGTGACAGGGTTGTTTTCCGTAATCACCATGACCGCAATGCGCTGGCAGATAAACTGGATTTGATTGCACCGGTATTATTCGGGCGTGATCCACGCATGGGTTTTGAACCAGAAGGAAACGACAAACAATTTAACCAGGTCTTTGCTGAAATGGTTGCCTGGCATAATGTGACAGGCCGTACCGGTCACGAAGACTACAGGATTACGCGACCGGACGTGGATCATCACCGTGAAGGAAGTGAACGCTACTACCGCGATTATATCGCGGCGAACAGCAACGATGACGCATCACTGCCTCCGCCGGAG",
        "ATCAGTTCCTTCGAGGCGGTAGCCCAAATCACGGGCGAGAATCATACTTTTCTGGGTGATAAACATTCGTCCCAGAGCAGACGTTGTATGCGCTGATGTATCCAGAGCGGGGATCATTACCATCAGAATCCTGTCGCTGTGAATGCTGTCACGGATATCGATATCACCGGAATCTTCAGCAAAAATATCCCCGAATGCTTCCGTGAATGTGCTGAAAGTTTCAGAAAACTGCCCGGAGAGATAAGCATGTTGTTTTCTGGGTTCTTCCGTCCAGGCTGATGGTGTCCTGACCAGCGACAGGTCGAAACCGGGAACGTCCTGAAGGTAGTTACGTAACGGTGCGATAGCTTCTTCCGGCCACTGATCATCGAGGCCACGACAGTAAAGTTTGGCCATCCCTTCGAGAGTCATATGTTCACGGAGCATCTGCAGCGACATTGTTTTGCCTTCGCGCACACACCAGAATTTAGTACCAAATACCAGTGCCTTATTC",
        "TGATCTCCATCGCCACGCCGGAAGAAATACCGGATTCAGTCCGCTGGTCTTCCGGGATGTCCTCCAGGCGCGCCAGGACGGTTCTGATTTCATGATCGGACAGGGAAATATCCATTCCGTCAGCGAGGGCCTGAATCTCTTCCGGGGACCAGATAACCAGCATCAGCGGCATGTCTCCCGGATACTTTGCTGCCAGCGCCCGGCAGAGCGTTTCGCATGTTCCGTACATTCTCATCTCCTTCTCAGTCTTTAAAGCACGCATCCAGTTCCAGAATTTCGGTATATGCCTCCATCAGGAGGCGGTTTGCGCGAAACAACGTCTGACGCACCAGACGTTCCGGCAGGGTGTCGGCATTAAAGCTGTACCGCTGCTCCATCTCATTCATGGTTGTACGCAGGTCGCACATGGCATTGGCCACCTCCGCCACTTCGGCGCGCAGTTTTTCGTGTCCTGCAT"
    ]
    
    for i, seq in enumerate(extra_junctions):
         if user_seq in seq:
             print(f"FOUND in Junction Contig {i+2}")
         elif reverse_complement(user_seq) in seq:
              print(f"FOUND in Junction Contig {i+2} (RC)")
         else:
             # Fuzzy
             s = difflib.SequenceMatcher(None, user_seq, seq)
             match = s.find_longest_match(0, len(user_seq), 0, len(seq))
             if match.size > 20:
                 print(f"Partial match in Junction Contig {i+2}: {match.size} bp")

    print("\n--- Searching in Raw FASTQ Files ---")
    import gzip
    
    def search_fastq(filename, query_seq, rc_query_seq):
        print(f"Scanning {filename}...")
        count_fwd = 0
        count_rc = 0
        total_reads = 0
        
        try:
            with gzip.open(filename, 'rt') as f:
                for i, line in enumerate(f):
                    if i % 4 == 1: # Sequence line
                        seq = line.strip()
                        total_reads += 1
                        if query_seq in seq:
                            count_fwd += 1
                        if rc_query_seq in seq:
                            count_rc += 1
                        
                        if total_reads % 10000 == 0:
                            print(f"  Scanned {total_reads} reads...", end='\r')
                            
            print(f"  Scanned {total_reads} reads. Done.")
            return count_fwd, count_rc
        except FileNotFoundError:
            print(f"  File {filename} not found.")
            return 0, 0

    wt_file = "wt_combined.fastq.gz"
    trans_file = "transformant_combined.fastq.gz"
    
    rc_user = reverse_complement(user_seq)
    
    f_wt, r_wt = search_fastq(wt_file, user_seq, rc_user)
    print(f"WT Reads containing User Seq: Fwd={f_wt}, RC={r_wt}")
    
    f_trans, r_trans = search_fastq(trans_file, user_seq, rc_user)
    print(f"Transformant Reads containing User Seq: Fwd={f_trans}, RC={r_trans}")

    print("\n--- K-mer Validation (k=31) ---")
    
    def get_kmers(seq, k):
        return [seq[i:i+k] for i in range(len(seq) - k + 1)]
        
    user_kmers = get_kmers(user_seq, 31)
    rc_kmers = get_kmers(rc_user, 31)
    
    if not user_kmers:
        print("User sequence too short for k=31.")
        return

    print(f"Checking {len(user_kmers)} k-mers from User Sequence...")
    
    def check_kmers_in_file(filename, kmers):
        found_counts = {kmer: 0 for kmer in kmers}
        try:
            with gzip.open(filename, 'rt') as f:
                for i, line in enumerate(f):
                    if i % 4 == 1:
                        seq = line.strip()
                        # Optimization: check if any kmer is in seq (slow)
                        # Better: count kmers in seq?
                        # Since we have few target kmers (89-31=58), we can just check existence.
                        for kmer in kmers:
                            if kmer in seq:
                                found_counts[kmer] += 1
            return found_counts
        except FileNotFoundError:
            return {}

    wt_hits = check_kmers_in_file(wt_file, set(user_kmers + rc_kmers))
    
    total_wt_hits = sum(wt_hits.values())
    print(f"Total K-mer hits in WT: {total_wt_hits}")
    
    trans_hits = check_kmers_in_file(trans_file, set(user_kmers + rc_kmers))
    total_trans_hits = sum(trans_hits.values())
    print(f"Total K-mer hits in Transformant: {total_trans_hits}")
    
    if total_trans_hits == 0 and total_wt_hits == 0:
        print("Confirmed: No constituent k-mers found in any reads.")
    else:
        print("Partial k-mers found! Detailed hits:")
        for kmer, count in trans_hits.items():
            if count > 0:
                print(f"  {kmer}: {count}")

if __name__ == "__main__":
    main()
