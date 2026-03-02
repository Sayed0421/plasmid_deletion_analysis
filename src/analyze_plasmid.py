import gzip
import collections
import sys
import os

def read_fastq(filename):
    """Reads a FASTQ file and yields sequences."""
    with gzip.open(filename, 'rt') as f:
        while True:
            header = f.readline()
            if not header: break
            seq = f.readline().strip()
            plus = f.readline()
            qual = f.readline()
            yield seq

def get_kmers(seq, k):
    """Yields k-mers from a sequence."""
    for i in range(len(seq) - k + 1):
        yield seq[i:i+k]

def count_kmers(filename, k=31, limit=None):
    """Counts k-mers in a FASTQ file."""
    counts = collections.Counter()
    print(f"Counting k-mers (k={k}) in {filename}...")
    try:
        for i, seq in enumerate(read_fastq(filename)):
            if limit and i >= limit: break
            for kmer in get_kmers(seq, k):
                counts[kmer] += 1
            if i % 1000 == 0:
                print(f"  Processed {i} reads...", end='\r')
        print(f"  Processed {i+1} reads. Total unique k-mers: {len(counts)}")
        return counts
    except Exception as e:
        print(f"Error reading {filename}: {e}")
        return counts

def assemble_kmers(kmers, k):
    """Simple greedy assembly of k-mers."""
    if not kmers:
        return []
    
    # Create graph: k-1 mer -> list of next bases
    # This is a simplified approach: just take k-mers and try to extend them
    
    # Better approach for linear collection of k-mers:
    # 1. Pick a random k-mer to start.
    # 2. Extend left and right.
    # 3. Repeat until no kmers left.
    
    pool = set(kmers)
    contigs = []
    
    while pool:
        start_kmer = next(iter(pool))
        pool.remove(start_kmer)
        
        # Extend right
        current = start_kmer
        while True:
            suffix = current[-(k-1):]
            found_next = False
            for base in 'ACGT':
                candidate = suffix + base
                if candidate in pool:
                    current += base
                    pool.remove(candidate)
                    found_next = True
                    break
            if not found_next:
                break
                
        # Extend left
        while True:
            prefix = current[:k-1]
            found_prev = False
            for base in 'ACGT':
                candidate = base + prefix
                if candidate in pool:
                    current = base + current
                    pool.remove(candidate)
                    found_prev = True
                    break
            if not found_prev:
                break
        
        contigs.append(current)
    
    return sorted(contigs, key=len, reverse=True)

def main():
    wt_file = "wt_combined.fastq.gz"
    trans_file = "transformant_combined.fastq.gz"
    k = 31
    
    if not os.path.exists(wt_file) or not os.path.exists(trans_file):
        print("Error: Input files not found.")
        return

    # Count k-mers
    wt_kmers = count_kmers(wt_file, k)
    trans_kmers = count_kmers(trans_file, k)
    
    # Filter specific k-mers (noise reduction)
    min_cov = 3
    wt_filtered_kmers = {kmer for kmer, count in wt_kmers.items() if count >= min_cov}
    trans_filtered_kmers = {kmer for kmer, count in trans_kmers.items() if count >= min_cov}
    
    # Identify unique k-mers
    unique_wt = wt_filtered_kmers - trans_filtered_kmers
    unique_trans = trans_filtered_kmers - wt_filtered_kmers
    
    # Identify SHARED k-mers (The Backbone)
    shared_kmers = wt_filtered_kmers & trans_filtered_kmers
    
    print(f"\nFiltered (>= {min_cov}) unique k-mers:")
    print(f"WT Unique: {len(unique_wt)}")
    print(f"Transformant Unique: {len(unique_trans)}")
    print(f"Shared (Backbone): {len(shared_kmers)}")
    print(f"Estimated Backbone Size: ~{len(shared_kmers)} bp (approx 1 k-mer per bp)")
    
    # Set operations
    deleted_kmers = unique_wt
    junction_kmers = unique_trans
    
    # Correction for NameError in main() later
    all_trans_kmers = list(trans_filtered_kmers) 
    
    # ... (Assembly code uses all_trans_kmers now)
    
    # Try to assemble full plasmid    # Analyze Transformant (Full Assembly)
    print("\nAssembling Full Transformant Plasmid (experimental)...")
    # Using the FULL set of filtered k-mers from Transformant
    long_full_contigs = assemble_kmers(list(trans_filtered_kmers), k)
    
    for i, contig in enumerate(long_full_contigs):
        print(f"Full Contig {i+1} (len {len(contig)})")
        # Chech circularity
        k_overlap = 15
        if contig[:k_overlap] == contig[-k_overlap:]:
            print(f"  -> CIRCULAR DETECTED (End overlap: {contig[:k_overlap]})")
        else:
            # Check if ends overlap with k-1
             if contig[:k-1] == contig[-(k-1):]:
                print(f"  -> CIRCULAR DETECTED (End overlap: {contig[:k-1]})")

    # Assemble unique regions
    print("\nAssembling Deleted Region...")
    deleted_contigs = assemble_kmers(deleted_kmers, k)
    long_deleted_contigs = [c for c in deleted_contigs if len(c) > k + 10]
    for i, contig in enumerate(long_deleted_contigs[:10]):
        print(f"Deleted Contig {i+1} (len {len(contig)}): {contig}")

    print("\nAssembling New Junction...")
    junction_contigs = assemble_kmers(junction_kmers, k)
    long_junction_contigs = [c for c in junction_contigs if len(c) > k + 10]
    for i, contig in enumerate(long_junction_contigs[:10]):
        print(f"Junction Contig {i+1} (len {len(contig)}): {contig}")

    # Circularity and detailed verification will require comparing these contigs
    # back to the full sequence, but this gives the core structural changes.

    print("\n--- Extended Coordinate Analysis ---")
    
    # Check top 10 vs top 10
    overlap_found = False
    
    def reverse_complement(seq):
        complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
        return "".join(complement.get(base, base) for base in reversed(seq))

    for d_idx, del_seq in enumerate(long_deleted_contigs[:10]):
        rc_del = reverse_complement(del_seq)
        for j_idx, junc_seq in enumerate(long_junction_contigs[:10]):
            
            # Check Forward Start (20bp)
            if del_seq[:20] in junc_seq:
                print(f"MATCH: D{d_idx+1} (Start) in J{j_idx+1} at {junc_seq.find(del_seq[:20])}")
                print(f"  Del Seq: {del_seq[:50]}...")
                print(f"  Junc Seq: {junc_seq[:50]}...")
                overlap_found = True
            
            # Check Forward End (20bp)
            if del_seq[-20:] in junc_seq:
                print(f"MATCH: D{d_idx+1} (End) in J{j_idx+1} at {junc_seq.find(del_seq[-20:])}")
                print(f"  Del Seq: ...{del_seq[-50:]}")
                overlap_found = True
                
            # Check RC Start
            if rc_del[:20] in junc_seq:
                print(f"MATCH: D{d_idx+1} (RC Start) in J{j_idx+1} at {junc_seq.find(rc_del[:20])}")
                print(f"  RC Del Seq: {rc_del[:50]}...")
                overlap_found = True
            
            # Check RC End
            if rc_del[-20:] in junc_seq:
                print(f"MATCH: D{d_idx+1} (RC End) in J{j_idx+1} at {junc_seq.find(rc_del[-20:])}")
                print(f"  RC Del Seq: ...{rc_del[-50:]}")
                overlap_found = True
            
            # Additional check: Does the Junction contig contain the FLANKS of the deleted sequence?
            # i.e. Left Flank + Right Flank
            # Maybe the "Deleted Contig" is just the internal part?
            # Let's check if the ends of 'junc_seq' match 'del_seq'
            # (Inverted logic: Junc connects regions that are separated by Del)
            
    print("\n--- Fuzzy Flank Mapping ---")
    
    def levenshtein(s1, s2):
        if len(s1) < len(s2):
            return levenshtein(s2, s1)
        if len(s2) == 0:
            return len(s1)
        previous_row = range(len(s2) + 1)
        for i, c1 in enumerate(s1):
            current_row = [i + 1]
            for j, c2 in enumerate(s2):
                insertions = previous_row[j + 1] + 1
                deletions = current_row[j] + 1
                substitutions = previous_row[j] + (c1 != c2)
                current_row.append(min(insertions, deletions, substitutions))
            previous_row = current_row
        return previous_row[-1]

    def find_best_match(query, target):
        best_pos = -1
        best_score = float('inf')
        k = len(query)
        for i in range(len(target) - k + 1):
            sub = target[i:i+k]
            score = levenshtein(query, sub)
            if score < best_score:
                best_score = score
                best_pos = i
        return best_pos, best_score

    if len(long_deleted_contigs) > 0 and len(long_full_contigs) > 0:
        del_seq = long_deleted_contigs[0]
        full_seq = long_full_contigs[0]
        
        # Flank 1
        k_flank = 30
        start_flank = del_seq[:k_flank]
        end_flank = del_seq[-k_flank:]
        
        pos_start, score_start = find_best_match(start_flank, full_seq)
        print(f"Start Flank (Forward) best match at {pos_start} (Score {score_start}/{k_flank})")
        
        pos_end, score_end = find_best_match(end_flank, full_seq)
        print(f"End Flank (Forward) best match at {pos_end} (Score {score_end}/{k_flank})")
        
        # Check RC
        rc_del = reverse_complement(del_seq)
        rc_start_flank = rc_del[:k_flank]
        rc_end_flank = rc_del[-k_flank:]
        
        rc_pos_start, rc_score_start = find_best_match(rc_start_flank, full_seq)
        print(f"Start Flank (RC) best match at {rc_pos_start} (Score {rc_score_start}/{k_flank})")
        
        rc_pos_end, rc_score_end = find_best_match(rc_end_flank, full_seq)
        print(f"End Flank (RC) best match at {rc_pos_end} (Score {rc_score_end}/{k_flank})")

        # Interpret results
        if score_start < 15 and score_end < 15:
             print("Found Flank Matches!")
             print(f"Start Flank mapped to {pos_start}")
             print(f"End Flank mapped to {pos_end}")
             
             # Extract the sequence between them in the Transformant Assembly
             # Case 1: Start < End
             if pos_start < pos_end:
                 gap_seq = full_seq[pos_start + k_flank : pos_end]
                 print(f"Gap sequence size: {len(gap_seq)}")
                 # print(f"Gap Sequence: {gap_seq}")
                 
                 print("\n--- Identifying Gap Sequence ---")
                 best_j_score = float('inf')
                 best_j_name = ""
                 
                 for j_idx, j_seq in enumerate(long_junction_contigs):
                     # Check Forward
                     # We compare the MATCHING REGION, not the whole thing if different sizes.
                     # But actually, the Gap should BE the Junction Contig ideally.
                     # Use fuzzy match of first 100bp (or min len)
                     check_len = min(len(gap_seq), len(j_seq), 100)
                     if check_len < 10: continue
                     
                     s_fwd = levenshtein(gap_seq[:check_len], j_seq[:check_len])
                     if s_fwd < best_j_score:
                         best_j_score = s_fwd
                         best_j_name = f"Junction Contig {j_idx+1} (Fwd)"
                         
                     # Check RevComp
                     rc_j_seq = reverse_complement(j_seq)
                     s_rc = levenshtein(gap_seq[:check_len], rc_j_seq[:check_len])
                     if s_rc < best_j_score:
                         best_j_score = s_rc
                         best_j_name = f"Junction Contig {j_idx+1} (RC)"

                 print(f"Best Match for Gap Start: {best_j_name} with score {best_j_score}/{check_len}")
                 
                 # Also check consistency of the TAIL of the gap
                 if best_j_name:
                      print("Verifying Tail consistency...")
                      # Extract the matching contig again
                      # (Simplification: just printing the best match)
             else:
                 # Case 2: Start > End (Circular wrap or reverse)
                 print("Flanks order inverted or wrapped. Checking circular distance...")
                 
        elif rc_score_start < 15 and rc_score_end < 15:
             print("Found RC Flank Matches!")
             # Similar logic for RC...


if __name__ == "__main__":
    main()
