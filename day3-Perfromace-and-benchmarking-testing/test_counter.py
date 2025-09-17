from collections import Counter

def find_common_kmers_counter(dna, k, threshold):
   
    all_kmers = []
    for start in range(len(dna)):
        kmer = dna[start:start+k]
        all_kmers.append(kmer)
    
    kmer_counter = Counter(all_kmers)
    
    result = []
    for kmer, count in kmer_counter.most_common():
        if count >= threshold:
            result.append(kmer)
        else:
            break
    return result
 
def test_3mers(): 
    assert find_common_kmers_counter('atgaatgcaaatga', 3, 3) == ['atg']

def test_low_threshold(): 
    assert find_common_kmers_counter('atgaatgc', 3, 2) == ['atg']

def test_single_bases(): 
    assert find_common_kmers_counter('aatttggggcccc', 1, 2) == ['a', 't', 'g', 'c']

def test_whole_sequence(): 
    assert find_common_kmers_counter('tagctagtcg', 10, 1) == ['tagctagtcg']

def test_long_sequence(): 
    assert find_common_kmers_counter('ctagctgctcgtgactgtcagtgtacg', 2, 4) == ['ct', 'tg', 'gt']

def test_long_sequence_4mers(): 
    assert find_common_kmers_counter('cccaaaacccaaaacccaaaacccaaaa',4, 4) == ['ccca', 'ccaa', 'caaa', 'aaaa']

def test_zero_length_kmer(): 
    assert find_common_kmers_counter('tagctagtcg', 0, 2) == []

def test_negative_length_kmer(): 
    assert find_common_kmers_counter('tagctagtcg', -3, 2) == []

