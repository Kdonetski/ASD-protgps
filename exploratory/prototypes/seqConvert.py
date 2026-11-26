import biotite.sequence
from biotite.sequence import NucleotideSequence

#dna_seq = NucleotideSequence("AATGATGCTATAGAT") 
dna_seq1 = NucleotideSequence("ATGCGTACG")
dna_seq2 = NucleotideSequence("AATGGCATAC")
dna_seq3 = NucleotideSequence("ACGATGTCGCATAC")
dna_seq4 = NucleotideSequence("ATGTCATGGCATAC")
dna_seq5 = NucleotideSequence("A" * 5401)
dna_seq6 = NucleotideSequence("ATGGCCAACTGCCATATGACACAAGCTTGATAAA")

#doesnt take Us 

#check that amino acids are right
#check that stop codon actually stops it !!! 

#check that labels match biotite labels

seq = [dna_seq1, dna_seq2, dna_seq3, dna_seq4, dna_seq5, dna_seq6]
seq_threshold = 5400

for i, s in enumerate(seq):
    print("\n Analyzing sequence", i+1)
    if len(s) < seq_threshold:
        if (len(s) % 3) == 0:
            prot_seq = s.translate(complete=True)
            print(prot_seq)
            # will translate everything, not truncating stop codons
        else:
            prot_seqs, pos = s.translate(complete=False)
            #scans for a start codon 
            for j, t in enumerate(prot_seqs):
                print(f"Sequence: {t}, Start Position: {pos[j]}")

        # for seq in prot_seqs:
        #         print(seq + " " + pos[seq])
    else:
        print("Sequence too long. Please make sure it's less than 5400 bp")


