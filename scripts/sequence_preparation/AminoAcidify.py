import biotite.sequence
from biotite.sequence import NucleotideSequence
import os
import pandas as pd
import numpy as np

seq_threshold = 5400


def amino_acidify(sequences):
    all_sequences = []
    amount_out_of_bounds = 0

    #print(len(sequences))

    for i, seq in enumerate(sequences):
        #print("\n Analyzing sequence", i+1)
        seq = NucleotideSequence(seq)
        if len(seq) < seq_threshold:
            # if (len(seq) % 3) == 0:
            #     prot_seq = seq.translate(complete=True)
            #     print(prot_seq)
            #     # will translate everything, not truncating stop codons
            # else:
            #print(seq)
            prot_seqs, pos = seq.translate(complete=False)
            ##print("amount of possible start positions: ", len(prot_seqs))
            # for j, t in enumerate(prot_seqs):
            #     print(f"Sequence: {t}, Start Position: {pos[j]}")
            
            #scans for a start codon 

            if prot_seqs: # Check if the list of protein sequences is not empty
                first_prot_seq = prot_seqs[0] # Get the very first protein sequence
                first_pos = pos[0]           # Get its corresponding start position
                
                #first_prot_seq_str = str(first_prot_seq)
                indices_of_stop = np.where(first_prot_seq.symbols == '*')
                if len(indices_of_stop[0]) > 0:
                    stop_index_value = indices_of_stop[0][0]
                    first_prot_seq = first_prot_seq[:stop_index_value]

            
                # if stop_index != -1:
                #     first_prot_seq = first_prot_seq[:stop_index]
                
                # if first_prot_seq.endswith('*'):
                #     first_prot_seq = first_prot_seq.rstrip('*')
                
                #cleaned_prot_seq = first_prot_seq.remove_stops()
                #DOES THIS REMOVE STOPS INSIDE TOO?
                #printing truncating proteins to make sure the first of prot_seqs is the one that's long enough/correct to take

                ##print(f"Sequence: {cleaned_prot_seq}, Start Position: {first_pos}")
                
                all_sequences.append(str(first_prot_seq))

            else:
                print("Here's your problem!!") 
                # print(prot_seqs)  
                pass  # Row-level diagnostic output disabled for privacy.
                pass  # Row-level diagnostic output disabled for privacy.
                all_sequences.append("M")

            # else:
            #     print("No protein sequence could be translated for this RNA/DNA sequence. 🧬")
            
            # # for seq in prot_seqs:
            # #         print(seq + " " + pos[seq])
        else:
            ##print("Sequence too long. Please make sure it's less than 5400 bp")
            amount_out_of_bounds += 1
            all_sequences.append("M")

    #print(len(all_sequences))

    return all_sequences, amount_out_of_bounds

def parse_variation(full_variation):
    parts = full_variation.split('_')
    if len(parts) == 4:
        chromo, _pos, old_nucs, new_nucs = parts
        # if '-' in _pos:
        #     mutation_pos_str = _pos.split('-')[0]
        #     print(_pos)
        #     quit()
    return _pos, old_nucs, new_nucs

def main():
    pd.set_option('display.max_columns', None)
    pd.set_option('display.max_rows', 60)
    # pd.set_option('display.width', None)
    # pd.set_option('display.max_colwidth', None)

    current_path = os.getcwd()
    file_path = os.path.join(current_path, 'dna_sequence_variants.csv')
    variants = pd.read_csv(file_path) #, nrows=num_rows_to_read)
    reference_sequences = variants['Reference_seq'].tolist()
    mutated_sequences = variants['Mutated_seq'].tolist()
        
    aa_references, ref_big = amino_acidify(reference_sequences)
    aa_mutateds, mut_big = amino_acidify(mutated_sequences)

    print("Amount too big for reference: ", ref_big)
    print("Amount too big for mutated: ", mut_big)

    final_variants = variants


    parsed_data_series = final_variants['Uploaded_variation'].apply(parse_variation)
    parsed_df = pd.DataFrame(
        parsed_data_series.tolist(),
        columns=['_pos', 'old_nucs', 'new_nucs'],
        index=final_variants.index # IMPORTANT: Align indices
    )

    
    #INCLUDE WHERE EMPTY OR JUST ATG CODON ---- the exceptions 

    
    anchor_col = variants.columns.get_loc('Reference_seq')
    final_variants.insert(loc=anchor_col + 1, column='Amino_Acid_Reference', value=0)
    final_variants.insert(loc=anchor_col + 2, column='Amino_Acid_Mutated', value=0)

    final_variants['Amino_Acid_Reference'] = aa_references
    final_variants['Amino_Acid_Mutated'] = aa_mutateds

    final_variants['Reference_MultipleOf3'] = ((final_variants['Reference_seq'].str.len() % 3) == 0)
    final_variants['Reference_Expected_AA'] = ((final_variants['Reference_seq'].str.len() / 3) == final_variants['Amino_Acid_Reference'].str.len())
    final_variants['Mutated_Expected_AA'] = ((final_variants['Mutated_seq'].str.len() // 3) == final_variants['Amino_Acid_Mutated'].str.len())
    
    test1 = final_variants['Mutated_seq'].str.len()
    test2 = final_variants['Amino_Acid_Mutated'].str.len()

    pass  # Row-level diagnostic output disabled for privacy.

    # for i, c in enumerate(test1[-10:]):
    #     print(test1[i])
    #     print(test2[i])

    for i, row in final_variants[-10:].iterrows():
        pass  # Row-level diagnostic output disabled for privacy.
        pass  # Row-level diagnostic output disabled for privacy.

        pass  # Row-level diagnostic output disabled for privacy.
        pass  # Row-level diagnostic output disabled for privacy.

        pass  # Row-level diagnostic output disabled for privacy.
        pass  # Row-level diagnostic output disabled for privacy.
        pass  # Row-level diagnostic output disabled for privacy.
        pass  # Row-level diagnostic output disabled for privacy.



    parsed_df['Expected_length_change'] = final_variants['Reference_seq'].str.len() + parsed_df['new_nucs'].str.len() - parsed_df['old_nucs'].str.len()
    final_variants['Validation'] = (parsed_df['Expected_length_change'] == final_variants['Mutated_seq'].str.len())

    final_variants.to_csv('amino_acid_variants.csv', index=False)

    draft = final_variants[-10:]
    draft.to_csv('draft_0721.csv', index=False)

    pass  # Row-level diagnostic output disabled for privacy.

    
if __name__ == "__main__":
    main()
