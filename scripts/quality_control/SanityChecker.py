import pandas as pd
import os 
import difflib

pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', 60)

current_path = os.getcwd()
condensates_path = os.path.join(current_path, 'amino_acid_variants_0718.csv')
WITH_SPID_path = os.path.join(current_path, 'amino_acid_variants_0718.csv') #CHANGE THIS FOR WITH SPID

# This unused diagnostic table is not required for the checks below.

variants_path = os.path.join(current_path, 'amino_acid_variants.csv')
final_variants = pd.read_csv(variants_path) #, nrows=num_rows_to_read)

# print(final_condensates[final_condensates['Consequence'] == 'stop_gained'])

# reference = final_condensates[final_condensates['Consequence'] == 'stop_gained']['Reference_seq']
# mutated = final_condensates[final_condensates['Consequence'] == 'stop_gained']['Mutated_seq']

# reference_AA = final_condensates[final_condensates['Consequence'] == 'stop_gained']['Amino_Acid_Reference']
# mutated_AA = final_condensates[final_condensates['Consequence'] == 'stop_gained']['Amino_Acid_Mutated']

pass  # Row-level diagnostic output disabled for privacy.

print(len(final_variants[final_variants["Mutated_Expected_AA"] == False]))
print("------------------------------------")
#final_variants['Reference_Expected_AA'] = ((final_variants['Reference_seq'].str.len() / 3) == final_variants['Amino_Acid_Reference'].str.len())

print(len(~final_variants['Reference_Expected_AA']))

boolean_cols_to_check = ['Reference_MultipleOf3', 'Reference_Expected_AA', 'Mutated_Expected_AA', 'Validation']
boolean_subset_df = final_variants[boolean_cols_to_check]
inverted_subset = ~boolean_subset_df
any_false_in_row = inverted_subset.any(axis=1)
rows_with_any_false_method2 = final_variants[any_false_in_row]
pass  # Row-level diagnostic output disabled for privacy.

rows_with_any_false_method2.to_csv('TEST_721.csv', index=False)



# for r, row in enumerate(reference[0:10]):
    # print(final_condensates[final_condensates['Consequence'] == 'stop_gained']['Uploaded_variation'].iloc[r])
    # print(final_condensates[final_condensates['Consequence'] == 'stop_gained'].iloc[r])

    # print("Sequence: ", r)
    # print(len(row))
    # print(len(mutated.iloc[r]))

    # #marked_row = row[0:len(after_length.iloc[0])] + " > " + row[len(after_length.iloc[0]):]
    # #print(marked_row)
    # #print(len(marked_row))

    # chunk_size = 3
    # print(",".join(row[i : i + chunk_size] for i in range(0, len(row), chunk_size)))
    # mutated_row = mutated.iloc[r]
    # print(",".join(mutated_row[i : i + chunk_size] for i in range(0, len(mutated_row), chunk_size)))

    # print(len(reference_AA.iloc[r]))
    # print(len(mutated_AA.iloc[r]))

    # print(reference_AA.iloc[r])
    # print(mutated_AA.iloc[r])

    # seq1_str = row
    # seq2_str = mutated.iloc[r]
    # matcher_str = difflib.SequenceMatcher(None, seq1_str, seq2_str)

    # for tag, i1, i2, j1, j2 in matcher_str.get_opcodes():
    #     # tag: 'equal', 'replace', 'delete', 'insert'
    #     # i1, i2: indices in seq1 (slice is seq1[i1:i2])
    #     # j1, j2: indices in seq2 (slice is seq2[j1:j2])
    #     print(f'{tag:7s} | seq1[{i1}:{i2}] = "{seq1_str[i1:i2]:<8s}" | seq2[{j1}:{j2}] = "{seq2_str[j1:j2]:<8s}"')
    #     shift = i2-j2
    #     # if shift != 0 :
    #     #     print(abs(shift))
    #     #     if shift > 0:
    #     #         print(seq1_str[0:i1] + ">" + seq1_str[i1 + shift:])
    #     #     if shift < 0:
    #     #         print(seq2_str[j1 + shift:])

    # print("______________________________--")

#loop through single point mutations -- ensure both 


#print(final_condensates[final_condensates['Consequence'] == 'stop_lost'])



