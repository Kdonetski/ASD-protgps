import pickle
import pandas as pd
import os
pickle_path = '/path/to/private/variant_to_participant.pkl' 
diagnosis_path = '/path/to/private/participant_metadata.tsv'

current_path = os.getcwd()
file_path = os.path.join(current_path, 'condensates_final.csv')

final_condensates = pd.read_csv(file_path) #, nrows=num_rows_to_read)

spid_dict = {}
with open(pickle_path, 'rb') as pickle_file:
    spid_dict = pickle.load(pickle_file)

# with open(open, 'rb') as diagnose_file:
#     diagnosis = pickle.load(diagnose_file)
diagnosis = pd.read_csv(diagnosis_path, sep='\t')
                
final_condensates_WTIH_SPID = final_condensates

anchor_col = final_condensates_WTIH_SPID.columns.get_loc('Uploaded_variation')
final_condensates_WTIH_SPID.insert(loc=anchor_col + 1, column='spid', value=0)
final_condensates_WTIH_SPID.insert(loc=anchor_col + 2, column='asd', value=0)

final_condensates_WTIH_SPID['spid'] = final_condensates['Uploaded_variation'].map(spid_dict)

spid_to_is_affected = diagnosis.set_index('spid')['asd']
# print(spid_to_is_affected)
final_condensates_WTIH_SPID['asd'] = final_condensates_WTIH_SPID['spid'].map(spid_to_is_affected)
# print(final_condensates_WTIH_SPID['asd'])

final_condensates_WTIH_SPID.to_csv('condensates_final_WITH_SPID.csv', index=False)

