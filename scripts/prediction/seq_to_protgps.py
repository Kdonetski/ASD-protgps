import biotite.sequence
from biotite.sequence import NucleotideSequence
import sys
import os
import argparse
PROTGPS_PARENT_DIR = "/path/to/protgps"  # Set to the existing upstream ProtGPS repository.
sys.path.insert(0, PROTGPS_PARENT_DIR)
from argparse import Namespace
import pickle
from tqdm import tqdm
import pandas as pd
import torch 
from protgps.utils.loading import get_object
from protgps.utils.registry import get_object
import numpy as np

pickle_path = '/path/to/private/variant_to_participant.pkl' 
diagnosis_path = '/path/to/private/participant_metadata.tsv'

# The model repository is configured before the ProtGPS imports above.
device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
seq_threshold = 5400

COMPARTMENT_CLASSES = [
    "nuclear_speckle",
    "p-body",
    "pml-bdoy",
    "post_synaptic_density",
    "stress_granule",
    "chromosome",
    "nucleolus",
    "nuclear_pore_complex",
    "cajal_body",
    "rna_granule",
    "cell_junction",
    "transcriptional"
]

def load_model(snargs):
    """
    Loads classifier model from args file
    """
    modelpath = snargs.model_path
    model = get_object(snargs.lightning_name, "lightning")(snargs)
    model = model.load_from_checkpoint(
        checkpoint_path = modelpath,
        strict=not snargs.relax_checkpoint_matching,
        **{"args": snargs},
    )
    return model

@torch.no_grad()
def predict_condensates(model, sequences, batch_size=1, round=True):
    scores = []
    for i in tqdm(range(0, len(sequences), batch_size), ncols=100):
        batch = sequences[ i : (i + batch_size)]
        out = model.model({"x": batch})    
        s = torch.sigmoid(out['logit']).to("cpu")
        scores.append(s)
    scores = torch.vstack(scores)
    if round:
        scores = torch.round(scores, decimals=3)
    return scores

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
                # if first_prot_seq.endswith('*'):
                #     first_prot_seq = first_prot_seq.rstrip('*')
                
                indices_of_stop = np.where(first_prot_seq.symbols == '*')
                if len(indices_of_stop[0]) > 0:
                    stop_index_value = indices_of_stop[0][0]
                    first_prot_seq = first_prot_seq[:stop_index_value]

                #cleaned_prot_seq = first_prot_seq.remove_stops()
                #DOES THIS REMOVE STOPS INSIDE TOO?
                #printing truncating proteins to make sure the first of prot_seqs is the one that's long enough/correct to take

                ##print(f"Sequence: {cleaned_prot_seq}, Start Position: {first_pos}")
                
                all_sequences.append(str(first_prot_seq))

            else:
                print("Here's your problem!!") 
                pass  # Row-level diagnostic output disabled for privacy.
                # print(prot_seqs)  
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

def main():
    current_path = os.getcwd()
    file_path = os.path.join(current_path, 'dna_sequence_variants.csv')
    final_variants = pd.read_csv(file_path)
    mutated_sequences = final_variants['Mutated_seq'].tolist()
    reference_sequences = final_variants['Reference_seq'].tolist()
    
    print(len(final_variants))
    print(len(mutated_sequences))
    print(len(reference_sequences))

    aa_references, ref_big = amino_acidify(reference_sequences)
    aa_mutateds, mut_big = amino_acidify(mutated_sequences)

    print(len(aa_references))
    print(len(aa_mutateds))

    print("Amount too big for reference: ", ref_big)
    print("Amount too big for mutated: ", mut_big)
    
    final_condensates = final_variants

    final_condensates["Protein_reference"] = aa_references
    final_condensates["Protein_mutated"] = aa_mutateds

    args = Namespace(**pickle.load(open(os.path.join(PROTGPS_PARENT_DIR, 'checkpoints/protgps/checkpoints/protgps/32bf44b16a4e770a674896b81dfb3729.args'),'rb'))) # assumes args file has been extracted in checkpoints/protgps
    torch.serialization.add_safe_globals([argparse.Namespace])

    # /path/to/protgps/checkpoints/protgps/checkpoints/protgps
    # prepended checkpoints/protgps/

    args.model_path = os.path.join(PROTGPS_PARENT_DIR, 'checkpoints/protgps/checkpoints/protgps/32bf44b16a4e770a674896b81dfb3729epoch=26.ckpt') # assumes checkpoint has been extracted in checkpoints/protgps
    #args.pretrained_hub_dir = "/path/to/protgps/esm_models/esm2" # should point to folder with ESM2 facebookresearch_esm_main directory
    args.pretrained_hub_dir = os.path.join(PROTGPS_PARENT_DIR, 'esm_models', 'esm2')
    model = load_model(args)
    model.eval()
    model = model.to(device)

    ref_scores = predict_condensates(model, aa_references, batch_size=1)
    mut_scores = predict_condensates(model, aa_mutateds, batch_size=1)

    ref_data = {"sequences": aa_references} #dict
    mut_data = {"sequences": aa_mutateds}

    for j,condensate in enumerate(COMPARTMENT_CLASSES):
        ref_data[f"{condensate.upper()}_Reference_Score"] = ref_scores[:, j].tolist()
        final_condensates[f"{condensate.upper()}_Reference_Score"] = ref_scores[:, j].tolist()
        mut_data[f"{condensate.upper()}_Mutated_Score"] = mut_scores[:, j].tolist()
        final_condensates[f"{condensate.upper()}_Mutated_Score"] = mut_scores[:, j].tolist()


    final_condensates.to_csv('condensates_final.csv', index=False)

    # pd.set_option('display.max_columns', None)  
    # pd.set_option('display.max_rows', None)
    # pd.set_option('display.width', None)
    # pd.set_option('display.max_colwidth', None)

    spid_dict = {}
    with open(pickle_path, 'rb') as pickle_file:
        spid_dict = pickle.load(pickle_file)

    diagnosis = pd.read_csv(diagnosis_path, sep='\t')    
    final_condensates_WTIH_SPID = final_condensates

    anchor_col = final_condensates_WTIH_SPID.columns.get_loc('Uploaded_variation')
    final_condensates_WTIH_SPID.insert(loc=anchor_col + 1, column='spid', value=0)
    final_condensates_WTIH_SPID.insert(loc=anchor_col + 2, column='asd', value=0)

    final_condensates_WTIH_SPID['spid'] = final_condensates['Uploaded_variation'].map(spid_dict)

    spid_to_is_affected = diagnosis.set_index('spid')['asd']
    final_condensates_WTIH_SPID['asd'] = final_condensates_WTIH_SPID['spid'].map(spid_to_is_affected)

    final_condensates_WTIH_SPID.to_csv('condensates_final_WITH_SPID.csv', index=False)
        
    # mut_data = {"sequences": aa_mutateds}
    # for j,condensate in enumerate(COMPARTMENT_CLASSES):
    #     mut_data[f"{condensate.upper()}_Score"] = mut_scores[:, j].tolist()

if __name__ == "__main__":
    main()
