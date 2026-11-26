# %% Notebook cell 1
import os
import pandas as pd
import seaborn as sns
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import matplotlib.cm as cm
from scipy import stats
from statsmodels.stats.multitest import multipletests
from scipy.stats import wasserstein_distance

import ot
import biotite.sequence
from biotite.sequence import NucleotideSequence
import sys
import argparse
#sys.path.append(PROTGPS_PARENT_DIR) # append the path of protgps
from argparse import Namespace
import pickle
from tqdm import tqdm
import torch 
from protgps.utils.loading import get_object
from protgps.utils.registry import get_object

# %% Notebook cell 2
pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', 50)

seq_threshold = 5400

# %% Notebook cell 3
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

VARIANT_TYPES = ['missense_variant', 'frameshift_variant', 'stop_gained',
       'inframe_deletion', 'splice_donor_variant', 'inframe_insertion',
       'start_lost', 'stop_lost', 'protein_altering_variant',
       'splice_acceptor_variant']

# %% Notebook cell 4
mutated_vars = pd.read_csv('/path/to/private/dna_sequence_variants_debug_0801.csv')

pipelined = pd.read_csv('/path/to/private/condensates_final_0801.csv')
pipelined_spid = pd.read_csv('/path/to/private/condensates_final_WITH_SPID_0801.csv')

og_df = pd.read_csv('/path/to/private/condensates_final_WITH_SPID_0721.csv') #, nrows=num_rows_to_read)

# %% Notebook cell 5
debug = pd.read_csv('/path/to/private/debug_0801.csv')

# %% Notebook cell 6
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 7
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 8
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 9
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 10
ref_cols = [col for col in pipelined_spid.columns if 'Reference_Score' in col]
mut_cols = [col for col in pipelined_spid.columns if 'Mutated_Score' in col]

wild_type_list = pipelined_spid[ref_cols].values.tolist()
mutant_list = pipelined_spid[mut_cols].values.tolist()

# %% Notebook cell 11
wasser_dists = []
for i, wt_list in enumerate(wild_type_list):
    # print(i)
    # print(mutant_list[i])    
    dist = wasserstein_compartment_shift(wt_list, mutant_list[i])
    wasser_dists.append(dist)

pipelined_spid["Wasserstein_distance"] = wasser_dists

# %% Notebook cell 12
top_wasser = pipelined_spid.sort_values(by='Wasserstein_distance', ascending=False)
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 13
unique_cons = pipelined_spid[pipelined_spid['Wasserstein_distance'] > 0.5]
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 14
# seq1 = pipelined_spid.iloc[y]["Reference_seq"]
# seq2 = pipelined_spid.iloc[y]["Mutated_seq"]
# seqs = [seq1, seq2]
aa_ref = amino_acidify(og_df["Reference_seq"])
aa_mut = amino_acidify(og_df["Mutated_seq"])

# %% Notebook cell 15
y = 107979

# %% Notebook cell 16


# %% Notebook cell 17
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 18
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 19
scores_debug = predict_condensates(model, (aa_ref[0][y], aa_mut[0][y]), batch_size=1)
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 20
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 21
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 22
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 23


# %% Notebook cell 24
ref_cols = [col for col in og_df.columns if 'Reference_Score' in col]
mut_cols = [col for col in og_df.columns if 'Mutated_Score' in col]

wild_type_list = og_df[ref_cols].values.tolist()
mutant_list = og_df[mut_cols].values.tolist()

wasser_dists = []
for i, wt_list in enumerate(wild_type_list):
    # print(i)
    # print(mutant_list[i])    
    dist = wasserstein_compartment_shift(wt_list, mutant_list[i])
    wasser_dists.append(dist)

og_df["Wasserstein_distance"] = wasser_dists

# %% Notebook cell 25
# top_wasser_og = og_df.sort_values(by='Wasserstein_distance', ascending=False)
pass  # Row-level diagnostic output disabled for privacy.

top_wasser_og = og_df[og_df['Wasserstein_distance'] > 0.5]
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 26
ALPHA = 0.05 
ttest_results = []


# col_name = f"{condensate.upper()}_Difference_In_Prediction"
col_name = "Wasserstein_distance"
    
# Filter the main DataFrame once for the current compartment for efficiency
#current_compartment_df = difference_NON_ABS.loc[difference_NON_ABS[col_name] == condensate].copy()

for variant_type in VARIANT_TYPES:
    # Extract 'True' group data (Patient)
    true_data = og_df.loc[
        (og_df['Consequence'] == variant_type) & 
        (og_df['asd'] == True),
        col_name
    ].dropna().values # Drop NaNs and convert to NumPy array

    # Extract 'False' group data (Control)
    false_data = og_df.loc[
        (og_df['Consequence'] == variant_type) & 
        (og_df['asd'] == False),
        col_name
    ].dropna().values

    t_statistic = np.nan
    p_value = np.nan
    interpretation = "N/A - Insufficient Data" # Default interpretation

    # Check conditions for performing a t-test
    # 1. Both groups must have at least 2 non-NaN observations
    # 2. Neither group should have zero variance (all values identical)
    if len(true_data) >= 2 and len(false_data) >= 2:
        if np.std(true_data) < 1e-9 or np.std(false_data) < 1e-9:
            # If either group has effectively zero variance
            if np.std(true_data) < 1e-9 and np.std(false_data) < 1e-9:
                interpretation = "N/A - Both groups have zero variance"
            elif np.std(true_data) < 1e-9:
                interpretation = "N/A - True group has zero variance"
            else: # np.std(false_data) < 1e-9
                interpretation = "N/A - False group has zero variance"
        else:
            try:
                # Perform independent t-test (Welch's t-test, assuming unequal variances)
                # equal_var=False is generally recommended unless equal variances are explicitly assumed.
                t_result = stats.ttest_ind(true_data, false_data, equal_var=False)
                t_statistic = t_result.statistic
                p_value = t_result.pvalue

                # Determine statistical significance
                if p_value < ALPHA:
                    interpretation = f"Significant (p < {ALPHA})"
                else:
                    interpretation = f"Not Significant (p >= {ALPHA})"
            except Exception as e:
                # Catch any unexpected errors during t-test calculation
                interpretation = f"Error during t-test: {e}"
    else:
        # Provide more specific reasons for insufficient data
        if len(true_data) < 2 and len(false_data) < 2:
            interpretation = "N/A - Both groups have < 2 data points"
        elif len(true_data) < 2:
            interpretation = "N/A - True group has < 2 data points"
        else: # len(false_data) < 2
            interpretation = "N/A - False group has < 2 data points"

    # Append results for the current pair to the list
    ttest_results.append({
        'Consequence': variant_type,
        'N_True': len(true_data),
        'N_False': len(false_data),
        'T_Statistic': t_statistic,
        'P_Value': p_value,
        'Interpretation': interpretation
    })

# Convert the list of results dictionaries into a Pandas DataFrame for easy viewing and analysis
ttest_df = pd.DataFrame(ttest_results)
ttest_df['fdr'] = multipletests(ttest_df['P_Value'], method='fdr_bh')[1]

# --- Display Results ---
# Print the full DataFrame (or remove .to_string() if it's very large and you prefer default Pandas display)
print(ttest_df.to_string())
print(ttest_df)
# print(ttest_df.loc[ttest_df['fdr'] < 0.05])

# %% Notebook cell 27
#correcting for NaN values

print("--- Original DataFrame (first 15 rows, showing some NaNs in 'p_value') ---")
print(ttest_df.head(15))
print(f"Total NaNs in original 'p_value' column: {ttest_df['P_Value'].isnull().sum()}")

mask_finite_p = ttest_df['P_Value'].notna()

finite_p_values = ttest_df.loc[mask_finite_p, 'P_Value']

if not finite_p_values.empty: # Ensure there are values to correct
    corrected_finite_p_values = multipletests(finite_p_values, method='fdr_bh')[1]
else:
    # If all input p-values were NaN, the result will be an empty array
    corrected_finite_p_values = np.array([])
    print("HUH")

ttest_df['fdr'] = np.nan

if len(corrected_finite_p_values) > 0: # Only assign if there are corrected values
    ttest_df.loc[mask_finite_p, 'fdr'] = corrected_finite_p_values


print("\n--- DataFrame after FDR correction  ---")
# pd.set_option('display.max_columns', 3)
pd.set_option('display.max_columns', None)
pd.set_option('display.max_colwidth', None)
print(ttest_df)

print(f"\nTotal NaNs in new 'fdr' column: {ttest_df['fdr'].isnull().sum()}")
# The number of NaNs in 'fdr' should ideally match the number of NaNs in 'p_value'

# %% Notebook cell 28


# %% Notebook cell 29


# %% Notebook cell 30


# %% Notebook cell 31


# %% Notebook cell 32
ref_scores = predict_condensates(model, aa_ref, batch_size=1)
mut_scores = predict_condensates(model, aa_mut, batch_size=1)

#seqs is first the reference and then the mutated
# mut_scores = predict_condensates(model, pipelined_spid.iloc[y]["Mutated_seq"], batch_size=1)

# %% Notebook cell 33
pass  # Row-level diagnostic output disabled for privacy.
# print(pipelined_spid.iloc[y]["Protein_reference"])

pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 34
pass  # Row-level diagnostic output disabled for privacy.
# print(pipelined_spid.iloc[y]["Protein_mutated"])

pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 35
def wasserstein_compartment_shift(p_wt, p_mut, num_compartments=12):
    total_wt = sum(p_wt)
    total_mut = sum(p_mut)

    if total_wt == 0 or total_mut == 0:
        return float('nan')

    # Normalize
    p_wt_norm = [x / total_wt for x in p_wt]
    p_mut_norm = [x / total_mut for x in p_mut]

    # Cost matrix
    C = np.ones((num_compartments, num_compartments)) - np.eye(num_compartments)

    return ot.emd2(p_wt_norm, p_mut_norm, C)

# %% Notebook cell 36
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

# %% Notebook cell 37
PROTGPS_PARENT_DIR = "/path/to/protgps" #CHANGE TO DIR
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


device = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")

args = Namespace(**pickle.load(open(os.path.join(PROTGPS_PARENT_DIR, 'checkpoints/protgps/checkpoints/protgps/32bf44b16a4e770a674896b81dfb3729.args'),'rb'))) # assumes args file has been extracted in checkpoints/protgps
torch.serialization.add_safe_globals([argparse.Namespace])

# /path/to/protgps/checkpoints/protgps/checkpoints/protgps
# prepended checkpoints/protgps/

args.model_path = os.path.join(PROTGPS_PARENT_DIR, 'checkpoints/protgps/checkpoints/protgps/32bf44b16a4e770a674896b81dfb3729epoch=26.ckpt') # assumes checkpoint has been extracted in checkpoints/protgps
#args.pretrained_hub_dir = "/path/to/protgps/esm_models/esm2" # should point to folder with ESM2 facebookresearch_esm_main directory
args.pretrained_hub_dir = "/path/to/protgps/esm_models/esm2" 
#it's making esm_models/esm2 folders i think?
model = load_model(args)
model.eval()
model = model.to(device)

# %% Notebook cell 38


# %% Notebook cell 39


# %% Notebook cell 40


# %% Notebook cell 41


