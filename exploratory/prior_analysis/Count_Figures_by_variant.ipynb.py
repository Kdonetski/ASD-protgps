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

# %% Notebook cell 2
pd.set_option('display.max_columns', None)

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

condensates = ['NUCLEAR_SPECKLE_Difference_In_Prediction',
 'P-BODY_Difference_In_Prediction',
 'PML-BDOY_Difference_In_Prediction',
 'POST_SYNAPTIC_DENSITY_Difference_In_Prediction',
 'STRESS_GRANULE_Difference_In_Prediction',
 'CHROMOSOME_Difference_In_Prediction',
 'NUCLEOLUS_Difference_In_Prediction',
 'NUCLEAR_PORE_COMPLEX_Difference_In_Prediction',
 'CAJAL_BODY_Difference_In_Prediction',
 'RNA_GRANULE_Difference_In_Prediction',
 'CELL_JUNCTION_Difference_In_Prediction',
 'TRANSCRIPTIONAL_Difference_In_Prediction']

# %% Notebook cell 4
column_compartments = []

for compartment in COMPARTMENT_CLASSES:
    new_compartment_value = f"{compartment.upper()}_Difference_In_Prediction"
    column_compartments.append(new_compartment_value)

# %% Notebook cell 5
condensate_predictions_filepath = '/path/to/private/condensates_final_WITH_SPID_0721.csv'
final_condensates = pd.read_csv(condensate_predictions_filepath)

# %% Notebook cell 6
absolute_difference = final_condensates

#iterate through column scores and calculate differences between corresponding ref and mut
for j,condensate in enumerate(COMPARTMENT_CLASSES):
    ref_col = final_condensates[f"{condensate.upper()}_Reference_Score"]
    mut_col = final_condensates[f"{condensate.upper()}_Mutated_Score"]
    absolute_difference[f"{condensate.upper()}_Difference_In_Prediction"] = abs(mut_col - ref_col)

#filtering columns that will be used to find maximum difference in probability
keyword = "_Difference_In_Prediction"
matching_columns = [col for col in absolute_difference.columns if keyword in col]

extracted_difference = absolute_difference[matching_columns]
absolute_difference['max_localization_difference'] = extracted_difference.max(axis=1)
absolute_difference['avg_localization_difference'] = extracted_difference.mean(axis=1)
absolute_difference['max_condensate_name'] = absolute_difference[condensates].idxmax(axis=1)

# print(absolute_difference)

# %% Notebook cell 7
non_absolute_difference = final_condensates

#iterate through column scores and calculate non absolute differences between corresponding ref and mut
for j,condensate in enumerate(COMPARTMENT_CLASSES):
    ref_col = final_condensates[f"{condensate.upper()}_Reference_Score"]
    mut_col = final_condensates[f"{condensate.upper()}_Mutated_Score"]
    non_absolute_difference[f"{condensate.upper()}_Difference_In_Prediction"] = mut_col - ref_col

#filtering columns that will be used to find maximum difference in probability
keyword = "_Difference_In_Prediction"
matching_columns = [col for col in non_absolute_difference.columns if keyword in col]

non_absolute_extracted_difference = non_absolute_difference[matching_columns]
non_absolute_difference['max_localization_difference'] = non_absolute_extracted_difference.max(axis=1)
non_absolute_difference['avg_localization_difference'] = non_absolute_extracted_difference.mean(axis=1)
non_absolute_difference['max_condensate_name'] = non_absolute_difference[condensates].idxmax(axis=1)

# %% Notebook cell 8
high_impact_all = absolute_difference[absolute_difference['max_localization_difference'] > 0.5]

# %% Notebook cell 9
FILTERED_VARIANT_TYPES = ['missense_variant', 'frameshift_variant', 'stop_gained',
       'inframe_deletion', 'inframe_insertion', 'start_lost']
        #'splice_donor_variant', 'stop_lost', 'protein_altering_variant', 'splice_acceptor_variant']

for consequence in FILTERED_VARIANT_TYPES:
    variant_df = high_impact_all[high_impact_all["Consequence"] == consequence]
    total_var_df = absolute_difference[absolute_difference["Consequence"] == consequence]
    value_counts = variant_df.groupby('asd')['max_condensate_name'].value_counts()
    normalized_true_filt = value_counts[True] / len(variant_df[variant_df['asd'] == True]) 
    normalized_false_filt = value_counts[False] / len(variant_df[variant_df['asd'] == False]) 
    normalized_true_tot = value_counts[True] / len(total_var_df[total_var_df['asd'] == True])
    normalized_false_tot = value_counts[False] / len(total_var_df[total_var_df['asd'] == False])
    
    cond_hue_values = []
    cond_hue_tot = []
    filt_false_dict = normalized_false_filt.to_dict()
    filt_true_dict = normalized_true_filt.to_dict()
    tot_false_dict = normalized_false_tot.to_dict()
    tot_true_dict = normalized_true_tot.to_dict()
    
    for condensate in condensates:
        clean_condensate = condensate.replace("_Difference_In_Prediction", "")

        cond_hue_values.append({'condensate': clean_condensate, 'patient_type': 'False', 'value': filt_false_dict.get(condensate)})
        cond_hue_values.append({'condensate': clean_condensate, 'patient_type': 'True', 'value': filt_true_dict.get(condensate)})
        cond_hue_tot.append({'condensate': clean_condensate, 'patient_type': 'False', 'value': tot_false_dict.get(condensate)})
        cond_hue_tot.append({'condensate': clean_condensate, 'patient_type': 'True', 'value': tot_true_dict.get(condensate)})
    
    cond_hue_df = pd.DataFrame(cond_hue_values)
    cond_hue_tot_df = pd.DataFrame(cond_hue_tot)

    patient_type_labels = {
        'False': 'Sibling',
        'True': 'Proband'
    }
    cond_hue_df['patient_type'] = cond_hue_df['patient_type'].map(patient_type_labels)
    cond_hue_tot_df['patient_type'] = cond_hue_tot_df['patient_type'].map(patient_type_labels)
    
    print(f'{consequence} total is ' ,len(total_var_df))
    print("true: ", len(total_var_df[total_var_df['asd'] == True]), "false: ", len(total_var_df[total_var_df['asd'] == False]))
    print(f'{consequence} filtered amount is ' ,len(variant_df))
    print("true: ", len(variant_df[variant_df['asd'] == True]), "false: ", len(variant_df[variant_df['asd'] == False]))


    replacements = {
        'NUCLEAR_PORE_COMPLEX': 'NPC',
        'POST_SYNAPTIC_DENSITY': 'PSD'
    }
    
    cond_hue_df['condensate'] = cond_hue_df['condensate'].replace(replacements)
    cond_hue_tot_df['condensate'] = cond_hue_tot_df['condensate'].replace(replacements)

    custom_palette = ['#4472C4', '#E15759']
    
    plt.figure(figsize=(10, 6))
    sns.barplot(data=cond_hue_df, x='condensate', y='value', hue='patient_type', palette = custom_palette)
    #plt.xticks(rotation=75)
    plt.title(f'Distribution of Differences for {consequence} (Normalized by Subset Count)', fontsize = 15)
    plt.ylabel('Ratio of Variants with Max Difference in This Condensate', fontsize = 13)
    plt.xlabel('Condensate Type', fontsize = 13)
    plt.tick_params(axis='x', labelsize=12, rotation=75)
    plt.tick_params(axis='y', labelsize=12)
    plt.legend(title='Patient Type')
    plt.show()
    
    plt.figure(figsize=(10, 6))
    sns.barplot(data=cond_hue_tot_df, x='condensate', y='value', hue='patient_type', palette = custom_palette)
    #plt.xticks(rotation=75)
    plt.title(f'Distribution of Differences for {consequence} (Normalized by Total Count)', fontsize = 15)
    #plt.ylabel('Normalized Number of Variants with This MaxCondensate Having the Maximum Difference')
    plt.ylabel('Ratio of Variants with Max Difference in This Condensate', fontsize = 13, va = 'center')
    plt.xlabel('Condensate Type', fontsize = 13)
    plt.tick_params(axis='x', labelsize=12, rotation=75)
    plt.tick_params(axis='y', labelsize=12)
    plt.legend(title='Patient Type')
    plt.show()

# %% Notebook cell 10
#data tables for presentation 
droped_nan_df = absolute_difference.dropna(subset='asd')
droped_nan_df.groupby('asd')['Consequence'].value_counts()

# %% Notebook cell 11
droped_nan_df['Consequence'].value_counts(normalize=True) * 100

# %% Notebook cell 12


