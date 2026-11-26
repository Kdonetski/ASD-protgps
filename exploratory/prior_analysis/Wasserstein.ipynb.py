# %% Notebook cell 1
import os
import ot
import pandas as pd
import seaborn as sns
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import matplotlib.cm as cm
from scipy import stats
from statsmodels.stats.multitest import multipletests
from scipy.stats import wasserstein_distance

# %% Notebook cell 2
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

# %% Notebook cell 3
column_compartments = []

for compartment in COMPARTMENT_CLASSES:
    new_compartment_value = f"{compartment.upper()}_Difference_In_Prediction"
    column_compartments.append(new_compartment_value)

column_compartments

# %% Notebook cell 4
condensate_predictions_filepath = '/path/to/private/condensates_final_WITH_SPID_0721.csv'
final_condensates = pd.read_csv(condensate_predictions_filepath)

# %% Notebook cell 5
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

# %% Notebook cell 6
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

# %% Notebook cell 7
ref_cols = [col for col in non_absolute_difference.columns if 'Reference_Score' in col]
mut_cols = [col for col in non_absolute_difference.columns if 'Mutated_Score' in col]

wild_type_list = non_absolute_difference[ref_cols].values.tolist()
mutant_list = non_absolute_difference[mut_cols].values.tolist()

# %% Notebook cell 8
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

# %% Notebook cell 9
wasser_dists = []
for i, wt_list in enumerate(wild_type_list):
    # print(i)
    # print(mutant_list[i])    
    dist = wasserstein_compartment_shift(wt_list, mutant_list[i])
    wasser_dists.append(dist)

non_absolute_difference["Wasserstein_distance"] = wasser_dists

# %% Notebook cell 10
top_wasser = non_absolute_difference.sort_values(by='Wasserstein_distance', ascending=False)
len(top_wasser)

# %% Notebook cell 11
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 12
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 13
high_impact_all = absolute_difference[absolute_difference['Wasserstein_distance'] > 0.5]
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 14
# condensates = ['P-BODY_Difference_In_Prediction', 'NUCLEOLUS_Difference_In_Prediction' , 'CHROMOSOME_Difference_In_Prediction', 'CELL_JUNCTION_Difference_In_Prediction', 
#               'NUCLEAR_PORE_COMPLEX_Difference_In_Prediction', 'POST_SYNAPTIC_DENSITY_Difference_In_Prediction', 'TRANSCRIPTIONAL_Difference_In_Prediction', 
#               'STRESS_GRANULE_Difference_In_Prediction', 'NUCLEAR_SPECKLE_Difference_In_Prediction', 'PML-BDOY_Difference_In_Prediction', 'CAJAL_BODY_Difference_In_Prediction'] 
condensates = ['NUCLEAR_SPECKLE_Difference_In_Prediction',	'P-BODY_Difference_In_Prediction', 'PML-BDOY_Difference_In_Prediction',
               'POST_SYNAPTIC_DENSITY_Difference_In_Prediction', 'STRESS_GRANULE_Difference_In_Prediction', 'CHROMOSOME_Difference_In_Prediction',
               'NUCLEOLUS_Difference_In_Prediction', 'NUCLEAR_PORE_COMPLEX_Difference_In_Prediction', 'CAJAL_BODY_Difference_In_Prediction',
               'RNA_GRANULE_Difference_In_Prediction', 'CELL_JUNCTION_Difference_In_Prediction', 'TRANSCRIPTIONAL_Difference_In_Prediction']

# %% Notebook cell 15
ASD_STATES = {False: 'Control', True: 'Patient'}
ASD_COLORS = {False: '#4472C4', True: '#E15759'} 

box_width = 0.6
inner_gap = 0.2
jitter_width = box_width * 0.4 
jitter_size = 5              
jitter_alpha = 0.5

# %% Notebook cell 16
custom_xtick_labels = []
for vt in VARIANT_TYPES:
    if vt == 'inframe_insertion':
        custom_xtick_labels.append('Inframe\nInsertion')
    elif vt == 'inframe_deletion':
        custom_xtick_labels.append('Inframe\nDeletion')
    elif vt == 'stop_gained':
        custom_xtick_labels.append('Stop\nGained')
    elif vt == 'splice_donor_variant':
        custom_xtick_labels.append('Splice\nDonor')
    elif vt == 'start_lost':
        custom_xtick_labels.append('Start\nLost')
    elif vt == 'stop_lost':
        custom_xtick_labels.append('Stop\nLost')
    elif vt == 'protein_altering_variant':
        custom_xtick_labels.append('Protein\nAltering')
    elif vt == 'splice_acceptor_variant':
        custom_xtick_labels.append('Splice\nAcceptor')
    elif vt == 'missense_variant':
        custom_xtick_labels.append('Missense')
    elif vt == 'frameshift_variant':
        custom_xtick_labels.append('Frameshift')
    else:
        custom_xtick_labels.append(vt.replace('_', ' ').title()) 
        
colors = cm.get_cmap('tab20', len(VARIANT_TYPES))

plt.figure(figsize=(len(VARIANT_TYPES) * (box_width + inner_gap) + 2, 8)) # Dynamic figure width per plot

all_boxplot_data_current_plot = []
all_boxplot_labels_current_plot = []
plot_positions_current_plot = []

col_name = "Wasserstein_distance"

for k, variant_type in enumerate(VARIANT_TYPES):
    pos_variant = k * (box_width + inner_gap) + 1
    
    data_for_variant = absolute_difference.loc[
        absolute_difference['Consequence'] == variant_type,
        col_name
    ].dropna().values

    all_boxplot_data_current_plot.append(data_for_variant)
    all_boxplot_labels_current_plot.append(variant_type)
    plot_positions_current_plot.append(pos_variant)

bp = plt.boxplot(all_boxplot_data_current_plot,
                 positions=plot_positions_current_plot,
                 widths=box_width,
                 patch_artist=True, 
                 showfliers=False,  
                 medianprops={'color':'black'},
                 zorder=3) 

for i, patch in enumerate(bp['boxes']):
    variant_idx_for_color = i % len(VARIANT_TYPES) 
    patch.set_facecolor(colors(variant_idx_for_color))

for i, data_points in enumerate(all_boxplot_data_current_plot):
    current_position = plot_positions_current_plot[i]
    variant_idx_for_color = i % len(VARIANT_TYPES)
    current_color = colors(variant_idx_for_color)

    if len(data_points) > 0:
        x_jitter = np.random.uniform(current_position - jitter_width, current_position + jitter_width, size=len(data_points))
        plt.scatter(x_jitter, data_points, 
                    color=current_color, 
                    s=jitter_size, 
                    alpha=jitter_alpha, 
                    zorder=1) 
        
plt.title(f'Distribution of Wasserstein Distances for Predictions', fontsize=16)
plt.xlabel('Variant Type', fontsize=14)
plt.ylabel('Wasserstein Distance of Probabilities ', fontsize=14)

plt.xticks(plot_positions_current_plot, custom_xtick_labels, ha='center', fontsize=12)
plt.grid(axis='y', linestyle='--', alpha=0.7)

legend_elements_plot = []
for k_leg, variant_type_leg in enumerate(VARIANT_TYPES):
    legend_elements_plot.append(plt.Line2D([0], [0], marker='s', color='w', label=variant_type_leg,
                                         markerfacecolor=colors(k_leg), markersize=10))
legend_elements_plot.append(plt.Line2D([0], [0], marker='o', color='gray', label='Individual Data Points',
                                     markerfacecolor='gray', markersize=jitter_size, alpha=jitter_alpha))

plt.legend(handles=legend_elements_plot, title="Variant Types", loc='upper right', bbox_to_anchor=(1.0, 1.0))

plt.tight_layout()
plt.show()

# %% Notebook cell 17
colors = cm.get_cmap('tab20', len(VARIANT_TYPES))

num_subgroups_per_variant = len(ASD_STATES) # 2 (False, True)
total_width_per_variant_group = (box_width * num_subgroups_per_variant) + gap_between_asd_states

fig_width_current_plot = (len(VARIANT_TYPES) * total_width_per_variant_group) + \
                         (len(VARIANT_TYPES) - 1) * gap_between_variant_groups + 2

plt.figure(figsize=(fig_width_current_plot, 8)) 

all_boxplot_data_current_plot = []
all_boxplot_labels_current_plot = []
plot_positions_current_plot = []
asd_states_for_coloring = [] 
variant_group_positions = [] 

col_name = "Wasserstein_distance"

for k, variant_type in enumerate(VARIANT_TYPES):
    base_pos_for_variant_group = k * (total_width_per_variant_group + gap_between_variant_groups) + 1

    true_data_variant = non_absolute_difference.loc[
        (non_absolute_difference['asd'] == True) & (non_absolute_difference['Consequence'] == variant_type),
        col_name
    ].dropna().values
    
    false_data_variant = non_absolute_difference.loc[
        (non_absolute_difference['asd'] == False) & (non_absolute_difference['Consequence'] == variant_type),
        col_name
    ].dropna().values 
    
    pos_false_box = base_pos_for_variant_group
    all_boxplot_data_current_plot.append(false_data_variant)
    plot_positions_current_plot.append(pos_false_box)
    asd_states_for_coloring.append(False) 

    pos_true_box = base_pos_for_variant_group + box_width + gap_between_asd_states
    all_boxplot_data_current_plot.append(true_data_variant)
    plot_positions_current_plot.append(pos_true_box)
    asd_states_for_coloring.append(True)  
    
    variant_group_center = base_pos_for_variant_group + (box_width + gap_between_asd_states) / 2
    variant_group_positions.append(variant_group_center)

bp = plt.boxplot(all_boxplot_data_current_plot,
                 positions=plot_positions_current_plot,
                 widths=box_width,
                 patch_artist=True, 
                 showfliers=False,  
                 medianprops={'color':'black'},
                 zorder=3) 

for i, patch in enumerate(bp['boxes']):
    asd_state = asd_states_for_coloring[i]
    patch.set_facecolor(ASD_COLORS[asd_state])

for i, data_points in enumerate(all_boxplot_data_current_plot):
    current_position = plot_positions_current_plot[i]
    asd_state = asd_states_for_coloring[i]
    current_color = ASD_COLORS[asd_state]

    if len(data_points) > 0: 
        x_jitter = np.random.uniform(current_position - jitter_width, current_position + jitter_width, size=len(data_points))
        plt.scatter(x_jitter, data_points, 
                    color=current_color, 
                    s=jitter_size, 
                    alpha=jitter_alpha, 
                    zorder=1) 
        
plt.title(f'Distribution of Wasserstein Distance for Predictions', fontsize=16)
plt.xlabel('Variant Type', fontsize=14)
plt.ylabel('Wasserstein Distance of Probabilities', fontsize=14)

plt.xticks(variant_group_positions, VARIANT_TYPES, rotation=45, ha='right', fontsize=12)
plt.tick_params(axis='y', labelsize=12)
plt.grid(axis='y', linestyle='--', alpha=0.7)

all_data_for_current_plot = np.concatenate([data for data in all_boxplot_data_current_plot if len(data) > 0])
if len(all_data_for_current_plot) > 0:
    lower_bound = np.percentile(all_data_for_current_plot, 1)
    upper_bound = np.percentile(all_data_for_current_plot, 99)
    buffer = (upper_bound - lower_bound) * 0.05
    plt.ylim(lower_bound - buffer, upper_bound + buffer)

legend_elements_plot = []
legend_elements_plot.append(plt.Line2D([0], [0], marker='s', color='w', label=ASD_STATES[False],
                                     markerfacecolor=ASD_COLORS[False], markersize=10))
legend_elements_plot.append(plt.Line2D([0], [0], marker='s', color='w', label=ASD_STATES[True],
                                     markerfacecolor=ASD_COLORS[True], markersize=10))
legend_elements_plot.append(plt.Line2D([0], [0], marker='o', color='gray', label='Individual Data Points',
                                     markerfacecolor='gray', markersize=jitter_size, alpha=jitter_alpha))

plt.legend(handles=legend_elements_plot, title="Condition", loc='upper right', bbox_to_anchor=(1.0, 1.0))

plt.tight_layout()
plt.show()

# %% Notebook cell 18


# %% Notebook cell 19


