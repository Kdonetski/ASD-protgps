# %% Notebook cell 1
import os
import pandas as pd
import seaborn as sns
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
import matplotlib.cm as cm # For colormaps
from scipy import stats
from statsmodels.stats.multitest import multipletests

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

condensates = ['NUCLEAR_SPECKLE_Difference_In_Prediction', 'P-BODY_Difference_In_Prediction', 'PML-BDOY_Difference_In_Prediction', 'POST_SYNAPTIC_DENSITY_Difference_In_Prediction',
 'STRESS_GRANULE_Difference_In_Prediction', 'CHROMOSOME_Difference_In_Prediction', 'NUCLEOLUS_Difference_In_Prediction', 'NUCLEAR_PORE_COMPLEX_Difference_In_Prediction', 
 'CAJAL_BODY_Difference_In_Prediction', 'RNA_GRANULE_Difference_In_Prediction','CELL_JUNCTION_Difference_In_Prediction', 'TRANSCRIPTIONAL_Difference_In_Prediction']

VARIANT_TYPES = ['missense_variant', 'frameshift_variant', 'stop_gained',
       'inframe_deletion', 'splice_donor_variant', 'inframe_insertion',
       'start_lost', 'stop_lost', 'protein_altering_variant',
       'splice_acceptor_variant']

# %% Notebook cell 3
condensate_predictions_filepath = '/path/to/private/condensates_final_WITH_SPID_0721.csv'
final_condensates = pd.read_csv(condensate_predictions_filepath)

# %% Notebook cell 4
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

pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 5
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

pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 6
#statistical testing

ALPHA = 0.05 
ttest_results = []

for condensate in COMPARTMENT_CLASSES:
    # Construct the column name for the differnence for the current compartment
    col_name = f"{condensate.upper()}_Difference_In_Prediction"
    
    for variant_type in VARIANT_TYPES:
        #extracting autisitic sibling data
        true_data = non_absolute_difference.loc[
            (non_absolute_difference['Consequence'] == variant_type) & 
            (non_absolute_difference['asd'] == True),
            col_name
        ].dropna().values # Drop NaNs, converting to array

        #extracting nonautistic sibling data
        false_data = non_absolute_difference.loc[
            (non_absolute_difference['Consequence'] == variant_type) & 
            (non_absolute_difference['asd'] == False),
            col_name
        ].dropna().values

        t_statistic = np.nan
        p_value = np.nan
        interpretation = "N/A - insufficient data"

        # Check conditions for performing a t-test: 1. both groups must have at least 2 non-NaN observations 2. neither group with zero variance
        if len(true_data) >= 2 and len(false_data) >= 2:
            if np.std(true_data) < 1e-9 or np.std(false_data) < 1e-9:
                # If either group has effectively zero variance
                if np.std(true_data) < 1e-9 and np.std(false_data) < 1e-9:
                    interpretation = "N/A - Both groups have zero variance"
                elif np.std(true_data) < 1e-9:
                    interpretation = "N/A - True group has zero variance"
                else:
                    interpretation = "N/A - False group has zero variance"
            else:
                t_result = stats.ttest_ind(true_data, false_data, equal_var=False)
                t_statistic = t_result.statistic
                p_value = t_result.pvalue

                # Determine statistical significance
                if p_value < ALPHA:
                    interpretation = f"Significant (p < {ALPHA})"
                else:
                    interpretation = f"Not Significant (p >= {ALPHA})"
        else:
            if len(true_data) < 2 or len(false_data) < 2:
                interpretation = "N/A - One or both groups with < 2 data points"
        
        ttest_results.append({
            'Condensate': condensate,
            'Consequence': variant_type,
            'N_True': len(true_data),
            'N_False': len(false_data),
            'T_Statistic': t_statistic,
            'P_Value': p_value,
            'Interpretation': interpretation
        })

ttest_df = pd.DataFrame(ttest_results)

# Multiple Hypothesis Testing
#multipletests function can't handle NaN values in the p-value array. Passing the array containing NaN values to multipletests returns NaN for all adjusted p-values
#need to fitler NaN p values, apply fdr correction, then map it back

finite_p_values = ttest_df.loc[ttest_df['P_Value'].notna(), 'P_Value']
corrected_finite_p_values = multipletests(finite_p_values, method='fdr_bh')[1]

ttest_df['fdr'] = np.nan

ttest_df.loc[ttest_df['P_Value'].notna(), 'fdr'] = corrected_finite_p_values

print("\n--- DataFrame after FDR correction  ---")
pd.set_option('display.max_rows', 40)
pd.set_option('display.max_columns', 5)
print(ttest_df)

print(f"\nSame count of NaNs between 'P_Value' and new 'fdr' columns:", ttest_df['P_Value'].isnull().sum() == ttest_df['fdr'].isnull().sum())
# count of NaNs in 'fdr' should match that of 'p_value'

print(ttest_df.loc[ttest_df['fdr'] < 0.05])

# %% Notebook cell 7
#filtering for only valid rows
valid_tests = ttest_df[~ttest_df['Interpretation'].str.startswith("N/A")].copy()
valid_tests = valid_tests[~valid_tests['Interpretation'].str.contains("Error during t-test")]

q_pivot = valid_tests.pivot_table(
    index='Condensate',
    columns='Consequence',
    values='fdr',
    aggfunc='first' )
p_pivot = valid_tests.pivot_table(
    index='Condensate',
    columns='Consequence',
    values='P_Value',
    aggfunc='first')

plt.figure(figsize=(10, 6))
sns.heatmap(
    -np.log10(q_pivot),                    # -log10(q) for better scale
    annot=q_pivot.round(3),                # show q-values
    cmap='RdYlBu_r',                       # red = significant, blue = not
    cbar_kws={'label': '-log10(FDR q-value)'},
    mask=q_pivot.isna(),                   # hide NaNs (no test)
    square=True)

plt.title('FDR Significance After Filtering Invalid Tests')
plt.ylabel('Condensate')
plt.xlabel('Consequence')
plt.tight_layout()
plt.show()

q_pivot = q_pivot.dropna(how='all') 

#  mask for non-significant values 
mask = q_pivot > 0.05  # Highlight q-values <= 0.05

def fmt(x):
    if x <= 0.05:
        return f"{x:.2f}"  
    else:
        return ""          

plt.figure(figsize=(12, 8)) 
sns.heatmap(
    -np.log10(q_pivot),                    # -log10(q) for better scale
    annot=q_pivot.applymap(fmt),           
    fmt="",                                
    cmap='RdYlBu_r',                       # Red = significant, Blue = not
    cbar_kws={'label': '-log10(q-value)'},  
    square=True,
    linewidths=0.5,  
    annot_kws={"size": 10}                  
)

plt.xticks(rotation=75, ha='right',  fontsize=13)
plt.yticks(rotation=0,  fontsize=13)
plt.title('Significant Differences by Condensate and Variant Type (FDR-Corrected)', fontsize=14)
plt.ylabel('Condensate', fontsize=13)
plt.xlabel('Consequence', fontsize=13)
plt.tight_layout()
plt.show()

# %% Notebook cell 8
survivors = ttest_df[ttest_df['fdr'] < 0.05][['Condensate', 'Consequence', 'P_Value', 'fdr']]
print(survivors.to_string(index=False))

# %% Notebook cell 9
ASD_STATES = {False: 'Sibling', True: 'Proband'}
ASD_COLORS = {False: '#4472C4', True: '#E15759'}

#plotting parameters
box_width = 0.4
gap_between_asd_states = 0.05
gap_between_variant_groups = 0.5 
jitter_width = box_width * 0.4 
jitter_size = 5          
jitter_alpha = 0.3

ALL_VARIANT_TYPES = ['missense_variant', 'frameshift_variant', 'stop_gained',
       'inframe_deletion', 'splice_donor_variant', 'inframe_insertion',
       'start_lost', 'stop_lost', 'protein_altering_variant',
       'splice_acceptor_variant']

FILTERED_VARIANT_TYPES = ['missense_variant', 'frameshift_variant', 'stop_gained',
       'inframe_deletion', 'inframe_insertion', 'start_lost']
        #'splice_donor_variant', 'stop_lost', 'protein_altering_variant', 'splice_acceptor_variant']

# %% Notebook cell 10
VARIANT_TYPES = ALL_VARIANT_TYPES

# display names for specific variant types (renaming some to make them fit)
custom_xtick_labels = []
for vt in VARIANT_TYPES:
    if vt == 'inframe_insertion':
        custom_xtick_labels.append('Inframe\nInsertion')
    elif vt == 'inframe_deletion':
        custom_xtick_labels.append('Inframe\nDeletion')
    elif vt == 'missense_variant':
        custom_xtick_labels.append('Missense')
    elif vt == 'frameshift_variant':
        custom_xtick_labels.append('Frameshift')
    else:
        custom_xtick_labels.append(vt.replace('_', ' ').title())  # Fallback
        
colors = cm.get_cmap('tab20', len(VARIANT_TYPES))

# Loop through each COMPARTMENT_CLASS to create a separate plot
for j, condensate in enumerate(COMPARTMENT_CLASSES):
    num_subgroups_per_variant = len(ASD_STATES) # 2 (False, True)
    total_width_per_variant_group = (box_width * num_subgroups_per_variant) + gap_between_asd_states
    
    fig_width_current_plot = (len(VARIANT_TYPES) * total_width_per_variant_group) + \
                             (len(VARIANT_TYPES) - 1) * gap_between_variant_groups + 2 # Add margins

    plt.figure(figsize=(fig_width_current_plot, 8)) 

    # Initialize lists for this specific plot
    all_boxplot_data_current_plot = []
    all_boxplot_labels_current_plot = []
    plot_positions_current_plot = []
    asd_states_for_coloring = []  # Track which ASD state each box belongs to
    variant_group_positions = []  # For x-axis labels (one per variant group)

    # Assuming the value column name varies by compartment, this is crucial.
    col_name = f"{condensate.upper()}_Difference_In_Prediction"

    # Loop through each variant type for the current compartment
    for k, variant_type in enumerate(VARIANT_TYPES):
        base_pos_for_variant_group = k * (total_width_per_variant_group + gap_between_variant_groups) + 1

        # Extract data for the current variant type from the *filtered* DataFrame
        true_data_variant = absolute_difference.loc[
            (absolute_difference['asd'] == True) & (absolute_difference['Consequence'] == variant_type),
            col_name
        ].dropna().values # Drop NaNs and get values array

        false_data_variant = absolute_difference.loc[
            (absolute_difference['asd'] == False) & (absolute_difference['Consequence'] == variant_type),
            col_name
        ].dropna().values # Drop NaNs and get values array

        # --- Append False data first ---
        pos_false_box = base_pos_for_variant_group
        all_boxplot_data_current_plot.append(false_data_variant)
        plot_positions_current_plot.append(pos_false_box)
        asd_states_for_coloring.append(False)  # Track ASD state for coloring

        # --- Append True data second ---
        pos_true_box = base_pos_for_variant_group + box_width + gap_between_asd_states
        all_boxplot_data_current_plot.append(true_data_variant)
        plot_positions_current_plot.append(pos_true_box)
        asd_states_for_coloring.append(True)  # Track ASD state for coloring
        
        # Store the center position for this variant group (for x-axis labeling)
        variant_group_center = base_pos_for_variant_group + (box_width + gap_between_asd_states) / 2
        variant_group_positions.append(variant_group_center)

    bp = plt.boxplot(all_boxplot_data_current_plot,
                     positions=plot_positions_current_plot,
                     widths=box_width,
                     patch_artist=True, 
                     showfliers=False,  # hides outliers from boxplot 
                     medianprops={'color':'black'},
                     zorder=3) # boxplots on top

    for i, patch in enumerate(bp['boxes']):
        #  ASD state for coloring
        asd_state = asd_states_for_coloring[i]
        patch.set_facecolor(ASD_COLORS[asd_state])

    #  Jitter (Scatter Plot) for the current compartment
    for i, data_points in enumerate(all_boxplot_data_current_plot):
        current_position = plot_positions_current_plot[i]
        asd_state = asd_states_for_coloring[i]
        current_color = ASD_COLORS[asd_state]

        if len(data_points) > 0: # Only add jitter if there's data
            x_jitter = np.random.uniform(current_position - jitter_width, current_position + jitter_width, size=len(data_points))
            plt.scatter(x_jitter, data_points, 
                        color=current_color, 
                        s=jitter_size, 
                        alpha=jitter_alpha, 
                        zorder=1) # Jitter points behind boxplots

    plt.title(f'Distribution of Absolute Differences for {condensate.capitalize()} Predictions', fontsize=16)
    plt.xlabel('Variant Type', fontsize=14)
    plt.ylabel('Absolute Difference in Condensate Probability', fontsize=14)
    
    # Set x-axis labels (one label per variant group, centered)
    plt.xticks(variant_group_positions, custom_xtick_labels, rotation=0, ha='center', fontsize=14)
    plt.tick_params(axis='y', labelsize=12)
    plt.grid(axis='y', linestyle='--', alpha=0.7)

   # Set Y-axis limits (optional, but good for consistent viewing if ranges vary widely)
    all_data_for_current_plot = np.concatenate([data for data in all_boxplot_data_current_plot if len(data) > 0])
    if len(all_data_for_current_plot) > 0:
        upper_bound = np.percentile(all_data_for_current_plot, 99)
        buffer = (upper_bound - 0) * 0.05
        plt.ylim(0, upper_bound + buffer)
    
    # Create a custom legend for True/False states and jitter points
    legend_elements_plot = []
    legend_elements_plot.append(plt.Line2D([0], [0], marker='s', color='w', label=ASD_STATES[False],
                                         markerfacecolor=ASD_COLORS[False], markersize=10))
    legend_elements_plot.append(plt.Line2D([0], [0], marker='s', color='w', label=ASD_STATES[True],
                                         markerfacecolor=ASD_COLORS[True], markersize=10))
    legend_elements_plot.append(plt.Line2D([0], [0], marker='o', color='gray', label='Individual Data Points',
                                         markerfacecolor='gray', markersize=jitter_size, alpha=jitter_alpha))
    
    plt.legend(handles=legend_elements_plot, title="Condition", loc='upper right', bbox_to_anchor=(1.0, 1.0))
    plt.grid(axis='y', linestyle='--', alpha=0.7)

    plt.tight_layout() 
    plt.show()

# %% Notebook cell 11
#ALL, not grouped by ASD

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
        custom_xtick_labels.append(vt.replace('_', ' ').title())  # Fallback
# Generate a colormap for variant types (consistent across all plots)
colors = cm.get_cmap('tab20', len(VARIANT_TYPES))

# Loop through each COMPARTMENT_CLASS to create a separate plot
for j, condensate in enumerate(COMPARTMENT_CLASSES):
    # Create a new figure for each compartment

    num_subgroups_per_variant = len(ASD_STATES) # 2 (False, True)
    total_width_per_variant_group = (box_width * num_subgroups_per_variant) + gap_between_asd_states
    
    fig_width_current_plot = (len(VARIANT_TYPES) * total_width_per_variant_group) + \
                             (len(VARIANT_TYPES) - 1) * gap_between_variant_groups + 2 # Add margins

    plt.figure(figsize=(fig_width_current_plot, 8)) 

    
    # Initialize lists for this specific plot
    all_boxplot_data_current_plot = []
    all_boxplot_labels_current_plot = []
    plot_positions_current_plot = []

    # Filter data for the current compartment only
    # Assuming the value column name varies by compartment, this is crucial.
    col_name = f"{condensate.upper()}_Difference_In_Prediction"

    # Loop through each variant type for the current compartment
    for k, variant_type in enumerate(VARIANT_TYPES):
        # Position for this specific variant box on the current plot
        # Starts from 1 for the first variant on each new plot
        pos_variant = k * (box_width + inner_gap) + 1
        
        # Extract data for the current variant type from the *filtered* DataFrame
        data_for_variant = absolute_difference.loc[
            absolute_difference['Consequence'] == variant_type,
            col_name
        ].dropna().values # Drop NaNs and get values array
        # Append False data

        all_boxplot_data_current_plot.append(data_for_variant)
        all_boxplot_labels_current_plot.append(variant_type) # Label only with variant type
        plot_positions_current_plot.append(pos_variant)

    bp = plt.boxplot(all_boxplot_data_current_plot,
                     positions=plot_positions_current_plot,
                     widths=box_width,
                     patch_artist=True, # Allows coloring the boxes
                     showfliers=False,  # Hides outliers from the boxplot itself
                     medianprops={'color':'black'},
                     zorder=3) # Boxplots are now on top

    for i, patch in enumerate(bp['boxes']):
        # We need the index 'i' relative to VARIANT_TYPES, not the global loop 'k'
        variant_idx_for_color = i % len(VARIANT_TYPES) 
        patch.set_facecolor(colors(variant_idx_for_color))

    # --- Add Jitter (Scatter Plot) for the current compartment ---
    for i, data_points in enumerate(all_boxplot_data_current_plot):
        current_position = plot_positions_current_plot[i]
        variant_idx_for_color = i % len(VARIANT_TYPES)
        current_color = colors(variant_idx_for_color)

        if len(data_points) > 0: # Only add jitter if there's data
            x_jitter = np.random.uniform(current_position - jitter_width, current_position + jitter_width, size=len(data_points))
            plt.scatter(x_jitter, data_points, 
                        color=current_color, 
                        s=jitter_size, 
                        alpha=jitter_alpha, 
                        zorder=1) # Jitter points behind boxplots

    plt.title(f'Distribution of Absolute Differences for {condensate.capitalize()} Predictions', fontsize=16)
    plt.xlabel('Variant Type', fontsize=14)
    plt.ylabel('Absolute Difference in Condensate Probability', fontsize=14)

    # Set x-axis labels
    plt.xticks(plot_positions_current_plot, custom_xtick_labels, ha='center', fontsize=12)
    plt.grid(axis='y', linestyle='--', alpha=0.7)
    
    all_data_for_current_plot = np.concatenate([data for data in all_boxplot_data_current_plot if len(data) > 0])
    if len(all_data_for_current_plot) > 0:
        upper_bound = np.percentile(all_data_for_current_plot, 99)
        buffer = (upper_bound - 0) * 0.05
        plt.ylim(0, upper_bound + buffer)

    legend_elements_plot = []
    for k_leg, variant_type_leg in enumerate(VARIANT_TYPES):
        legend_elements_plot.append(plt.Line2D([0], [0], marker='s', color='w', label=variant_type_leg,
                                             markerfacecolor=colors(k_leg), markersize=10))
    legend_elements_plot.append(plt.Line2D([0], [0], marker='o', color='gray', label='Individual Data Points',
                                         markerfacecolor='gray', markersize=jitter_size, alpha=jitter_alpha))
    
    plt.legend(handles=legend_elements_plot, title="Variant Types", loc='upper right', bbox_to_anchor=(1.0, 1.0))
    plt.tight_layout() 
    plt.show()

# %% Notebook cell 12


# %% Notebook cell 13
#from statisitical testing, these are only significant pairs
kept_pairings = [('nuclear_speckle', 'frameshift_variant'), ('nuclear_speckle', 'stop_gained'), 
                 ('chromosome', 'start_lost'), ('nucleolus', 'missense_variant'), ('nucleolus', 'stop_gained'), 
                 ('nuclear_pore_complex', 'stop_gained'), ('cajal_body', 'frameshift_variant'), ('rna_granule', 'missense_variant'), 
                 ('cell_junction', 'start_lost')]
modified_kept_pairings = []
for compartment, variant in kept_pairings:
    new_compartment_value = f"{compartment.upper()}_Difference_In_Prediction"
    new_pair = (new_compartment_value, variant)
    modified_kept_pairings.append(new_pair)

print(modified_kept_pairings)

# %% Notebook cell 14
extracted_data_for_plot = []
for condensate_col, consequence_value in modified_kept_pairings:
    if condensate_col in non_absolute_difference.columns:
        matching_rows = non_absolute_difference[
            non_absolute_difference['Consequence'] == consequence_value
        ]
        if not matching_rows.empty:
            for index, row_data in matching_rows.iterrows():
                extracted_data_for_plot.append({
                    'condensate': condensate_col,
                    'Consequence': consequence_value,
                    'measurement': row_data[condensate_col], # Numerical measurement
                    'asd': row_data['asd'], # The boolean 'asd' value
                    'pairing_label': f"{condensate_col}\n({consequence_value})" # Combined label for X-axis
                })
        else:
            print(f"Warning: Consequence '{consequence_value}' not found for pairing ({condensate_col}, {consequence_value}).")
    else:
        print(f"Warning: Condensate column '{condensate_col}' not found for pairing ({condensate_col}, {consequence_value}).")

plot_df = pd.DataFrame(extracted_data_for_plot)

# %% Notebook cell 15
plot_df['group_status'] = plot_df['asd'].map({True: 'Patient', False: 'Healthy Sibling'})
print(plot_df['group_status'].value_counts())

sns.set_theme(style="whitegrid") # Set a nice plotting style

plt.figure(figsize=(20, 10)) # Adjust figure size for readability if many groups

sns.boxplot(data=plot_df, x='pairing_label', y='measurement', hue='group_status', palette='coolwarm', dodge=True)

plt.title('Measurement Distributions by Condensate, Consequence, and Group Status', fontsize=16)
plt.xlabel('Condensate (Consequence) Pairing', fontsize=14)
plt.ylabel('Measurement Value', fontsize=14)
plt.xticks(rotation=45, ha='right', fontsize=12) # Rotate x-axis labels for readability
plt.yticks(fontsize=12)
plt.legend(title='Group Status', bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=10, title_fontsize=12) # Place legend outside the plot
plt.grid(axis='y', linestyle='--', alpha=0.7) # Add horizontal grid lines
plt.tight_layout() # Adjust plot to prevent labels from overlapping
plt.show()

# %% Notebook cell 16


# %% Notebook cell 17
sns.set_theme(style="whitegrid") 
plt.figure(figsize=(16, 9)) 
sns.boxplot(data=plot_df, x='condensate', y='measurement', hue='Consequence', palette='muted', dodge=True)

plt.title('Distribution of Measurements by Condensate and Variant Type', fontsize=16)
plt.xlabel('Condensate Type', fontsize=14)
plt.ylabel('Measurement Value', fontsize=14)
plt.xticks(rotation=45, ha='right', fontsize=12) 
plt.yticks(fontsize=12)
plt.legend(title='Variant Type', bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=10, title_fontsize=12) 
plt.grid(axis='y', linestyle='--', alpha=0.7) 
plt.tight_layout()
plt.show()

# %% Notebook cell 18


# %% Notebook cell 19
#violin plots, didn't really work
plt.figure(figsize=(18, 8))
scale_factor = 0.4

all_xticks_positions = []
all_xticks_labels = []

for j,condensate in enumerate(COMPARTMENT_CLASSES):
    base_position = j * 2.5
    
    col_name = f"{condensate.upper()}_Difference_In_Prediction"
    true_data = difference.loc[difference['asd'] == True, col_name]
    false_data = difference.loc[difference['asd'] == False, col_name]
    
    y_values_false = np.linspace(false_data.min(), false_data.max(), 100)
    density_false_obj = gaussian_kde(false_data)
    density_false = density_false_obj(y_values_false)
    
    plt.plot(base_position - density_false * scale_factor, y_values_false, color='blue', label='False Density' if j == 0 else "")
    plt.plot(base_position + density_false * scale_factor, y_values_false, color='blue')
    
    y_values_true = np.linspace(true_data.min(), true_data.max(), 100)
    density_true_obj = gaussian_kde(true_data)
    density_true = density_true_obj(y_values_true)
    
    plt.plot(base_position + 1 - density_true * scale_factor, y_values_true, color='orange', label='True Density' if j == 0 else "")
    plt.plot(base_position + 1 + density_true * scale_factor, y_values_true, color='orange') 
    
    all_xticks_positions.extend([base_position, base_position + 1])
    all_xticks_labels.extend([f'{condensate}\nFalse', f'{condensate}\nTrue'])

plt.title('Violin Plot')
plt.xlabel('Category and Type')
plt.ylabel('avg_localization_difference') 

plt.xticks(all_xticks_positions, all_xticks_labels, rotation=45, ha='right')

plt.xlim([-0.5, all_xticks_positions[-1] + 0.5])
plt.grid(True, linestyle='--', alpha=0.7)
plt.legend()
plt.tight_layout()
plt.show()

# %% Notebook cell 20
# OPTIONAL DEBUGGING PRINT STATEMENTS


# if len(false_data_variant) > 0:
#     print(f"\n--- Debugging for {condensate} - {variant_type} - Control ---")
#     print(f"Data length: {len(false_data_variant)}")
#     print(f"Min value: {false_data_variant.min()}")
#     print(f"Max value: {false_data_variant.max()}")
#     print(f"Median value: {np.median(false_data_variant)}")
#     Q1 = np.percentile(false_data_variant, 25)
#     Q3 = np.percentile(false_data_variant, 75)
#     IQR = Q3 - Q1
#     print(f"Q1 (25th percentile): {Q1}")
#     print(f"Q3 (75th percentile): {Q3}")
#     print(f"IQR (Q3-Q1): {IQR}")
#     print(f"Percentiles: P1: {np.percentile(false_data_variant, 1):.2f}, P5: {np.percentile(false_data_variant, 5):.2f}, P95: {np.percentile(false_data_variant, 95):.2f}, P99: {np.percentile(false_data_variant, 99):.2f}")
# else:
#     print(f"\n--- Debugging for {condensate} - {variant_type} - Control ---")
#     print(f"Data length: 0. No box plot possible.")

# if len(true_data_variant) > 0:
#     print(f"\n--- Debugging for {condensate} - {variant_type} - Patient ---")
#     print(f"Data length: {len(true_data_variant)}")
#     print(f"Min value: {true_data_variant.min()}")
#     print(f"Max value: {true_data_variant.max()}")
#     print(f"Median value: {np.median(true_data_variant)}")
#     Q1 = np.percentile(true_data_variant, 25)
#     Q3 = np.percentile(true_data_variant, 75)
#     IQR = Q3 - Q1
#     print(f"Q1 (25th percentile): {Q1}")
#     print(f"Q3 (75th percentile): {Q3}")
#     print(f"IQR (Q3-Q1): {IQR}")
#     print(f"Percentiles: P1: {np.percentile(true_data_variant, 1):.2f}, P5: {np.percentile(true_data_variant, 5):.2f}, P95: {np.percentile(true_data_variant, 95):.2f}, P99: {np.percentile(true_data_variant, 99):.2f}")
# else:
#     print(f"\n--- Debugging for {condensate} - {variant_type} - Patient ---")
#     print(f"Data length: 0. No box plot possible.")
# # --- END DEBUG PRINTS ---


# # --- Debug Print (Optional, uncomment if needed) ---
# if len(false_data_variant) == 0:
#     print(f"DEBUG: No data for {condensate} - {variant_type} - {ASD_STATES[False]}.")
# if len(true_data_variant) == 0:
#     print(f"DEBUG: No data for {condensate} - {variant_type} - {ASD_STATES[True]}.")
# if len(false_data_variant) > 0 and np.std(false_data_variant) < 1e-9 and len(false_data_variant) >=2:
#      print(f"       Warning: False data has zero variance for {condensate} - {variant_type}.")
# if len(true_data_variant) > 0 and np.std(true_data_variant) < 1e-9 and len(true_data_variant) >=2:
#      print(f"       Warning: True data has zero variance for {condensate} - {variant_type}.")

# %% Notebook cell 21


