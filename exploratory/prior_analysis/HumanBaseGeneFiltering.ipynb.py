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
import csv

# %% Notebook cell 2
pd.set_option('display.max_columns', None)
pd.set_option('display.max_rows', 50)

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

condensates = ['P-BODY_Difference_In_Prediction', 'NUCLEOLUS_Difference_In_Prediction' , 'CHROMOSOME_Difference_In_Prediction', 'CELL_JUNCTION_Difference_In_Prediction', 
              'NUCLEAR_PORE_COMPLEX_Difference_In_Prediction', 'POST_SYNAPTIC_DENSITY_Difference_In_Prediction', 'POST_SYNAPTIC_DENSITY_Difference_In_Prediction', 
              'STRESS_GRANULE_Difference_In_Prediction', 'NUCLEAR_SPECKLE_Difference_In_Prediction', 'PML-BDOY_Difference_In_Prediction', 'CAJAL_BODY_Difference_In_Prediction'] 

column_compartments = []

for compartment in COMPARTMENT_CLASSES:
    new_compartment_value = f"{compartment.upper()}_Difference_In_Prediction"
    column_compartments.append(new_compartment_value)

# %% Notebook cell 4
final_condensates = pd.read_csv('/path/to/private/condensates_final_WITH_SPID_0721.csv') #, nrows=num_rows_to_read)
difference_abs = final_condensates

for j,condensate in enumerate(COMPARTMENT_CLASSES):
    ref_col = difference_abs[f"{condensate.upper()}_Reference_Score"]
    mut_col = difference_abs[f"{condensate.upper()}_Mutated_Score"]
    difference_abs[f"{condensate.upper()}_Difference_In_Prediction"] = abs(mut_col - ref_col)

keyword = "_Difference_In_Prediction"
matching_columns = [col for col in difference_abs.columns if keyword in col]

extracted_difference = difference_abs[matching_columns]
difference_abs['max_localization_difference'] = extracted_difference.max(axis=1)
difference_abs['avg_localization_difference'] = extracted_difference.mean(axis=1)

difference_abs['max_condensate_name'] = difference_abs[column_compartments].idxmax(axis=1)

pass  # Row-level diagnostic output disabled for privacy.

high_impact_all = difference_abs[difference_abs['max_localization_difference'] > 0.5]

# %% Notebook cell 5
chromsome_high_impact_genes = (difference_abs[difference_abs['CHROMOSOME_Difference_In_Prediction'] > 0.5]['Gene'].unique()).tolist()
pass  # Row-level diagnostic output disabled for privacy.

# %% Notebook cell 6
chromsome_high_impact_true_genes = (difference_abs[(difference_abs['CHROMOSOME_Difference_In_Prediction'] > 0.5) & 
                                (difference_abs['asd'] == True)]).sort_values('CHROMOSOME_Difference_In_Prediction', ascending=False)['Gene'].unique().tolist()
chromsome_high_impact_false_genes = (difference_abs[(difference_abs['CHROMOSOME_Difference_In_Prediction'] > 0.5) & 
                                 (difference_abs['asd'] == False)]).sort_values('CHROMOSOME_Difference_In_Prediction', ascending=False)['Gene'].unique().tolist()
#to remove quotes
#print('\n'.join(chromsome_high_impact_false_genes))

# %% Notebook cell 7
#All variants, filtered genes
filtered_all_nan = high_impact_all.drop_duplicates(subset=['Gene', 'Uploaded_variation'])
filtered_all = filtered_all_nan.dropna(subset=['asd'])
# filtered_all.groupby('asd')[['Gene', 'Uploaded_variation']].value_counts()

gene_counts = filtered_all.groupby('asd')['Gene'].value_counts()
genes_multiple_entries = gene_counts[gene_counts > 1]

print("Genes with more than 1 entry:")
pass  # Row-level diagnostic output disabled for privacy.
print("\n" + "="*50 + "\n")

for (asd_val, gene), count in genes_multiple_entries.items():
    pass  # Row-level diagnostic output disabled for privacy.
    
    # filter for specific gene and asd combination
    gene_rows = filtered_all[(filtered_all['asd'] == asd_val) & (filtered_all['Gene'] == gene)]
    
    spid_values = gene_rows['spid'].tolist()
    pass  # Row-level diagnostic output disabled for privacy.
    
    pass  # Row-level diagnostic output disabled for privacy.
    pass  # Row-level diagnostic output disabled for privacy.
    print("\n" + "-"*30 + "\n")

# unique genes for each asd group
genes_asd_true = set(filtered_all[filtered_all['asd'] == True]['Gene'].unique())
genes_asd_false = set(filtered_all[filtered_all['asd'] == False]['Gene'].unique())

genes_in_both = genes_asd_true.intersection(genes_asd_false)

print(f"Number of genes in asd=True group: {len(genes_asd_true)}")
print(f"Number of genes in asd=False group: {len(genes_asd_false)}")
print(f"Number of genes appearing in BOTH groups: {len(genes_in_both)}")
print("\nGenes appearing in both asd=True and asd=False:")
for gene in sorted(genes_in_both):
    pass  # Row-level diagnostic output disabled for privacy.

filtered_proband = genes_asd_true - set(genes_in_both)
filtered_sibling = genes_asd_false - set(genes_in_both)

with open('all_variants_no_overlap_proband', 'w', newline='') as csvfile:
    csv_writer = csv.writer(csvfile)
    for item in filtered_proband:
        csv_writer.writerow([item])

with open('all_variants_no_overlap_sibling', 'w', newline='') as csvfile:
    csv_writer = csv.writer(csvfile)
    for item in filtered_sibling:
        csv_writer.writerow([item])

# %% Notebook cell 8
# to remove quotes
# print(', '.join(str(i) for i in filtered_proband))

# %% Notebook cell 9


# %% Notebook cell 10
#Just missense, filtered genes
high_impact_missense = high_impact_all[high_impact_all["Consequence"] == "missense_variant"]

filtered_all_nan = high_impact_missense.drop_duplicates(subset=['Gene', 'Uploaded_variation'])
filtered_all = filtered_all_nan.dropna(subset=['asd'])
# filtered_all.groupby('asd')[['Gene', 'Uploaded_variation']].value_counts()

gene_counts = filtered_all.groupby('asd')['Gene'].value_counts()
genes_multiple_entries = gene_counts[gene_counts > 1]

print("Genes with more than 1 entry:")
pass  # Row-level diagnostic output disabled for privacy.
print("\n" + "="*50 + "\n")

for (asd_val, gene), count in genes_multiple_entries.items():
    pass  # Row-level diagnostic output disabled for privacy.
    
    gene_rows = filtered_all[(filtered_all['asd'] == asd_val) & (filtered_all['Gene'] == gene)]
    
    spid_values = gene_rows['spid'].tolist()
    pass  # Row-level diagnostic output disabled for privacy.
    
    pass  # Row-level diagnostic output disabled for privacy.
    pass  # Row-level diagnostic output disabled for privacy.
    print("\n" + "-"*30 + "\n")

genes_asd_true = set(filtered_all[filtered_all['asd'] == True]['Gene'].unique())
genes_asd_false = set(filtered_all[filtered_all['asd'] == False]['Gene'].unique())

genes_in_both = genes_asd_true.intersection(genes_asd_false)

print(f"Number of genes in asd=True group: {len(genes_asd_true)}")
print(f"Number of genes in asd=False group: {len(genes_asd_false)}")
print(f"Number of genes appearing in BOTH groups: {len(genes_in_both)}")
print("\nGenes appearing in both asd=True and asd=False:")
for gene in sorted(genes_in_both):
    pass  # Row-level diagnostic output disabled for privacy.

filtered_proband = genes_asd_true - set(genes_in_both)
filtered_sibling = genes_asd_false - set(genes_in_both)

with open('missense_no_overlap_proband', 'w', newline='') as csvfile:
    csv_writer = csv.writer(csvfile)
    for item in filtered_proband:
        csv_writer.writerow([item])

with open('missense_no_overlap_sibling', 'w', newline='') as csvfile:
    csv_writer = csv.writer(csvfile)
    for item in filtered_sibling:
        csv_writer.writerow([item])

# %% Notebook cell 11


# %% Notebook cell 12
#just chromosome condensate, filtered genes
filtered_all_nan = high_impact_all.drop_duplicates(subset=['Gene', 'Uploaded_variation'])
filtered_all = filtered_all_nan.dropna(subset=['asd'])

isolated_chromatin = filtered_all[filtered_all['max_condensate_name'] == 'CHROMOSOME_Difference_In_Prediction'] 

chrom_proband = set(isolated_chromatin[isolated_chromatin['asd'] == True]['Gene'].unique())
chrom_sibling = set(isolated_chromatin[isolated_chromatin['asd'] == False]['Gene'].unique())

genes_in_both = chrom_proband.intersection(chrom_sibling)

filtered_proband = chrom_proband - set(genes_in_both)
filtered_sibling = chrom_sibling - set(genes_in_both)

with open('chrom_no_overlap_proband', 'w', newline='') as csvfile:
    csv_writer = csv.writer(csvfile)
    for item in filtered_proband:
        csv_writer.writerow([item])

with open('chrom_no_overlap_sibling', 'w', newline='') as csvfile:
    csv_writer = csv.writer(csvfile)
    for item in filtered_sibling:
        csv_writer.writerow([item])

# %% Notebook cell 13
isolated_chromatin['chrom_difference_direction'] = isolated_chromatin['CHROMOSOME_Reference_Score'] - isolated_chromatin['CHROMOSOME_Mutated_Score']
isolated_chromatin['direction'] = isolated_chromatin['chrom_difference_direction'].apply(lambda val: 'positive' if val > 0 else 'negative' if val < 0 else 'zero')

pd.crosstab(isolated_chromatin['direction'], isolated_chromatin['asd'])

# %% Notebook cell 14
#normalized, horizontal
pd.crosstab(isolated_chromatin['direction'], isolated_chromatin['asd'], normalize='index') * 100

# %% Notebook cell 15
pd.crosstab(isolated_chromatin['direction'], isolated_chromatin['asd'], normalize='columns') * 100

# %% Notebook cell 16
#Just stop_gained, filtered genes
high_impact_stop_gained = high_impact_all[high_impact_all["Consequence"] == "stop_gained"]

filtered_all_nan = high_impact_stop_gained.drop_duplicates(subset=['Gene', 'Uploaded_variation'])
filtered_all = filtered_all_nan.dropna(subset=['asd'])
# filtered_all.groupby('asd')[['Gene', 'Uploaded_variation']].value_counts()

gene_counts = filtered_all.groupby('asd')['Gene'].value_counts()
genes_multiple_entries = gene_counts[gene_counts > 1]

print("Genes with more than 1 entry:")
pass  # Row-level diagnostic output disabled for privacy.
print("\n" + "="*50 + "\n")

for (asd_val, gene), count in genes_multiple_entries.items():
    pass  # Row-level diagnostic output disabled for privacy.
    
    gene_rows = filtered_all[(filtered_all['asd'] == asd_val) & (filtered_all['Gene'] == gene)]
    
    spid_values = gene_rows['spid'].tolist()
    pass  # Row-level diagnostic output disabled for privacy.
    
    pass  # Row-level diagnostic output disabled for privacy.
    pass  # Row-level diagnostic output disabled for privacy.
    print("\n" + "-"*30 + "\n")

# %% Notebook cell 17


# %% Notebook cell 18
# count entries per spid-gene combination
spid_gene_counts = filtered_all.groupby(['spid', 'Gene']).size()
duplicates = spid_gene_counts[spid_gene_counts > 1]

print(f"spid-gene combinations with multiple entries: {len(duplicates)}")
if len(duplicates) > 0:
    pass  # Row-level diagnostic output disabled for privacy.
    
    pass  # Row-level diagnostic output disabled for privacy.
    for (spid, gene), count in duplicates.items():
        duplicate_rows = filtered_all[(filtered_all['spid'] == spid) & (filtered_all['Gene'] == gene)]
        pass  # Row-level diagnostic output disabled for privacy.
        pass  # Row-level diagnostic output disabled for privacy.

