import pysam  # to handle vcf file format pip install pysam
import pandas as pd
#import vcf

import argparse
import os

# input .vcf (with variants) -- for each variant, get all gene isoform sequnces -- iterate through and pass sequences 
#mutation wrt to transcript not index 1
#list of exons
#metadata will be list of where each exon starts and end
# list of lists for sequences, and lists of metadata

#list of exons
#then concatenate 
def mutate(iso_seq, iso_met, chr, pos, ref, alt):
    #gets the isoform sequence for each gene; ex. diff combo exons

    #bp to bp 
    #several bp to 1 bp 
    # 1 bp to several bp 
    for single_chr in chr:
        if pos >= lower_bound & pos <= upper_bound:
            idx = pos - 1
            ref_len = len(ref)
            new_seq = iso_seq[:idx] + alt + iso_seq[idx + ref_len:]
            return new_seq
            
    
    # alt_len = len(alt)

    # if ref_len == alt_len:
    #     new_seq = iso_seq[:idx] + alt + iso_seq[idx + ref_len:]
    # elif ref_len > alt_len:
    #     new_seq = iso_seq[:idx] + alt + iso_seq[idx + ref_len:]
    # elif ref_len < alt_len:
    #     new_seq = iso_seq[:idx] + alt + iso_seq[idx + ref_len:]
    # else: 
    #     print("Unrecognized mutation")


def get_isoform_seqs_from_reference():    
    #return list of exon sequences
    return

##load based on the specifics of the vcf , to read into df -- keep only ones that will affect protein

def load_vcf_to_dataframe(vcf_path):
    try:
        # Read the file line by line to find the header line
        with open(vcf_path, 'r') as f:
            lines = []
            header_line_found = False
            for line in f:
                if line.startswith('##'):
                    # Skip meta-information lines
                    continue
                elif line.startswith('#CHROM'):
                    # This is the header line, keep it and set flag
                    lines.append(line.lstrip('#')) # Remove the leading '#'
                    header_line_found = True
                elif header_line_found:
                    # After the header, all subsequent lines are data lines
                    lines.append(line)
            
            if not header_line_found:
                print(f"Warning: No #CHROM line found in {vcf_path}. Returning empty DataFrame.")
                return pd.DataFrame()

        # Use io.StringIO to treat the list of data lines as a file for pandas
        vcf_data_string = io.StringIO(''.join(lines))

        # Read into DataFrame, specifying tab separator
        df = pd.read_csv(
            vcf_data_string,
            sep='\t',
            # You might want to specify dtypes for common columns for efficiency
            dtype={
                'CHROM': str,
                'POS': int,
                'ID': str,
                'REF': str,
                'ALT': str,
                'QUAL': float, # QUAL can be a float or '.'
                'FILTER': str,
                'INFO': str
            }
        )
        return df

    except FileNotFoundError:
        print(f"Error: VCF file not found at {vcf_path}")
        return pd.DataFrame()
    except Exception as e:
        print(f"An error occurred: {e}")
        return pd.DataFrame()

   
def main():
    parser = argparse.ArgumentParser(description="VCF file variants")
    parser.add_argument("vcf_file", type=str, help="Path to the input VCF file")
    args = parser.parse_args()
    vcf_filepath = args.vcf_file

    vcf_df = load_vcf_to_dataframe(vcf_filepath)

    pass  # Row-level diagnostic output disabled for privacy.

    isoform_seq = [] #each variant can have multiple - dont need to keep track
   
    #load vcf file with pandas, assume tab delimited with 4 columns - chromosome, position, ref, alt
    #quality control function - Aviya.
    #annotate variants of gene - Aviya alr has function (ie. what is the gene that overlaps this variant)
    
    ref_seqs = []
    alt_seqs = []

    results_list = []

    for i, variant in annotations_list.iterrows():
        iso_sequences, iso_metadata = get_isoform_seqs_from_reference(variant['gene']) # returns list associated with gene mapping to variant
        for iso_seq, iso_met in zip(iso_sequences, iso_metadata):
            # now mutate the sequence
            alt_seq_mutated = mutate(iso_seq, iso_met, variant['chr'], variant['pos'], variant['ref'], variant['alt'])
            # isoform_seq.extend(isoform_gene_func(variant, x, y, z)) #adds 1+ sequences to growing list, not necessarily to one element -- can use append for that? do we want that?

            reg_seq_protein.append(biotite(iso_seq))
            mut_seq_protein.append(biotite(alt_seq_mutated))
            difference = protgps(mut_seq_protein) - protgps(reg_seq_protein)

            #variant, gene, difference
            results_list.append(variant['gene'], variant['chr'], variant['pos'], variant['ref'], variant['alt'], difference)

    #convert to dataframe

if __name__ == "__main__":
    main()
