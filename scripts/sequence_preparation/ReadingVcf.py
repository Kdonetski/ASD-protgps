import gzip
import io

from tqdm import tqdm
from pysam import FastaFile
import pandas as pd
import numpy as np
import os
import difflib
import collections


# Load the hg38 genome sequence
FASTA_FILE_OBJ = FastaFile('/path/to/reference/hg38.fa')
REVERSE_COMPLEMENT = str.maketrans('ATCG', 'TAGC')
file_path = '/path/to/private/coding_variants.vcf'
gtf_path = '/path/to/reference/gencode.v47.basic.annotation.gtf'

columns_to_keep = ['missense_variant', 'inframe_deletion', 'inframe_insertion', 'protein_altering_variant',
     'stop_gained', 'frameshift_variant',  'splice_acceptor_variant', 'splice_donor_variant', 'start_lost', 
     'stop_lost', 'transcript_ablation']
    

def get_genomic_seq(chrom, strand, start, end, original_base, parsed_mutate_base, mutate_pos = [], mutate_base = []):
    """
    Retrieve a genomic sequence from a specified chromosome and region, with optional mutations.

    Args:
        chrom (str): The chromosome name from which to fetch the sequence.
        strand (str): The strand orientation, either '+' for forward or '-' for reverse.
        start (int): The 0-based start position of the genomic region (inclusive).
        end (int): The 0-based end position of the genomic region (exclusive).
        mutate_pos (list of int, optional): A list of 0-based positions within the region to mutate.
        mutate_base (list of str, optional): A list of bases corresponding to the positions in `mutate_pos`.

    Returns:
        str: The genomic sequence from the specified region, with mutations applied if provided.
                If the strand is '-', the reverse complement of the sequence is returned.
    """
    seq = FASTA_FILE_OBJ.fetch(chrom, start-1, end).upper()

    mutation_type = 'none'
    if len(mutate_pos) > 0:
        #seq = list(seq)
        # seq = ''.join(seq)
       
        for pos, base in zip(mutate_pos, mutate_base):
            #seq[pos - start] = base
            
            if len(original_base) == len(parsed_mutate_base):                
                #should i be adding 1, since it's not inclusive on upper range??
                seq = seq[0:pos-start] + mutate_base + seq[pos-start + 1:]
                mutation_type = 'snv'

            elif len(parsed_mutate_base) > 1:
                seq = seq[0:pos-start] + parsed_mutate_base + seq[pos-start + len(original_base) : ]
                mutation_type = 'in'

            elif mutate_base == "-":
                seq = seq[0:pos-start] + parsed_mutate_base + seq[pos-start + len(original_base) : ]
                mutation_type = 'del'
    if strand == '-':
        seq = seq.translate(REVERSE_COMPLEMENT)[::-1]
    
    return seq, mutation_type
    
def extract_cds_from_exons(original_exons, start_codon_pos, stop_codon_pos, strand):
    """
    Extracts and trims parts of exons that fall within the CDS range.

    Args:
        original_exons (list of tuples): A list of exon ranges (start, end).
                                        For sense strand, assumes exons are in ascending order.
                                        For antisense strand, assumes exons are in descending order.
        start_codon_pos (int): The genomic position of the start codon.
        stop_codon_pos (int): The genomic position of the stop codon.
        is_sense_strand (bool): True if the gene is on the sense strand, False for antisense.

    Returns:
        list of tuples: A new list of (start, end) tuples representing the
                        portions of exons that overlap with the CDS,
                        maintaining the original exon order.
    """

    # Determine the actual CDS boundaries based on start/stop codon positions
    # and adjust for 1-based indexing if necessary (assuming genomic coordinates are 1-based)
    cds_start = min(start_codon_pos, stop_codon_pos)
    cds_end = max(start_codon_pos, stop_codon_pos)

    current_cds_start = cds_start
    current_cds_end = cds_end

    extracted_cds_exons = []

    is_sense_strand = True

    if strand == '-':
        is_sense_strand = False

    # Iterate through exons in order (which should be correct based on strand)
    for exon_start, exon_end in original_exons:
        # If the CDS fully covered, stop processing
        if is_sense_strand and current_cds_start > current_cds_end:
            break
        elif not is_sense_strand and current_cds_end < current_cds_start:
            break

        overlap_start = max(exon_start, current_cds_start)
        overlap_end = min(exon_end, current_cds_end)

        # Check for overlap
        if overlap_start <= overlap_end:
            # overlap exists, so add the overlapping segment
            extracted_cds_exons.append((overlap_start, overlap_end))

            # Update the remaining CDS range based on the strand
            if is_sense_strand:
                # sense, move the start of the remaining CDS past the current overlap
                current_cds_start = overlap_end + 1
            else:
                # antisense, move the end of the remaining CDS before the current overlap
                current_cds_end = overlap_start - 1

    return extracted_cds_exons

class Genome:
    def __init__(self, genome_path):
        self.genome_path = genome_path
        self.genome = FastaFile(self.genome_path)
        self.reverse_complement = str.maketrans('ATCG', 'TAGC')
        self.map = np.asarray([[0, 0, 0, 0],
                               [1, 0, 0, 0],
                               [0, 1, 0, 0],
                               [0, 0, 1, 0],
                               [0, 0, 0, 1]])
        self.INDEX_TO_LATIN = {0: '\x01', 1: '\x02', 2: '\x03', 3: '\x04'}

    def get_sequence_from_coords(self, chrom, start, end, strand, mutate_pos = [], mutate_base = [], pad = False):
        start_pad, end_pad = 0, 0
        if pad:
            chr_len = self.genome.get_reference_length(chrom)
            if start < 0:
                start_pad = -1 * start
                start = 0
            if end > chr_len:
                end_pad = end - chr_len
                end = chr_len
            seq = 'N' * start_pad + self.genome.fetch(chrom, start, end).upper() + 'N' * end_pad
        else:
            seq = self.genome.fetch(chrom, start, end).upper()

        if isinstance(mutate_pos, int) and isinstance(mutate_base, str):
            mutate_pos = [mutate_pos]
            mutate_base = [mutate_base]

        if mutate_pos is not None and len(mutate_pos) > 0:
            seq = list(seq)
            for pos, base in zip(mutate_pos, mutate_base):
                if pos - start < 0 or pos - start >= len(seq):
                    continue
                seq[pos - start] = base
            seq = ''.join(seq)

        if strand == '-':
            seq = seq.translate(self.reverse_complement)[::-1]

        return seq

    def one_hot_encoding(self, seq, BASE_TO_INDEX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}, N_fill_value = 0):
        seq = seq.upper().replace('A', self.INDEX_TO_LATIN[BASE_TO_INDEX['A']]).replace('C', self.INDEX_TO_LATIN[BASE_TO_INDEX['C']])
        seq = seq.replace('G', self.INDEX_TO_LATIN[BASE_TO_INDEX['G']]).replace('T', self.INDEX_TO_LATIN[BASE_TO_INDEX['T']]).replace('N', '\x00')
        seq_array = self.map[np.frombuffer(seq.encode('latin-1'), np.int8) % 5]
        is_N = seq_array.sum(axis = 1) == 0
        seq_array = seq_array.astype('float32')
        seq_array[is_N] = N_fill_value
        return seq_array


class Transcript:
    def __init__(self, transcript_id, gene_id, chrom, strand, start, end):
        self.transcript_id = transcript_id
        self.gene_id = gene_id
        self.chrom = chrom
        self.strand = strand
        self.start = start
        self.end = end
        self.transcript_type = None
        self.exons = []
        self.ss5 = set()
        self.ss3 = set()

    def __str__(self):
        return f'{self.transcript_id} {self.gene_id} {self.chrom} {self.strand} {self.start} {self.end}'
    
    def __repr__(self):
        return self.__str__()
    
    def add_exon(self, start, end):
        self.exons.append((start, end))

    def add_ss5(self, ss5):
        self.ss5.add(ss5)
    
    def add_ss3(self, ss3):
        self.ss3.add(ss3)

    def get_exon_rank(self, ss_type, pos):
        if ss_type == '5ss':
            ss = self.ss5
        else:
            ss = self.ss3
        ss_sorted = sorted(ss, key = lambda x: x[2])
        rank = None
        for i, ss_pos in enumerate(ss_sorted):
            if ss_pos[2] == pos:
                rank = i
        if self.strand == '-':
            rank = len(ss_sorted) - rank - 1
        return rank


class Gene:
    def __init__(self, gene_id, gene_name, chrom, start, end, strand):
        self.gene_id = gene_id
        self.gene_name = gene_name
        self.chrom = chrom
        self.start = start 
        self.end = end
        self.transcripts = {}
        self.strand = strand
        self.gene_type = None

    def __str__(self):
        return f'{self.gene_id} {self.transcripts}'
    
    def __repr__(self):
        return self.__str__()
    
    def __len__(self):
        return len(self.transcripts)
    
    def add_transcript(self, transcript):
        self.transcripts[transcript.transcript_id] = transcript
        if self.strand is None:
            self.strand = transcript.strand

    def __getitem__(self, transcript_id):
        return self.transcripts[transcript_id]
    

class GTFReader:
    def __init__(self, gtf_path, genome_path = None, add_splice_site = False):
        self.gtf_path = gtf_path
        self.genes = {}
        self.read_gtf()
        self.gene_id2name, self.gene_name2id = {}, {}
        self.gene2gene_type = {}
        self.transcripts = {}
        self.get_id_map()
        self.add_transcript_info()
        self.sort_transcript_exons()
        if genome_path:
            self.genome = Genome(genome_path)
        else:
            self.genome = None
        if add_splice_site:
            if not genome_path:
                raise ValueError('Genome path is required to add splice site annotation')
            self.add_splice_site_annotation()

    def __len__(self):
        return len(self.genes)
    
    def __getitem__(self, gene_id):
        return self.genes[gene_id]

    def count_file_line(self, f_path):
        #with gzip.open(f_path, 'rt') as f:
        with open(f_path, 'r') as f:
            return sum(1 for _ in f)
    
    def get_id_map(self):
        for gene_id in self.genes:
            self.gene_id2name[gene_id] = self.genes[gene_id].gene_name
            self.gene_name2id[self.genes[gene_id].gene_name] = gene_id

    def get_gene(self, gene_id):
        if gene_id in self.genes:
            return self.genes[gene_id]
        elif gene_id in self.gene_name2id:
            return self.genes[self.gene_name2id[gene_id]]
        else:
            raise ValueError(f'Gene {gene_id} not found')

    def add_transcript_info(self):
        for gene_id in self.genes:
            gene = self.genes[gene_id]
            for transcript_id in gene.transcripts:
                self.transcripts[transcript_id] = gene.transcripts[transcript_id]

    def sort_transcript_exons(self):
        for transcript_id in self.transcripts:
            transcript = self.transcripts[transcript_id]
            if transcript.strand == '+':
                transcript.exons = sorted(transcript.exons, key = lambda x: x[0])
            else:
                transcript.exons = sorted(transcript.exons, key = lambda x: x[0], reverse = True)
                
    def read_gtf(self):
        gtf_file_line = self.count_file_line(self.gtf_path)
        fp = open(self.gtf_path, 'r')
        #fp = gzip.open(self.gtf_path, 'rt')
        for line in tqdm(fp, total = gtf_file_line, desc = 'Reading GTF file'):
            if line.startswith('#'):
                continue
            sp = line.strip().split('\t')
            annotate_info = sp[-1].split(';')
            
            chrom = sp[0]
            strand = sp[6]
            start, end = int(sp[3]) - 1, int(sp[4])

            if sp[2] == 'gene':
                gene_id, gene_name, gene_type = None, None, None
                
                for info in annotate_info:
                    if 'gene_id' in info:
                        gene_id = info.split('"')[1].split('.')[0]
                    if 'gene_name' in info:
                        gene_name = info.split('"')[1]
                    if 'gene_type' in info:
                        gene_type = info.split('"')[1]
                
                if gene_id is None:
                    raise ValueError('Gene ID not found')
                
                gene = Gene(gene_id, gene_name, chrom, start, end, strand)
                gene.gene_type = gene_type
                self.genes[gene_id] = gene

            elif sp[2] == 'transcript':
                transcript_id, transcript_type = None, None
                gene_id, gene_name = None, None
                for info in annotate_info:
                    if 'transcript_id' in info:
                        transcript_id = info.split('"')[1].split('.')[0]
                    if 'transcript_type' in info:
                        transcript_type = info.split('"')[1]
                    if 'gene_id' in info:
                        gene_id = info.split('"')[1].split('.')[0]
                    if 'gene_name' in info:
                        gene_name = info.split('"')[1]

                if transcript_id is None:
                    raise ValueError('Transcript ID not found')
                
                transcript = Transcript(transcript_id, gene_id, chrom, strand, start, end)
                transcript.transcript_type = transcript_type
                self.genes[gene_id].add_transcript(transcript)

            elif sp[2] == 'exon':
                gene_id, transcript_id = None, None
                for info in annotate_info:
                    if 'gene_id' in info:
                        gene_id = info.split('"')[1].split('.')[0]
                    if 'transcript_id' in info:
                        transcript_id = info.split('"')[1].split('.')[0]
                
                self.genes[gene_id][transcript_id].add_exon(start, end)

        fp.close()

    def add_splice_site_annotation(self):
        for gene_id in tqdm(self.genes, desc = 'Adding splice site annotation'):
            gene = self.genes[gene_id]
            for transcript_id in gene.transcripts:
                transcript = gene[transcript_id]
                exons = transcript.exons
                if len(exons) < 2:
                    continue
                chrom = transcript.chrom
                strand = transcript.strand
                if strand == '+':
                    for exon in transcript.exons:
                        if exon[1] != transcript.end:
                            splice_dinucleotide = self.genome.get_sequence_from_coords(chrom, exon[1], exon[1] + 2, strand)
                            ss_info = (chrom, strand, exon[1], '5ss', splice_dinucleotide)
                            transcript.add_ss5(ss_info)
                        
                        if exon[0] != transcript.start:
                            splice_dinucleotide = self.genome.get_sequence_from_coords(chrom, exon[0] - 2, exon[0], strand)
                            ss_info = (chrom, strand, exon[0], '3ss', splice_dinucleotide)
                            transcript.add_ss3(ss_info)
                else:
                    for exon in transcript.exons:
                        if exon[0] != transcript.start:
                            splice_dinucleotide = self.genome.get_sequence_from_coords(chrom, exon[0] - 2, exon[0], strand)
                            ss_info = (chrom, strand, exon[0], '5ss', splice_dinucleotide)
                            transcript.add_ss5(ss_info)
                        
                        if exon[1] != transcript.end:
                            splice_dinucleotide = self.genome.get_sequence_from_coords(chrom, exon[1], exon[1] + 2, strand)
                            ss_info = (chrom, strand, exon[1], '3ss', splice_dinucleotide)
                            transcript.add_ss3(ss_info)

    def summary_gtf(self):
        num_genes = len(self.genes)
        num_transcripts = len(self.transcripts)
        num_exons = sum([len(transcript.exons) for transcript in self.transcripts.values()])

        mean_num_transcripts_per_gene = pd.Series([len(gene.transcripts) for gene in self.genes.values()]).mean()
        mean_num_exons_per_gene = pd.Series([sum([len(transcript.exons) for transcript in gene.transcripts.values()]) for gene in self.genes.values()]).mean()

        max_num_transcripts_per_gene = pd.Series([len(gene.transcripts) for gene in self.genes.values()]).max()
        max_num_exons_per_gene = pd.Series([sum([len(transcript.exons) for transcript in gene.transcripts.values()]) for gene in self.genes.values()]).max()

        min_num_transcripts_per_gene = pd.Series([len(gene.transcripts) for gene in self.genes.values()]).min()
        min_num_exons_per_gene = pd.Series([sum([len(transcript.exons) for transcript in gene.transcripts.values()]) for gene in self.genes.values()]).min()

        print('Number of genes:', num_genes)
        print('Number of transcripts:', num_transcripts)
        print('Number of exons:', num_exons)
        print('Mean number of transcripts per gene:', mean_num_transcripts_per_gene)
        print('Mean number of exons per gene:', mean_num_exons_per_gene)
        print('Max number of transcripts per gene:', max_num_transcripts_per_gene)
        print('Max number of exons per gene:', max_num_exons_per_gene)
        print('Min number of transcripts per gene:', min_num_transcripts_per_gene)
        print('Min number of exons per gene:', min_num_exons_per_gene)
        
def read_vcf(vcf_path):
    """
    Reads a VCF file into a pandas DataFrame.
    """
    with open(vcf_path, 'r') as f:
        # Filter out metadata lines
        lines = [line for line in f if not line.startswith('##')]
    
    # Use io.StringIO to treat the list of lines as a file for pandas
    df = pd.read_csv(
        io.StringIO(''.join(lines)),
        sep='\t',
        comment=None, # Already filtered out '##' lines
        dtype={
            'Uploaded_variation': str,
            'Location': str,
            'Allele': str,
            'Gene': str,
            'Feature': str,
            'Feature_type': str, 
            'Consequence': str,
            'cDNA_position': str, 
            'CDS_position': str,
            'Protein_position': str, 
            'Amino_acids': str,
            'Codons': str, 
            'Existing_variation': str,
            'Extra': str
        }
    )
    return df

def read_genetf(gtf_path):
    """
    Reads a GTF file into a pandas DataFrame.
    """
    with open(gtf_path, 'r') as f:
        # Filter out metadata lines
        lines = [line for line in f if not line.startswith('#')]
    
    gtf_columns = [
        'seqname', 'source', 'feature', 'start', 'end', 'score', 'strand', 
        'frame', 'attribute'
    ]

    df = pd.read_csv(
        io.StringIO(''.join(lines)),
        sep='\t',
        header=None,
        names=gtf_columns,
        comment='#',  # Use '#' to ignore all header/comment lines
        dtype= {
            'seqname': str,
            'source': str,
            'feature': str,
            'start': str,
            'end': str,
            'score': str, 
            'strand': str,
            'frame': str, 
            'attribute': str
        }
    )
    return df

def find_exon_for_point_mutation(mutation_pos, exons_in_transcript):
    found = False
    idx_exon = 0
    while (not found) and (idx_exon < len(exons_in_transcript)):      
        if (mutation_pos >= exons_in_transcript[idx_exon][0]) and (mutation_pos < exons_in_transcript[idx_exon][1]):
            found = True
        else:
            idx_exon += 1

    if found:
        return idx_exon
    else:
        return None

def classify_variant_type(ref_allele: str, alt_allele: str) -> str:
    """
    Classifies a variant based on its reference and alternate alleles.
    """
    if ref_allele == alt_allele:
        return "Reference Match (No Variation)"

    len_ref = len(ref_allele)
    len_alt = len(alt_allele)

    if len_ref == 1 and len_alt == 1:
        return "Single Nucleotide Substitution (SNV)"
    elif len_ref > len_alt:
        return "Deletion"
    elif len_ref < len_alt:
        return "Insertion"
    elif len_ref == len_alt and len_ref > 1:
        return "Multi-nucleotide Substitution (MNS)"
    else:
        return "Complex/Unclassified Variation"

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
    #don't need because hardcoded vcf file
    # parser = argparse.ArgumentParser(description="VCF file variants")
    # parser.add_argument("vcf_file", type=str, help="Path to the input VCF file")
    # args = parser.parse_args()
    # vcf_filepath = args.vcf_file

    pd.set_option('display.max_columns', None)
    pd.set_option('display.max_rows', 60)
    pd.set_option('display.width', None)
    pd.set_option('display.max_colwidth', None)
    
    vcf_df = read_vcf(file_path)
    #print(vcf_df.head())
    #print(len(vcf_df['Gene'].value_counts())) #16585
    #print(vcf_df.shape)
    #############
    
    #print(gtf_reader.transcripts)
    # all_items = list(gtf_reader.transcripts.items())

    variants = vcf_df[vcf_df['Consequence'].isin(columns_to_keep)]
    #print(variants['Uploaded_variation'].unique())

    anchor_col = variants.columns.get_loc('Allele')
    variants.insert(loc=anchor_col + 1, column='Reference_seq', value=0)
    variants.insert(loc=anchor_col + 2, column='Mutated_seq', value=0)

    all_reference_sequence = []
    all_mutated_sequence = []
    
    #are different versions of same gene considered different? like with decimal?
    unique_genes = variants['Gene'].unique()

    # column_names = ['Gene', 'Transcript', 'Chrom', 'Consequence', 'Strand', 'Uploaded_variation', 'Position', 'Allele', 'Reference_seq', 'Mutated_Seq']
    final_list = []
    debug_list = []
    # print(variants.head(10))

    #print(len(unique_genes))
    gtf_reader = GTFReader(gtf_path) #, True)
    gtf_df = read_genetf(gtf_path)
    gtf_df['base_transcript_id'] = gtf_df['attribute'].str.extract(r'transcript_id "([^"\.]+?)(?:\.\d+)?"')

    #necessary to get subset for vcf? maybe just iterate through variant rows in VCF?
    counter = 0
    for gene_id in unique_genes:
        # print("variants['Gene']", variants['Gene'])
        #print("gene_id", gene_id)
        subset_vcf = variants[variants['Gene'] == gene_id]
        
        gene = gtf_reader.get_gene(gene_id)
        transcripts = gene.transcripts
        # transcript = transcripts[transcript.transcript_id]
        # print("transcripts: ", transcripts)

        for transcript in transcripts:
            strand = transcripts[transcript].strand        
            chrom = transcripts[transcript].chrom
            
            # gtf_df['base_transcript_id'] = gtf_df['attribute'].str.extract(r'transcript_id "([^"\.]+?)(?:\.\d+)?"')

            #regex_pattern = rf'^{transcript}$|^{transcript}(?!.*\.\d)'
            ## matches_pattern = gtf_df['extracted_transcript_id'].str.contains(regex_pattern, regex=True, na=False)

            filtered_gtf = gtf_df[gtf_df["base_transcript_id"] == transcript]
            CDS_rows = filtered_gtf[filtered_gtf["feature"] == "CDS"]
            cds_list = []

            for c, CDS in CDS_rows.iterrows():
                cds_list.append((int(CDS['start']), int(CDS['end'])))
            
            # print(cds_list)
            # print("filtered_gtf", filtered_gtf)
            
            
            #exons_list = transcripts[transcript].exons
            
            # cds_start = filtered_gtf[filtered_gtf["feature"] == "start_codon"]['start']
            # cds_end = filtered_gtf[filtered_gtf["feature"] == "stop_codon"]['end']
            
            # cds_keep = extract_cds_from_exons(cds_list, int(cds_start.iloc[0]), int(cds_end.iloc[0]), strand)

            # if strand == '+':
            #     exons_list = transcripts[transcript].exons
            # else:
            #     exons_list = transcripts[transcript].exons[::-1]

            trans_start = transcripts[transcript].start
            trans_end = transcripts[transcript].end

            for v, var_row in subset_vcf.iterrows():   
                counter += 1
                #print(counter, "/ 111954")
                
                reference_sequence = []
                mutated_sequence = []

                #chrom_vcf = var_row['Location'].partition(':')[0]
                # print("chrom_vcf", chrom_vcf)
                #chrom_vcf = subset_vcf['Location'].iloc[0].partition(':')[0]

                consequence = var_row['Consequence']

                #verify chrom_vcf == chrom (that's stupid -- should be equal either way?)
                #extract position of mutation in this variant
                
                ##start_pos_str = var_row['Location'].iloc[0].partition(':')[2]

                #for non single point mutations
                #alot of the locations are ranges but what's in the uploaded variation is always a single position so go based off of that?

                #start_pos_str = var_row['Location'].partition(':')[2]
                start_pos_str, original_sequence, new_sequence = parse_variation(var_row['Uploaded_variation'])

                if '-' in start_pos_str:
                    mutation_pos_str = start_pos_str.split('-')[0]
                    pass  # Row-level diagnostic output disabled for privacy.
                    pass  # Row-level diagnostic output disabled for privacy.
                else:
                    mutation_pos_str = start_pos_str
                mutation_pos = int(mutation_pos_str) # - 1

                #becomes 0 based index

                # check in bounds of transcript
                if (mutation_pos >= trans_start) and (mutation_pos < trans_end):
                    #find exon the mutation is in, returns None if not found 
                    idx_mutated_exon = find_exon_for_point_mutation(mutation_pos, cds_list)

                    # print("idx_mutated_exon:", idx_mutated_exon)
                    # print("Range", trans_start, trans_end)
                    # print("Uploaded Variation", var_row['Uploaded_variation'])
                    # print("strand", strand)
                    # print("chrom", chrom)

                    if idx_mutated_exon is not None:
                        calculated_length = 0
                        ref_exon_length = 0
                        for num, exon in enumerate(cds_list):
                            #print("Exon number", num, exon)
                            ref_exon, none_mutation = get_genomic_seq(chrom, strand, exon[0], exon[1], None, None, [], None)
                            reference_sequence.append(ref_exon)
                            
                            ref_exon_length += len(ref_exon)
                            calculated_length += abs(exon[1]+1 - exon[0])

                            
                            if num == idx_mutated_exon:
                                
                                # print("\n exon[0], exon[1]:", exon[0], exon[1])
                                # print("mutation_pos", [mutation_pos])
                                # print("subset_vcf['Allele']", var_row['Allele'])

                                #position, original_sequence, new_sequence = parse_variation(var_row['Uploaded_variation'])

                                # mut_exon = get_genomic_seq(chrom, strand, exon[0], exon[1], original_sequence, new_sequence, [mutation_pos], var_row['Allele'])
                                # test_position = get_genomic_seq(chrom, strand, mutation_pos-4, mutation_pos+5, None, None, [], None)
                                # print("test_position", test_position)

                                if strand == '+':
                                    adjusted_idx = mutation_pos - exon[0]
                                else:
                                    adjusted_idx = exon[1] - mutation_pos #-1
                                    #since exon[1] or upper limit is exclusive

                                # print("ref_exon test", ref_exon[(adjusted_idx-1):(adjusted_idx+2)])
                                
                                # print("END OF SEQUENCES")
                                # print("ref_exon", ref_exon[len(ref_exon)-50:])
                                # print("mut_exon", mut_exon[len(ref_exon)-50:])

                                # print("CORRECT POSITIION?", mutation_pos - exon[0])
                                mut_exon, type_of_mutation = get_genomic_seq(chrom, strand, exon[0], exon[1], original_sequence, new_sequence, [mutation_pos], var_row['Allele'])
                                mutated_sequence.append(mut_exon)

                                pass  # Row-level diagnostic output disabled for privacy.
                                pass  # Row-level diagnostic output disabled for privacy.

                                pass  # Row-level diagnostic output disabled for privacy.
                                pass  # Row-level diagnostic output disabled for privacy.

                                # Unused exon previews removed: deleted bases can make
                                # the diagnostic index fall outside the altered exon.
        
                                #debug_list.append({'Ref_exon': ref_exon_debug, 'Mut_exon': mut_exon_debug, 'type': type_of_mutation})

                            else:
                                mutated_sequence.append(ref_exon)
                            
                        final_ref_str = "".join(reference_sequence)
                        final_mut_str = "".join(mutated_sequence)
                        

                        # print("(EXPected) difference in length", abs(len(new_sequence) - len(original_sequence)))

                        # print("Difference in length", abs(len(final_ref_str) - len(final_mut_str)))
                        # print("Start of ref", final_ref_str[0:3], "start of mut", final_mut_str[0:3])
                        # print("End of ref", final_ref_str[-3:], "End of mut", final_mut_str[-3:])
                        # print("expected lenght", calculated_length)
                        # print("other expected lenght", ref_exon_length)
                        # print("actual length", len(final_ref_str))
                        # if strand == '-':
                        #     print("final_ref_str", chrom_vcf, final_ref_str)

                        variant_final = {'Gene': gene_id, 'Transcript': transcript, 'Chrom': chrom, 'Consequence': var_row['Consequence'], 'Strand': strand, 'Uploaded_variation': var_row['Uploaded_variation'], 'Position': mutation_pos, 'Allele': var_row['Allele'], 'Reference_seq': final_ref_str, 'Mutated_seq': final_mut_str, 'Length_check': (ref_exon_length == calculated_length), 'Multiple_of_3': (len(final_ref_str) % 3 == 0), 'Start_codon_check': (final_ref_str[0:3] == 'ATG'), 'Start_codon?': (final_ref_str[0:3]), 'Mutation_type': (type_of_mutation)}
                        final_list.append(variant_final)
                        #print(final_list)

                        # all_reference_sequence.append(final_ref_str)
                        # all_mutated_sequence.append(final_mut_str)
                        # ^ for separating ref and mut into different columns
                    #else:
                        #print("Not in any exon!")

                #else:
                    #print("Not in transcript!")

                # print("-----------------------------------------------------------------------------------------------")
    # print("total: ", counter)
    final_variants = pd.DataFrame(final_list)
    debug_csv = pd.DataFrame(debug_list)

    #print(f"\nFinal variants:")
    #print(debug_csv.head(10))

####################
    # df_filtered_category = final_variants.drop_duplicates(subset=['Consequence'])
    # len_reference = []
    # len_mutated = []

    # for index, row in df_filtered_category.iterrows():
    #     len_reference.append(len(row['Reference_seq']))
    #     len_mutated.append(len(row['Mutated_seq']))
    # df_filtered_category['Reference_seq_length'] = len_reference
    # df_filtered_category['Mutated_seq_length'] = len_mutated

    # print("\nDataFrame keeping one of each 'Category' (keeping the first occurrence):")
    # print(df_filtered_category)
    # print(df_filtered_category.size)

    # print(f"\nFinal variants SIZE:", final_variants.size)
    # unique_combinations_vc = final_variants[['Gene', 'Transcript', 'Uploaded_variation']].value_counts()
    # count_unique_combinations = len(unique_combinations_vc)
    # print("Unique combinations with their counts (using value_counts()):")
    # print(unique_combinations_vc)
    # print(f"\nNumber of unique combinations: {count_unique_combinations}")

    # quit()
    final_variants.to_csv('dna_sequence_variants.csv', index=False)
    debug_csv.to_csv('debug_0801.csv', index=False)
    # current_path = os.getcwd()
    # full_path = os.path.join(current_path, 'amino_acid_variants.csv')

    # print(f"\nSuccessfully saved DataFrame to:")
    # print(full_path)

##################################
    #print(all_reference_sequence)
    #print(all_mutated_sequence)

    # variants['Reference_seq'] = all_reference_sequence
    # variants['Mutated_seq'] = all_mutated_sequence
 
if __name__ == "__main__":
    main()
