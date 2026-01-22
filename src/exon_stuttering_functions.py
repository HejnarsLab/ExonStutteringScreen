#!/usr/bin/env python

import os
import subprocess
import pandas as pd
from pybedtools import BedTool
import csv
from Bio import SeqIO
import random
import tempfile
from tempfile import NamedTemporaryFile


# Functions for the search of exon copies inside gene introns

# define function for creation of the gene list
def get_gene_list(annotation_file, gene_value, gene_list_file, gene_range_file, select_chrom="all", select_range="all"):
    # Prepare objects
    gene_names = []
    gene_ranges = []
    
    # Open gene annotation file
    with open(annotation_file, "r") as gf:
        for line in gf:
            fields = line.strip().split("\t")
            
            if fields[2] == gene_value:
                
                # set variable telling if the gene is inside selected range
                is_in_range = False
                
                # Extract basic fields for range identification
                chrom = fields[0]
                start = int(fields[3])
                end = int(fields[4])
                
                # Check if the gene is inside the range
                # if running for the whole genome
                if select_chrom == "all" and select_range == "all":
                    is_in_range = True
                    
                # if running for the whole chromosome    
                elif select_chrom != "all" and select_range == "all":
                    if chrom == select_chrom:
                        is_in_range = True
                        
                # if running for the whole chromosome    
                elif select_chrom != "all" and select_range != "all":
                    if chrom == select_chrom:
                        # gene is inside or overlaps from "left"
                        if start < select_range[1] and end > select_range[0]:
                            is_in_range = True
                        # gene overlaps from "left"
                        elif start < select_range[1] and end > select_range[1]:
                            is_in_range = True
        
                if is_in_range:
                    # Extract strand and gene name
                    strand = fields[6]
                    attributes = fields[8]
                    
                    # extract gene name
                    gene_id = attributes.split('gene_id "')[1].split('"')[0]
                    
                    # Save gene name
                    gene_names.append(gene_id)
                    
                    # Save gene ranges in BED format
                    gene_ranges.append((chrom, start-1, end, gene_id, ".", strand))
    
    if gene_names:
        # Save list of gene names
        with open(gene_list_file, "w") as out_names:
            for name in gene_names:
                out_names.write(name + "\n")
        
        # Save gene ranges into bed file
        with open(gene_range_file, "w") as out_bed:
            for gene_range in gene_ranges:
                out_bed.write("\t".join(map(str, gene_range)) + "\n")
    else:
        print("No genes found in defined range.")





# Define funnction to search for exon-identical sequences in introns of each gene
def run_blastn(query_fasta, subject_file, output_file, task="blastn-short", dust="no", outfmt="6 sseqid sstart send sstrand sseq qseqid qstart qend qseq length pident bitscore"):
    """
    Run the BLASTN command with specified parameters.

    Parameters:
        kmer_fasta (str): Path to the FASTA file containing query kmers.
        subject_file (str): Path to the subject file for the BLAST search.
        output_file (str): Path to save the BLAST output.
        task (str): BLAST task (default is "blastn-short").
        dust (str): Whether to apply the dust filter (default is "no").
        outfmt (str): Output format for BLAST results (default is custom format).

    Returns:
        bool: True if the BLAST command runs successfully, False otherwise.
    """
    # Construct the BLASTN command
    command = [
        "blastn",
        "-task", task,
        "-query", query_fasta,
        "-subject", subject_file,
        "-dust", dust,
        "-outfmt", outfmt,
        "-out", output_file
    ]

    try:
        # Run the command
        result = subprocess.run(command, capture_output=True, text=True, check=True)
        #print(f"BLASTN command executed successfully. Output saved to {output_file}")
        return True
    except subprocess.CalledProcessError as e:
        # Handle errors
        print(f"Error running BLASTN: {e.stderr}")
        return False

# Search exon sequences in introns of the gene
def search_exon_seq(gene_list_file, intron_fasta, exon_fasta, hit_file, summary_file, length_threshold=20):
    """
    Search for exonic sequences in introns using BLASTN and save results in a single output file.

    Parameters:
        gene_list_file (str): Path to file containing gene names (one per line).
        intron_fasta (str): Path to FASTA file containing intron sequences.
        exon_fasta (str): Path to FASTA file containing exon sequences.
        hit_file (str): Path to save the combined BLAST output for all genes.
        summary_file (str): Path to save the summary file with the number of hits per gene.
        length_threshold (int): Minimum length of BLAST hits to be saved (default: 20).
    """
    # Load exon and intron sequences into dictionaries
    exon_sequences = {record.id: str(record.seq) for record in SeqIO.parse(exon_fasta, "fasta")}
    intron_sequences = {record.id: str(record.seq) for record in SeqIO.parse(intron_fasta, "fasta")}
    
    all_blast_hits = []
    gene_hit_counts = {}
    
    # Read gene list
    with open(gene_list_file, 'r') as gene_file:
        gene_names = [line.strip() for line in gene_file]
    
    for gene in gene_names:
        # Extract all exons and introns for this gene
        gene_exons = {k: v for k, v in exon_sequences.items() if k.split(":")[0].split("-")[1] == gene}
        gene_introns = {k: v for k, v in intron_sequences.items() if k.split(":")[0].split("-")[1] == gene}
        
        if not gene_exons or not gene_introns:
            print(f"Warning: No exons or introns found for gene {gene}")
            continue
        
        # Create temporary files for BLAST
        with NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as intron_temp, \
             NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as exon_temp:
            
            # Write all gene-specific intron sequences to file
            for intron_id, intron_seq in gene_introns.items():
                intron_temp.write(f">{intron_id}\n{intron_seq}\n")
            intron_temp_path = intron_temp.name
            
            # Write all gene-specific exon sequences to file
            for exon_id, exon_seq in gene_exons.items():
                exon_temp.write(f">{exon_id}\n{exon_seq}\n")
            exon_temp_path = exon_temp.name
            
        # Run BLASTN
        print(f"Running BLASTN for gene {gene}...")
        with NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as blast_output:
            blast_output_path = blast_output.name
            run_blastn(
                query_fasta=exon_temp_path,
                subject_file=intron_temp_path,
                output_file=blast_output_path,
                task="blastn-short",
                dust="no",
                outfmt="6 sseqid sstart send sstrand sseq qseqid qstart qend qseq length pident bitscore"
            )
        
        # Parse BLAST results and filter by length threshold
        hit_count = 0
        if os.path.exists(blast_output_path):
            with open(blast_output_path, 'r') as blast_file:
                reader = csv.reader(blast_file, delimiter='\t')
                for row in reader:
                    hit_length = int(row[9])
                    if hit_length >= length_threshold:
                        all_blast_hits.append(row)
                        hit_count += 1
        
        # Store hit count per gene
        gene_hit_counts[gene] = hit_count
        
        # Cleanup temporary files
        os.remove(intron_temp_path)
        os.remove(exon_temp_path)
        os.remove(blast_output_path)
    
    # Write combined output file
    with open(hit_file, 'w', newline='') as combined_output:
        writer = csv.writer(combined_output, delimiter='\t')
        writer.writerow(["sseqid", "sstart", "send", "sstrand", "sseq", "qseqid", "qstart", "qend", "qseq", "length", "pident", "bitscore"])
        writer.writerows(all_blast_hits)
    
    # Write summary file with hit counts per gene
    with open(summary_file, 'w', newline='') as summary_output:
        writer = csv.writer(summary_output, delimiter='\t')
        writer.writerow(["Gene", "Hit_Count"])
        for gene, count in gene_hit_counts.items():
            writer.writerow([gene, count])
    
    print(f"Combined BLAST output saved to {hit_file}")
    print(f"Summary file saved to {summary_file}")
    





# Search exon sequences in introns of the gene
def search_exon_seq_shuffled(gene_list_file, intron_fasta, exon_fasta, hit_file, summary_file, length_threshold=20):
    """
    Search for exonic sequences in introns using BLASTN and save results in a single output file.

    Parameters:
        gene_list_file (str): Path to file containing gene names (one per line).
        intron_fasta (str): Path to FASTA file containing intron sequences.
        exon_fasta (str): Path to FASTA file containing exon sequences.
        hit_file (str): Path to save the combined BLAST output for all genes.
        length_threshold (int): Minimum length of BLAST hits to be saved (default: 20).
    """
    # Load exon and intron sequences into dictionaries
    exon_sequences = {record.id: str(record.seq) for record in SeqIO.parse(exon_fasta, "fasta")}
    intron_sequences = {record.id: str(record.seq) for record in SeqIO.parse(intron_fasta, "fasta")}
    
    all_blast_hits = []
    gene_hit_counts = {}
    
    # Read gene list
    with open(gene_list_file, 'r') as gene_file:
        gene_names = [line.strip() for line in gene_file]
    
    for gene in gene_names:
        # Extract all exons and introns for this gene
        gene_exons = {k: v for k, v in exon_sequences.items() if k.split(":")[0].split("-")[1] == gene}
        gene_introns = {k: v for k, v in intron_sequences.items() if k.split(":")[0].split("-")[1] == gene}
        
        if not gene_exons or not gene_introns:
            print(f"Warning: No exons or introns found for gene {gene}")
            continue
        
        # Create temporary files for BLAST
        with NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as intron_temp, \
             NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as exon_temp:
            
            # Write all gene-specific intron sequences to file
            for intron_id, intron_seq in gene_introns.items():
                intron_temp.write(f">{intron_id}\n{intron_seq}\n")
            intron_temp_path = intron_temp.name
            
            # Write all gene-specific exon sequences to file
            for exon_id, exon_seq in gene_exons.items():
                exon_temp.write(f">{exon_id}\n{exon_seq}\n")
            exon_temp_path = exon_temp.name
            
        # Run BLASTN
        print(f"Running BLASTN for gene {gene}...")
        with NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as blast_output:
            blast_output_path = blast_output.name
            run_blastn(
                query_fasta=exon_temp_path,
                subject_file=intron_temp_path,
                output_file=blast_output_path,
                task="blastn-short",
                dust="no",
                outfmt="6 qseqid length pident bitscore"
            )
        
        # Parse BLAST results and filter by length threshold
        hit_count = 0
        if os.path.exists(blast_output_path):
            with open(blast_output_path, 'r') as blast_file:
                reader = csv.reader(blast_file, delimiter='\t')
                for row in reader:
                    hit_length = int(row[1])
                    if hit_length >= length_threshold:
                        all_blast_hits.append(row)
                        hit_count += 1
        
        # Store hit count per gene
        gene_hit_counts[gene] = hit_count
        
        # Cleanup temporary files
        os.remove(intron_temp_path)
        os.remove(exon_temp_path)
        os.remove(blast_output_path)
    
    # Write combined output file
    with open(hit_file, 'w', newline='') as combined_output:
        writer = csv.writer(combined_output, delimiter='\t')
        writer.writerow(["qseqid", "length", "pident", "bitscore"])
        writer.writerows(all_blast_hits)
    
    print(f"Combined BLAST output saved to {hit_file}")





# Create shuffled intron fasta file
# Control for the "randomness" of finding the hit in the exon
def shuffle_fasta_sequences(input_fasta, output_fasta):
    """
    Load a multi-FASTA file and create a shuffled sequence for every entry.
    The shuffled sequence retains the original nucleotides but reorders them randomly.
    
    Parameters:
        input_fasta (str): Path to the input multi-FASTA file.
        output_fasta (str): Path to save the shuffled sequences in FASTA format.
    """
    with open(output_fasta, 'w') as out_fasta:
        for record in SeqIO.parse(input_fasta, "fasta"):
            shuffled_seq = list(record.seq)
            random.shuffle(shuffled_seq)
            shuffled_seq = ''.join(shuffled_seq)
            out_fasta.write(f">{record.id}\n{shuffled_seq}\n")
    print(f"Shuffled sequences saved to {output_fasta}")





# Functions to convert the BLAST output to other formats - BED and interact

import pandas as pd

# Modify hit file so it corresponds to gene coordinates
def modify_link_data(link_data, exon_bed, intron_bed, output_link, output_seq):
    """
    Optimized version of the modify_link_data function.
    
    Parameters:
        link_data (str): Path to the tab-separated BLAST link data file.
        exon_bed (str): Path to the exon BED file.
        intron_bed (str): Path to the intron BED file.
        output_link (str): Output path for the modified link data.
    """
    # Read input files
    link_df = pd.read_csv(link_data, sep='\t')
    bed_colnames = ["chrom", "start", "end", "name", "score", "strand"]
    exon_df = pd.read_csv(exon_bed, sep='\t', header=None, names=bed_colnames)
    intron_df = pd.read_csv(intron_bed, sep='\t', header=None, names=bed_colnames)

    # Create dictionaries for fast lookup by 'name'
    exon_dict = exon_df.set_index("name").to_dict(orient="index")
    intron_dict = intron_df.set_index("name").to_dict(orient="index")

    # Prepare list to hold output rows
    modified_rows = []
    sequence_rows = []

    for i, link in enumerate(link_df.itertuples(index=False), 1):
        # Look up exon and intron data
        exon = exon_dict.get(link.qseqid)
        intron = intron_dict.get(link.sseqid)
        if exon is None or intron is None:
            continue  # Skip if data is missing

        # Construct modified BED-formated row
        # ! in BLAST hits, query = exon sequence, subject = intron sequence
        # ! in BED format, source = exon ranges, target = intron ranges
        
        # - modify fields dependent on the hit orientation
        if link.sstrand == 'plus':
            link_orientation = "+"
            subject_start = link.sstart
            subject_end = link.send
        else:
            link_orientation = "-"
            subject_start = link.send
            subject_end = link.sstart
        
        # - modify fields dependent on the gene orientation            
        if exon['strand'] == '+':
            source_start = exon['start'] + link.qstart - 1
            source_end = exon['start'] + link.qend
            target_start = intron['start'] + subject_start - 1
            target_end = intron['start'] + subject_end
        else:
            source_start = exon['end'] - link.qend + 1
            source_end = exon['end'] - link.qstart
            target_start = intron['end'] - subject_end + 1
            target_end = intron['end'] - subject_start
            
         # Strict BED validity check
        if source_start >= source_end:
            raise ValueError(
                f"[ERROR] Invalid source coordinates in source:\n {link.qseqid}: {source_start}, {source_end}, {exon['strand']}, {link.sstrand} — Aborting."
            )
        if target_start >= target_end:
            raise ValueError(
                f"[ERROR] Invalid target coordinates in target:\n {link.qseqid}: {target_start}, {target_end}, {exon['strand']}, {link.sstrand} — Aborting."
            )
        
        row = [
                exon['chrom'],
                source_start,
                source_end,
                link.qseqid,
                exon['strand'],
                intron['chrom'],
                target_start,
                target_end,
                link.sseqid,
                link_orientation,
                link.length,
                link.pident,
                link.bitscore,
                link.qseqid.split(':')[0].split('-')[1],
                f"interact_{i}"
            ]
        modified_rows.append(row)
        
        # Contruct row for sequence file (tsv format)
        row_seq = [
            f"interact_{i}",
            link.sseq,
            link.qseq
        ]
        sequence_rows.append(row_seq)

    # Create DataFrame and save
    # - BED file
    colnames = [
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "sourceStrand",
        "targetChrom", "targetStart", "targetEnd", "targetName", "targetStrand",
        "length", "pident", "bitscore", "gene", "interact_ID"
    ]
    modified_df = pd.DataFrame(modified_rows, columns=colnames)
    modified_df.to_csv(output_link, sep='\t', header=False, index=False)
    print(f"Modified link data saved to {output_link}")
    
    # - sequence file
    sequence_df = pd.DataFrame(sequence_rows, columns=["interact_ID", "sourceSeq", "targetSeq"])
    sequence_df.to_csv(output_seq, sep='\t', index=False)
    print(f"Sequences saved to {output_seq}")

def modify_shuffled_link_data(link_data, exon_bed, output_link, output_seq):
    """
    Modify link data from BLAST output.
    Compared to 'modify_link_data' this function identifies only source exons and bitscore, length, and pident
    
    Parameters:
        link_data (str): Path to the tab-separated BLAST link data file.
        exon_bed (str): Path to the exon BED file.
        output_link (str): Output path for the modified link data.
    """
    # Read input files
    link_df = pd.read_csv(link_data, sep='\t')
    bed_colnames = ["chrom", "start", "end", "name", "score", "strand"]
    exon_df = pd.read_csv(exon_bed, sep='\t', header=None, names=bed_colnames)

    # Create dictionaries for fast lookup by 'name'
    exon_dict = exon_df.set_index("name").to_dict(orient="index")

    # Prepare list to hold output rows
    modified_rows = []
    sequence_rows = []

    for i, link in enumerate(link_df.itertuples(index=False), 1):
        # Look up exon and intron data
        exon = exon_dict.get(link.qseqid)
        if exon is None:
            continue  # Skip if data is missing

        # Construct modified BED-formated row
        # ! in BLAST hits, query = exon sequence, subject = intron sequence
        # ! in BED format, source = exon ranges, target = intron ranges
        
        # - modify fields dependent on the hit orientation
        if link.sstrand == 'plus':
            link_orientation = "+"
            subject_start = link.sstart
            subject_end = link.send
        else:
            link_orientation = "-"
            subject_start = link.send
            subject_end = link.sstart
        
        # - modify fields dependent on the gene orientation            
        if exon['strand'] == '+':
            source_start = exon['start'] + link.qstart - 1
            source_end = exon['start'] + link.qend
        else:
            source_start = exon['end'] - link.qend + 1
            source_end = exon['end'] - link.qstart
            
        # Strict BED validity check
        if source_start >= source_end:
            raise ValueError(
                f"[ERROR] Invalid source coordinates in source:\n {link.qseqid}: {source_start}, {source_end}, {exon['strand']}, {link.sstrand} — Aborting."
            )
        
        row = [
                exon['chrom'],
                source_start,
                source_end,
                link.qseqid,
                link.bitscore,
                exon['strand'],
                link.length,
                link.pident,
                link.qseqid.split(':')[0].split('-')[1]
            ]
        modified_rows.append(row)
        
        # Contruct row for sequence file (tsv format)
        row_seq = [
            f"interact_{i}",
            link.sseq,
            link.qseq
        ]
        sequence_rows.append(row_seq)

    # Create DataFrame and save
    # - BED file
    colnames = [
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "bitscore", "sourceStrand", # BED-formatted part
        "length", "pident", "gene" # additional information
    ]
    modified_df = pd.DataFrame(modified_rows, columns=colnames)
    modified_df.to_csv(output_link, sep='\t', header=False, index=False)
    print(f"Modified link data saved to {output_link}")
    
    # - sequence file
    sequence_df = pd.DataFrame(sequence_rows, columns=["interact_ID", "sourceSeq", "targetSeq"])
    sequence_df.to_csv(output_seq, sep='\t', index=False)
    print(f"Sequences saved to {output_seq}")

def convert_bed_to_interact(input_file, output_file, interact_name, bitscore_threshold=42, length_threshold=0, pident_threshold=0):
    """
    Convert a BED-like file into UCSC interact track format using length, pident, and bitscore thresholds.

    Parameters:
        input_file (str): Input tab-delimited file path.
        output_file (str): Output interact file path.
        interact_name (str): Name of the UCSC interact track.
        bitscore_threshold (int): Minimum bitscore.
        length_threshold (int): Minimum alignment length.
        pident_threshold (float): Minimum percent identity.
    """
    column_names = [
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "sourceStrand",
        "targetChrom", "targetStart", "targetEnd", "targetName", "targetStrand",
        "length", "pident", "bitscore", "gene", "interact_ID"
    ]
    df = pd.read_csv(input_file, sep="\t", header=0, names=column_names)

    # Determine which rows pass all thresholds
    passing = (
        (df["bitscore"] > bitscore_threshold) &
        (df["length"] > length_threshold) &
        (df["pident"] > pident_threshold)
    )

    # Assign color based on all thresholds
    df["color"] = passing.map(lambda passed: "#016117" if passed else "#bbf9fa")

    # Create score as "length,pident,bitscore"
    #df["score"] = df.apply(lambda row: f"{int(row['length'])},{int(row['pident'])},{int(row['bitscore'])}", axis=1)
    df["score"] = df.apply(lambda row: f"{int(row['bitscore'])}", axis=1)

    # Construct UCSC interact columns
    df_interact = df[["sourceChrom", "sourceStart", "sourceEnd"]].copy()
    df_interact.insert(3, "name", ".")
    df_interact.insert(4, "score", df["score"])
    df_interact.insert(5, "value", "0")
    df_interact.insert(6, "exp", ".")
    df_interact.insert(7, "color", df["color"])

    df_interact2 = df[[
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "sourceStrand",
        "targetChrom", "targetStart", "targetEnd", "targetName", "targetStrand"
    ]]
    df_interact = pd.concat([df_interact, df_interact2], axis=1)

    # Write full file
    with open(output_file, "w") as f:
        f.write(f'track type=interact name={interact_name} description="exon copies in introns" maxHeightPixels=200:100:50 visibility=full\n')
        df_interact.to_csv(f, sep="\t", index=False, header=False)

    # Write filtered file (passes all thresholds)
    selected_output_file = output_file.replace(".interact", "_select.interact")
    df_selected = df[passing]
    df_selected_interact = df_selected[["sourceChrom", "sourceStart", "sourceEnd"]].copy()
    df_selected_interact.insert(3, "name", ".")
    df_selected_interact.insert(4, "score", df_selected["score"])
    df_selected_interact.insert(5, "value", "0")
    df_selected_interact.insert(6, "exp", ".")
    df_selected_interact.insert(7, "color", "#016117")

    df_selected_interact2 = df_selected[[
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "sourceStrand",
        "targetChrom", "targetStart", "targetEnd", "targetName", "targetStrand"
    ]]
    df_selected_interact = pd.concat([df_selected_interact, df_selected_interact2], axis=1)

    with open(selected_output_file, "w") as f:
        f.write(
            f'track type=interact name={interact_name}_selected '
            f'description="exon copies in introns with thresholds length > {length_threshold}, '
            f'pident > {pident_threshold}, bitscore > {bitscore_threshold}" '
            f'maxHeightPixels=200:100:50 visibility=full\n'
        )
        df_selected_interact.to_csv(f, sep="\t", index=False, header=False)

def get_max_shuffle_bitscore(shuffle_hit_file):
    """
    Load a BED-like file with a 'bitscore' column and return the maximum bitscore value.
    
    Parameters:
        shuffle_hit_file (str): Path to the shuffled hit file (tab-separated).
    
    Returns:
        float: The maximum bitscore value.
    
    if the column names need to be specified:
    column_names = [
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "sourceStrand",
        "targetChrom", "targetStart", "targetEnd", "targetName", "targetStrand",
        "length", "pident", "bitscore", "gene", "interact_ID"
    ]
    """
    
    df = pd.read_csv(shuffle_hit_file, sep="\t", header=0,
                    # names=column_names
                    )
    max_score = df["bitscore"].max()
    return max_score





# Calculations on bed output:

# merge source (exon) ranges
# produces: score-filtered infile as DataFrame and merged ranges
def merge_exon_sources(infile, bitscore_threshold=0):
    # Column names from original BED-like file
    colnames = [
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "sourceStrand",
        "targetChrom", "targetStart", "targetEnd", "targetName", "targetStrand",
        "length", "pident", "bitscore", "gene", "interact_ID"
    ]
    df = pd.read_csv(infile, sep='\t', names=colnames, header=0)

    # Filter on bitscore and prepare for pybedtools
    filtered = df[df["bitscore"] > bitscore_threshold]
    bed_lines = filtered[["sourceChrom", "sourceStart", "sourceEnd", "sourceName", "interact_ID", "sourceStrand"]]
    bed_lines = bed_lines.astype(str)
    bedtool_input = bed_lines.apply(lambda row: "\t".join(row), axis=1)

    with tempfile.NamedTemporaryFile(delete=False, mode="w") as temp:
        temp.writelines(f"{line}\n" for line in bedtool_input)
        temp.flush()
        temp_path = temp.name

    # creating the tsv file where first 6 fields form the BED-formatted range 
    bed = BedTool(temp_path)
    merged = bed.sort().merge(c=[4, 5, 6, 5], o=["distinct", "count_distinct", "first", "distinct"])
    os.remove(temp_path)

    merged_df = merged.to_dataframe(names=[
        "chrom", "start", "end", "sourceNames", "hit_count", "strand", "interact_IDs"
    ])
    return filtered, merged_df


def remove_multi_target_interactions(infile, outfile):
    # Column names expected in the input file
    colnames = [
        "sourceChrom", "sourceStart", "sourceEnd", "sourceName", "sourceStrand",
        "targetChrom", "targetStart", "targetEnd", "targetName", "targetStrand",
        "length", "pident", "bitscore", "gene", "interact_ID"
    ]
    
    # Load the input DataFrame
    df = pd.read_csv(infile, sep="\t", names=colnames, header=0)
    
    # Create BED-like lines from target region fields
    bed_fields = df[["targetChrom", "targetStart", "targetEnd", "targetName", "interact_ID", "targetStrand"]].astype(str)
    bed_lines = bed_fields.apply(lambda row: "\t".join(row), axis=1).tolist()

    # Write to a temporary BED file for pybedtools
    with tempfile.NamedTemporaryFile(delete=False, mode='w') as temp:
        for line in bed_lines:
            temp.write(line + "\n")
        temp.flush()
        temp_path = temp.name

    # Use pybedtools to merge and collect distinct interact_IDs
    bed = BedTool(temp_path)
    merged = bed.sort().merge(c=5, o="distinct")

    # Clean up the temp file
    os.remove(temp_path)

    # Convert merged result to DataFrame
    merged_df = merged.to_dataframe(names=["chrom", "start", "end", "interact_IDs"])
    
    # Identify multi-ID rows
    merged_df["ID_count"] = merged_df["interact_IDs"].str.split(",").apply(len)
    multi_IDs = set()
    for ids in merged_df[merged_df["ID_count"] > 1]["interact_IDs"]:
        multi_IDs.update(ids.split(","))

    # Filter out rows from the original DataFrame that are in multi_IDs
    filtered_df = df[~df["interact_ID"].isin(multi_IDs)].copy()
    
    # - write the cleaned DataFrame to a temporary file
    filtered_df.to_csv(outfile, sep="\t", index=False)
    
    print(f"[✓] Multihits filtered, output saved to {outfile}")

# calculate distance statistics on intron hits (targets) grouped by source ranges
def annotate_hits(original_df, outfile):
    
    filter_df, merged_exons = merge_exon_sources(original_df, bitscore_threshold=0)
    
    annotations = []

    for _, exon in merged_exons.iterrows():
        exon_start, exon_end, exon_strand = exon['start'], exon['end'], exon['strand']
        sourceNames = exon['sourceNames'].split(",")
        hit_IDs = exon['interact_IDs'].split(",")

        exon_entry = {
            "chrom": exon['chrom'],
            "start": exon_start,
            "end": exon_end,
            "sourceNames": exon['sourceNames'],
            "hit_count": exon['hit_count'],
            "strand": exon_strand,
            "interact_IDs": exon['interact_IDs'],
            
        }

        hit_ranges = []

        for hit_id in hit_IDs:
            hit_data = filter_df[filter_df["interact_ID"] == hit_id]
            if hit_data.empty:
                continue
            hit = hit_data.iloc[0]
            
            # distance of the hit range to exon source
            # stream orientation (up | down)
            if hit['targetStart'] > exon_start:
                # - distance
                dist_to_exon = abs(hit['targetStart'] - exon_end)
                # - stream position
                if exon_strand == "+":
                    stream_position = "down"
                else:
                    stream_position = "up"
            else:
                # distance
                dist_to_exon = abs(hit['targetEnd'] - exon_start)
                # stream position
                if exon_strand == "+":
                    stream_position = "up"
                else:
                    stream_position = "down"
                    
            # get names of exons surrounding the target intron
            # - mark the interaction as proximal (copy in neighbouring intron) or distal
            hit_name_core = hit['targetName'].split(":")[1].split("-")
            source_cores = []
            
            for source_name in sourceNames:
                source_cores = source_name.split(":")[1]
            
            if any(source_cores in hit_name_core for source_core in source_cores):
                hit_type = "proximal"
            else:
                hit_type = "distal"

            # join the ranges
            hit_ranges.append({
                "targetChrom": hit['targetChrom'],
                "targetStart": hit['targetStart'],
                "targetEnd": hit['targetEnd'],
                "gene": hit['gene'],
                "interact_ID": hit_id,
                "length": hit['length'],
                "pident": hit['pident'],
                "bitscore": hit['bitscore'],
                "distance_to_exon": dist_to_exon,
                "hit_type": hit_type,
                "stream_position": stream_position
            })
        

        # Sort hits by targetStart and calculate inter-hit distances
        hit_ranges_sorted = sorted(hit_ranges, key=lambda x: x['targetStart'])
        distances_to_next = []
        for i in range(len(hit_ranges_sorted) - 1):
            dist = hit_ranges_sorted[i + 1]['targetStart'] - hit_ranges_sorted[i]['targetEnd']
            distances_to_next.append(dist)
        #distances_to_next.append("NA")

        # Collect summary data
        exon_entry["gene"] = ",".join({str(h["gene"]) for h in hit_ranges})
        exon_entry["length"] = ",".join([str(h["length"]) for h in hit_ranges])
        exon_entry["pident"] = ",".join([str(h["pident"]) for h in hit_ranges])
        exon_entry["bitscore"] = ",".join([str(h["bitscore"]) for h in hit_ranges])
        exon_entry["target_dist"] = ",".join([str(h["distance_to_exon"]) for h in hit_ranges])
        exon_entry["distances_to_next"] = ",".join(map(str, distances_to_next))
        exon_entry["hit_types"] = ",".join([h["hit_type"] for h in hit_ranges])
        exon_entry["stream_position"] = ",".join([h["stream_position"] for h in hit_ranges])
        annotations.append(exon_entry)
    
    annotations_df = pd.DataFrame(annotations)
    
    annotations_df.to_csv(outfile, sep="\t", index=False)
    
    print(f"[✓] Exon sources annotated, output saved to {outfile}")


# create gene ranges that contain detected intronic copies of exon sequences
def create_gene_report(gene_annotation, annotated_df_path, output_file):
    """
    Create gene-level summary of exon interactions by intersecting source-exon regions with gene annotations.
    the shell code for this procedure woul be:
    cut -f1,2,3,4,5,6 ${annotated_df} | bedtools intersect -wb -b ${gene_annotation} -a stdin | awk 'BEGIN{OFS="\t"} {print $7,$8,$9,$10,$5,$12}' | bedtools merge -i stdin -c 4,4,5,6 -o distinct,count,sum,distinct > exon_stutter_genes_file
    
    Parameters:
        gene_annotation (str): Path to gene annotation BED file.
        annotated_df_path (str): Path to annotated BED-like TSV file.
        output_file (str): Path to write merged gene-level BED report.
    """

    # Load annotated_df and extract the first 6 columns (BED format)
    annotated_df = pd.read_csv(annotated_df_path, sep="\t", header=0)
    bed_df = annotated_df.iloc[:, :6]  # chrom, start, end, name, strand, interact_ID
    bed_df = bed_df.astype(str)

    # Write BED-formatted exons to temp file
    with tempfile.NamedTemporaryFile(mode="w", delete=False) as temp_bed:
        bed_df.to_csv(temp_bed.name, sep="\t", index=False, header=False)
        exon_bed = BedTool(temp_bed.name)

    # Intersect exons with genes
    gene_bed = BedTool(gene_annotation)
    intersection = exon_bed.intersect(gene_bed, wb=True)

    # Extract and reformat: gene chrom/start/end/name, exon strand, interact_ID (columns 7–12)
    intersect_df = intersection.to_dataframe(names=[
        "chrom", "start", "end", "name", "strand", "interact_ID",  # exon fields
        "geneChrom", "geneStart", "geneEnd", "geneName", "geneScore", "geneStrand"  # gene fields
    ])

    # Rearrange to: gene fields + exon strand + interact_ID
    collapsed = intersect_df[[
        "geneChrom", "geneStart", "geneEnd", "geneName", "strand", "interact_ID"
    ]]
    collapsed = collapsed.astype(str)

    # Write to temp file for final merging
    with tempfile.NamedTemporaryFile(mode="w", delete=False) as temp_merge:
        collapsed.to_csv(temp_merge.name, sep="\t", index=False, header=False)
        collapsed_bed = BedTool(temp_merge.name)

    # Merge by gene and summarize fields
    merged = collapsed_bed.sort().merge(
        c=[4, 4, 5, 6],
        o=["distinct", "count", "sum", "distinct"]
    )

    # Save final result
    merged.saveas(output_file)
    print(f"[✓] Gene-level interaction report saved to: {output_file}")

    # Clean up temp files
    os.remove(temp_bed.name)
    os.remove(temp_merge.name)

