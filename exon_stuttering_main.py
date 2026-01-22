# main.py

import argparse
import os
import subprocess
import pandas as pd
import tempfile
from tempfile import NamedTemporaryFile
from pybedtools import BedTool

from src.config_loader import load_config
from src.exon_stuttering_functions import (
    get_gene_list, #
    run_blastn, #
    search_exon_seq,
    search_exon_seq_shuffled,
    shuffle_fasta_sequences,
    modify_link_data,
    modify_shuffled_link_data,
    convert_bed_to_interact,
    get_max_shuffle_bitscore,
    merge_exon_sources,
    remove_multi_target_interactions,
    annotate_hits,
    create_gene_report
)

def main(dataset_name):
    # Load configuration
    config = load_config(dataset_name)

    # Create necessary directories
    os.makedirs(config['output_dir'], exist_ok=True)

    # Extract paths from config
    # - input files
    gene_value = config['gene_value']
    gene_file = config['gene_file']
    exon_bed = config['exon_bed']
    intron_bed = config['intron_bed']
    exon_fasta = config['exon_fasta']
    intron_fasta = config['intron_fasta']
    my_chrom = config['my_chrom']
    my_range = config['my_range']
    # - created files -> inputs
    shuffle_intron_fasta = config['shuffle_intron_fasta']
    gene_list_file = config['gene_list_file']
    gene_range_file = config['gene_range_file']
    # - hits and summaries
    summary_file = config['summary_file']
    shuffle_summary_file = config['shuffle_summary_file']
    hit_file = config['hit_file']
    shuffle_hit_file = config['shuffle_hit_file']
    # - output bed files
    out_hit_bed = config['out_hit_bed']
    out_seq = config['out_seq']
    out_hit_bed_shuffle = config['out_hit_bed_shuffle']
    out_seq_shuffle = config['out_seq_shuffle']
    # - interact file descriptions
    interact_name = config['interact_name']
    interact_file = config['interact_file']
    # - filtered, groupped, annotated
    filtered_hits_path = config['filtered_hits_path']
    annotated_df_path = config['annotated_df_path']
    gene_stutter_path = config['gene_stutter_path']

    # Step 1: Extract genes in the desired range
    print("Extracting gene list...")
    get_gene_list(
        annotation_file=gene_file,
        gene_value = gene_value,
        gene_list_file=gene_list_file,
        gene_range_file=gene_range_file,
        select_chrom=my_chrom,
        select_range=my_range
    )

    # Step 2: Run BLAST search on original intron sequences
    print("Running BLAST search on original sequences...")
    search_exon_seq(
        gene_list_file=gene_list_file,
        intron_fasta=intron_fasta,
        exon_fasta=exon_fasta,
        hit_file=hit_file,
        summary_file=summary_file
    )

    # Step 3: Shuffle intron sequences for control
    # get only exon names and bitscore - use only bitscore later for hit filtering
    print("Shuffling intron sequences...")
    shuffle_fasta_sequences(
        input_fasta=intron_fasta,
        output_fasta=shuffle_intron_fasta
    )

    # Step 4: Run BLAST search on shuffled intron sequences
    # optional, but good for bitscore threshold estimation
    print("Running BLAST search on shuffled sequences...")
    search_exon_seq_shuffled(
        gene_list_file=gene_list_file,
        intron_fasta=shuffle_intron_fasta,
        exon_fasta=exon_fasta,
        hit_file=shuffle_hit_file,
        summary_file=shuffle_summary_file
    )
    
    # Step 5: Modify the interaction file
    print("Conversion of hits to BED...")
    modify_link_data(
        link_data=hit_file,
        exon_bed=exon_bed,
        intron_bed=intron_bed,
        output_link=out_hit_bed,
        output_seq=out_seq
    )
    
    # Step 6: Remove multi-target interactions and get the cleaned DataFrame
    remove_multi_target_interactions(
        infile=out_hit_bed,
        outfile=filtered_hits_path
    )
    
    # Step 7: Convert link bed file to interact file
    # select data according to maximum bitscore present in the shuffled control
    # enter max bitscore manually or
    # run get_max_shuffle_bitscore if max bitscore should be calculated from shuffled control
    max_shuffle_bitscore = 42 # 42 was max bitscore from shuffled control in original huxu screen
    # max_shuffle_bitscore = get_max_shuffle_bitscore(shuffle_hit_file=shuffle_hit_file)
    print("Conversion of BED to interact...")
    print(f"Selecting hits where bitscore > {max_shuffle_bitscore}")
    convert_bed_to_interact(
        input_file=filtered_hits_path,
        output_file=interact_file,
        interact_name=interact_name,
        bitscore_threshold=max_shuffle_bitscore,
        length_threshold=0,
        pident_threshold=0
    )
    
    # Step 8: calculate distances and other stats
    annotate_hits(
        filtered_hits_path,
        annotated_df_path
        )
    
    # step 9: create gene range file with exon stuttering stats
    create_gene_report(
        gene_annotation=gene_range_file,
        annotated_df_path=annotated_df_path,
        output_file=gene_stutter_path
    )

    print("All steps completed successfully.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run annotation pipeline for a dataset.")
    parser.add_argument("dataset", help="Dataset name (e.g., huxu)")
    args = parser.parse_args()

    main(args.dataset)

