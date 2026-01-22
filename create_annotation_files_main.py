# main.py

import argparse
from src.config_loader import load_config
from src.create_annotation_files_functions import (
    generate_exon_intron_annotation,
    generate_repeat_annotation,
    negative_range_selection
)

def main(dataset_name):
    # Load resolved config
    config = load_config(dataset_name)

    print(f"Running pipeline for dataset: {dataset_name}")
    print(f"Assembly FASTA:       {config['assembly_fasta']}")
    print(f"Gene annotation GTF:  {config['gene_file']}")
    print(f"RepeatMasker:         {config['rmsk_file']}")
    print(f"Tandem Repeat Finder: {config['trf_file']}")
    print(f"Output file:          {config['output_dir']}/{config['output_filename']}\n")

    # === Step 1: Create gene-related annotations
    generate_exon_intron_annotation(
        config["assembly_fasta"],
        config["gene_file"],
        config["gene_dir"],
        gene_value=config['gene_value']
    )

    # === Step 2: Create repeat annotations
    generate_repeat_annotation(
        config["rmsk_file"],
        config["trf_file"],
        config["rep_dir"]
    )

    # === Step 3: Select exons not overlapping repetitive elements
    negative_range_selection(
        config["exon_file"],
        config["rep_file"],
        config["output_dir"],
        config["output_filename"]
    )

    print("Processing complete.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run annotation pipeline for a dataset.")
    parser.add_argument("dataset", help="Dataset name (e.g., huxu)")
    args = parser.parse_args()

    main(args.dataset)

