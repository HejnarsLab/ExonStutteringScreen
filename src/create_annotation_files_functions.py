#!/usr/bin/env python

import os
import pandas as pd
import pybedtools
from pybedtools import BedTool
from collections import defaultdict
from Bio import SeqIO


# Generate gene, exon and intron annotations and fasta files
def generate_exon_intron_annotation(assembly_fasta, annotation_gtf, output_dir, gene_value, exon_length_threshold=1, intron_length_threshold=10):
    """
    Generate exon and intron BED and FASTA files from an assembly FASTA and annotation GTF.

    Parameters:
    assembly_fasta (str): Path to the genome assembly FASTA file.
    annotation_gtf (str): Path to the annotation GTF file.
    exon_length_threshold (int): Minimum exon length to include in the output.
    intron_length_threshold (int): Minimum intron length to include in the output.

    Returns:
    None
    """
    # Extract the assembly name
    assembly_name = os.path.basename(assembly_fasta).split('.')[0]

    # Prepare output filenames
    gene_bed_file = f"{output_dir}/gene.bed"
    exon_bed_file = f"{output_dir}/exon.bed"
    intron_bed_file = f"{output_dir}/intron.bed"
    exon_fasta_file = f"{output_dir}/exon.fasta"
    intron_fasta_file = f"{output_dir}/intron.fasta"

    # Open the GTF file and extract gene and exon ranges
    gene_ranges = []
    exon_ranges = []
    intron_ranges = []
    genes = defaultdict(list)

    with open(annotation_gtf, "r") as gtf:
        for line in gtf:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            # - extract gene ranges
            if fields[2] == gene_value:
                chrom = fields[0]
                start = int(fields[3])
                end = int(fields[4])
                strand = fields[6]
                attributes = fields[8]

                # Extract relevant attributes = gene_id
                gene_id = attributes.split('gene_id "')[1].split('"')[0]

                # Create BED6 entry for gene
                gene_ranges.append((chrom, start, end, gene_id, ".", strand))

            # - extract exon ranges
            if fields[2] == "exon":
                chrom = fields[0]
                start = int(fields[3])
                end = int(fields[4])
                strand = fields[6]
                attributes = fields[8]

                # Extract relevant attributes
                gene_id = attributes.split('gene_id "')[1].split('"')[0]
                transcript_id = attributes.split('transcript_id "')[1].split('"')[0]
                exon_id = attributes.split('exon_id "')[1].split('"')[0]

                # Calculate exon length and apply threshold
                exon_length = end - start
                if exon_length >= exon_length_threshold:
                    # Create BED6 entry for exon
                    name = f"{assembly_name}-{gene_id}:{exon_id}"
                    exon_ranges.append((chrom, start, end, name, ".", strand))

                    # Group exons by gene_id for intron calculation
                    genes[gene_id].append((chrom, start, end, exon_id, strand))

    # Write genes to BED file
    with open(gene_bed_file, "w") as gene_bed:
        for gene in gene_ranges:
            gene_bed.write("\t".join(map(str, gene)) + "\n")

    print(f"Gene BED generated:\n- {gene_bed_file}")

    # Write exons to BED file
    with open(exon_bed_file, "w") as exon_bed:
        for exon in exon_ranges:
            exon_bed.write("\t".join(map(str, exon)) + "\n")

    # Identify intron ranges for each gene
    for gene_id, exons in genes.items():
        # Sort exons by start coordinate
        exons = sorted(exons, key=lambda x: x[1])

        # Iterate over adjacent exons to define introns
        for i in range(len(exons) - 1):
            chrom, exon1_start, exon1_end, exon1_id, strand = exons[i]
            _, exon2_start, exon2_end, exon2_id, _ = exons[i + 1]

            intron_start = exon1_end
            intron_end = exon2_start
            intron_length = intron_end - intron_start

            # Only include introns longer than the length threshold
            if intron_length >= intron_length_threshold:
                name = f"{assembly_name}-{gene_id}:{exon1_id}-{exon2_id}"

                # Create BED6 entry for intron
                intron_ranges.append((chrom, intron_start, intron_end, name, ".", strand))

    # Write introns to BED file
    with open(intron_bed_file, "w") as intron_bed:
        for intron in intron_ranges:
            intron_bed.write("\t".join(map(str, intron)) + "\n")

    # Convert BED files to FASTA using pybedtools
    exon_bedtool = BedTool(exon_bed_file)
    intron_bedtool = BedTool(intron_bed_file)

    # Generate FASTA files
    exon_bedtool.sequence(fi=assembly_fasta, s=True, nameOnly=True, fo=exon_fasta_file)
    intron_bedtool.sequence(fi=assembly_fasta, s=True, nameOnly=True, fo=intron_fasta_file)

    # Remove strand sign from sequence names in FASTA files
    def clean_fasta_headers(fasta_file):
        records = []
        for record in SeqIO.parse(fasta_file, "fasta"):
            record.id = record.id.split('(')[0]  # Remove strand sign (e.g., "(+)")
            record.description = ""  # Clear description
            records.append(record)
        with open(fasta_file, "w") as output_handle:
            SeqIO.write(records, output_handle, "fasta")

    clean_fasta_headers(exon_fasta_file)
    clean_fasta_headers(intron_fasta_file)

    print(f"Exon and intron FASTA files generated:\n- {exon_fasta_file}\n- {intron_fasta_file}")

# Generate repeat annotations from RepeatMasker (rmsk) and TandemRepeatFinder (trf)
def generate_repeat_annotation(rmsk_file, trf_file, output_dir):
    """
    Generates BED annotations for RepeatMasker and TandemRepeatFinder outputs.
    output identical to the shell code create_repeat_files.sh

    Parameters:
        rmsk_file (str): Path to RepeatMasker .out file.
        trf_file (str): Path to TRF simpleRepeat.txt file.
        output_dir (str): Path to output directory.
    """

    # 1. RepeatMasker: skip 4 header lines, extract columns to BED
    rmsk_df = pd.read_csv(rmsk_file, sep='\s+', skiprows=4, header=None, engine='python')
    rmsk_df_bed = rmsk_df[[4, 5, 6, 9, 10, 8]]  # $5,$6,$7,$10,$11,$9 (0-based)
    rmsk_df_bed.columns = ['chrom', 'start', 'end', 'name', 'family', 'strand']
    rmsk_bed_path = os.path.join(output_dir, "rmsk.bed")
    rmsk_df_bed.to_csv(rmsk_bed_path, sep="\t", index=False, header=False)

    # 2. Simple repeats from RepeatMasker
    rmsk_simple_df = rmsk_df_bed[rmsk_df_bed["family"] == "Simple_repeat"]
    rmsk_simple_path = os.path.join(output_dir, "rmsk_simple.bed")
    rmsk_simple_df.to_csv(rmsk_simple_path, sep="\t", index=False, header=False)

    # 3. All but simple and low complexity
    rmsk_not_simple_df = rmsk_df_bed[~rmsk_df_bed["family"].isin(["Simple_repeat", "Low_complexity"])]
    rmsk_not_simple_path = os.path.join(output_dir, "rmsk_not-simple.bed")
    rmsk_not_simple_df.to_csv(rmsk_not_simple_path, sep="\t", index=False, header=False)

    # 4. Simpler RepeatMasker BED for combination
    simple_rmsk_combined_df = rmsk_simple_df[['chrom', 'start', 'end', 'name']].copy()
    simple_rmsk_combined_df["source"] = "rmsk"
    simple_rmsk_combined_df["strand"] = rmsk_simple_df["strand"]
    simple_rmsk_combined_df = simple_rmsk_combined_df.sort_values(by=["chrom", "start"])
    simple_repeat_rmsk_path = os.path.join(output_dir, "simple_repeat_rmsk.bed")
    simple_rmsk_combined_df.to_csv(simple_repeat_rmsk_path, sep="\t", index=False, header=False)

    # 5. Tandem Repeat Finder to BED
    trf_df = pd.read_csv(trf_file, sep="\t", header=None)
    trf_bed = trf_df[[0, 1, 2, 3, 4]].copy()
    trf_bed["strand"] = "."
    trf_bed.columns = ["chrom", "start", "end", "name", "score", "strand"]
    trf_bed_path = os.path.join(output_dir, "trf_simple.bed")
    trf_bed.to_csv(trf_bed_path, sep="\t", index=False, header=False)

    # 6. Merge TRF BED with bedtools-like behavior
    merged_trf = BedTool(trf_bed_path).sort().merge(c=4, o="distinct")
    merged_df = merged_trf.to_dataframe(names=["chrom", "start", "end", "name"])
    merged_df["source"] = "trf"
    merged_df["strand"] = "."
    simple_repeat_trf_path = os.path.join(output_dir, "simple_repeat_trf.bed")
    merged_df.to_csv(simple_repeat_trf_path, sep="\t", index=False, header=False)

    # 7. Combine RepeatMasker and TRF repeats
    combined_path = os.path.join(output_dir, "simple_repeat_combined.bed")
    combined_df = pd.concat([
        pd.read_csv(simple_repeat_rmsk_path, sep="\t", header=None),
        pd.read_csv(simple_repeat_trf_path, sep="\t", header=None)
    ], ignore_index=True)
    combined_df = combined_df.sort_values(by=[0, 1])
    combined_df.to_csv(combined_path, sep="\t", index=False, header=False)

    print(f"[✓] All repeat annotations saved to: {output_dir}")

# perform negative selection of exons overlapping
def negative_range_selection(ranges_of_interest, blacklist_range_file, output_dir, output_filename):
    """
    Remove genomic ranges that overlap with a blacklist (exclusion) BED file using pybedtools.
    simila to shell: bedtools intersect -v -a ${ranges_of_interest} -b ${blacklist_range_file} > ${output_dir}/${output_filename}

    Parameters:
        ranges_of_interest (str): Path to BED file containing ranges of interest (input A).
        blacklist_range_file (str): Path to BED file with blacklist/exclusion regions (input B).
        output_dir (str): Path to the output directory.
        output_filename (str): Name of the output file (non-overlapping A ranges).
    """
    os.makedirs(output_dir, exist_ok=True)
    output_path = os.path.join(output_dir, output_filename)

    # Use pybedtools to subtract overlapping regions
    a = BedTool(ranges_of_interest)
    b = BedTool(blacklist_range_file)
    result = a.intersect(b, v=True)

    result.saveas(output_path)
    print(f"[✓] Non-overlapping ranges saved to: {output_path}")

