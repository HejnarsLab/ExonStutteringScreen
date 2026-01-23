# Exon Stuttering Screen

## 1. General Description

This repository provides a Python-based bioinformatics pipeline for detecting **exon sequence copies ("exon stuttering") within introns** of genes. The workflow integrates genome annotation processing, repeat annotation, BLAST-based sequence similarity searches, and downstream filtering and annotation to identify and characterize exon-derived sequences embedded in intronic regions.

**Important note:** This pipeline was developed for and tested on the *chicken Huxu genome assembly* (**GGswu, GCA_024206055.2**). While the code is designed to be modular and configurable, applying it to other genome assemblies or species may require adjustments to configuration files, annotation parsing, thresholds, or preprocessing steps.

The pipeline is dataset-driven: all paths and parameters are defined in YAML configuration files, enabling reproducible analyses across multiple genomes or assemblies. Outputs are generated in standard genomics formats (BED, FASTA, TSV, UCSC interact), making the results directly usable for downstream analysis and genome browser visualization.

---


## 2. Reference

If you use this code in your research, please cite:

**Decoding the avian missing gene mystery: dot chromosomes unmask extensive gene loss and novel genetic instability**
*Tomáš Hron, Dalibor Miklík, Jan Pačes, Petr Pajer, Vladimír Pečenka, Jiří Hejnar, Jiří Nehyba, Daniel Elleder*
bioRxiv 2025.09.16.676548; doi: https://doi.org/10.1101/2025.09.16.676548 



---

## 3. Prerequisites & Installation

### Software Requirements

The pipeline is designed to run in a **Conda environment** and depends on both Python libraries and external bioinformatics tools.

Key requirements:
- Python ≥ 3.9 (tested with Python 3.10)
- BEDTools
- NCBI BLAST+ (`blastn`)

### Installation via Conda

Clone the repository and create the Conda environment:

```bash
conda env create -f environment.yml
conda activate exon_stuttering
```

The provided `environment.yml` installs all required Python packages and ensures that `bedtools` and `blastn` are available in your `PATH`.

### Input Data Preparation

For reproducibility and convenience, the repository includes a Bash script **`create_data.sh`** that creates the expected data directory structure and downloads the input data used in the referenced publication (chicken Huxu assembly, GGswu, GCA_024206055.2).

The script:
- Creates genome, annotation, repeat, and output directories
- Downloads the genome assembly FASTA
- Downloads gene annotations (xenoRefGene GTF)
- Downloads RepeatMasker output
- Downloads Tandem Repeat Finder (TRF) annotations and converts them to BED format

Example usage:

```bash
bash create_data.sh
```

**Note:** The script relies on the UCSC utility `bigBedToBed`, which must be installed separately and available in your `PATH`.

---


## 4. Pipeline Methods

The pipeline consists of two main stages.

### 4.1 Annotation Generation

Implemented in `create_annotation_files_main.py`.

This stage:
- Loads a dataset-specific YAML configuration
- Generates gene, exon, and intron BED annotations from a genome assembly and GTF file
  - Annotations are generated for each gene/transcript - overlapping genes are analyzed separately to preserve transcription orientation
- Extracts exon and intron FASTA sequences
- Generates repeat annotations from:
  - RepeatMasker output (`.out`)
  - Tandem Repeat Finder output (`simpleRepeat.txt`)
- Filters exon annotations to remove regions overlapping repetitive elements

### 4.2 Exon Stuttering Detection

Implemented in `exon_stuttering_main.py`.

This stage:
- Selects genes within user-defined genomic regions
- Searches exon sequences against introns using **BLASTN**
- Generates a shuffled-intron control dataset
- Filters hits based on control-derived thresholds
- Converts BLAST hits into BED and UCSC interact formats
- Annotates distances, orientations, and hit statistics
- Produces a gene-level summary of exon stuttering events

---

## 5. Output Files and Data Structure

Depending on the configuration, the pipeline produces the following outputs:

- **Annotation files**
  - BED - gene, exon, and intron annotations
  - FASTA - exons, introns, shuffled introns sequences
  - `gene_name_list.txt` - name list of genes examined in exon stuttering screen
  - `selected_genes.bed` - coordinates of genes in gene_name_list.txt
- **BLAST output**
  - `exon_stutter_hits_blast.tsv` / exon_stutter_hits_blast_shuffle.tsv - raw BLASTN output in tab format
  - `exon_stutter_report_blast.tsv` - hit count per gene
- **Modified / filtered output**
  - `exon_stutter_hits.bed` - hits with genomic coordinates in BEDPE-like format
  - `exon_stutter_hits.filtered.bed` - hits from .bed file remaining after multihits removal ( multihit = 1 target with more exon-sources)
  - `exon-intron_link_hits.interact` - UCSC browser–ready interaction track (from .filtered.bed)
  - `exon-intron_link_hits_select.interact` - exon-intron_link_hits.interact filtred for bitscore (length, pident)
  - `exon_stutter_source-exon.tsv` - hit queries merged into "stuttering" sources. Contains hit stats and info about targets (hit distance, proximal/distal, up/downstream)
  - `exon_stutter_genes.tsv` - report of exon stuttering events per gene (column 5 = # stuttering exons, columns 6 = sum of hits)

All file locations and names are defined in the dataset YAML configuration and resolved automatically at runtime.

---

## 6. Usage

### 6.1 Data Setup

If you want to reproduce the analysis from the referenced publication, run:

```bash
bash create_data.sh
```

This will populate the `data/` directory with the genome assembly, annotations, and repeat files expected by the default configuration.

### 6.2 Configuration

Create or modify a YAML configuration file for each dataset in the `config/` directory:

```
config/<dataset>.yaml
```

The configuration specifies input files (assembly, GTF, repeats), output directories, and analysis parameters. When applying the pipeline to genomes other than Huxu, configuration and preprocessing steps may need to be adapted.

### 6.3 Generate Annotations

Run the annotation stage:

```bash
python src/create_annotation_files_main.py <dataset_name>
```

Example:

```bash
python src/create_annotation_files_main.py huxu
```

### 6.4 Run Exon Stuttering Analysis

Run the exon stuttering detection stage:

```bash
python src/exon_stuttering_main.py <dataset_name>
```

This executes the full BLAST-based analysis and downstream annotation pipeline for the selected dataset.

---


## 7. Results

The final results identify and characterize exon-derived sequence copies within introns, including:

- The genomic locations of exon–intron sequence similarities
- Orientation and distance of intronic hits relative to source exons
- Filtering against shuffled-sequence controls
- Gene-level summaries of exon stuttering events

The UCSC interact files enable direct visualization of exon–intron relationships in genome browsers, while tabular outputs support downstream statistical and comparative analyses.

The `results` directory contains `huxu_exon_stuttering.interact` file - a processed, ready-to-use UCSC interact file. The "exp" column contains values for hit categorization (*proximal_hits_in_unverified_genes*, *distal_hits_in_unverified_genes*, *proximal_hits_in_verified_genes*, *distal_hits_in_verified_genes*, *proximal_hits_in_verified_genes,_confident_hits*). Hit categorization is described in the referenced paper. Note that the gene categorization was done manually, while confident hits were selected by bit score filtering (>42.1). Hit categories are also discriminated by the "color" field.

---

## License

Specify the license for this repository (e.g., MIT, GPL-3.0, or internal use only).

