#!bin/bash

# Dataset name:
dataset_name=huxu
gene_annotation_name=xenoref

# assembly directory
mkdir -p ../data/genomes/${dataset_name}

# annotaion directories
mkdir -p ../data/annotations/${dataset_name}/${gene_annotation_name}
mkdir -p ../data/annotations/${dataset_name}/repeats

# output (exon stuttering) directory
mkdir -p ../data/exon_stuttering/${dataset_name}_${gene_annotation_name}

# Download and preprocess the data
# - genome asembly sequence
genome_url=https://hgdownload.soe.ucsc.edu/hubs/GCA/024/206/055/GCA_024206055.2
wget -P ../data/genomes/${dataset_name}/ ${genome_url}/GCA_024206055.2.fa.gz
gunzip ../data/genomes/${dataset_name}/GCA_024206055.2.fa.gz
# - gene annotations
wget -P ../data/annotations/${dataset_name}/${gene_annotation_name}/ ${genome_url}/genes/GCA_024206055.2_GGswu.xenoRefGene.gtf.gz
gunzip ../data/annotations/${dataset_name}/${gene_annotation_name}/GCA_024206055.2_GGswu.xenoRefGene.gtf.gz
# - repeats
# -- RepeatMasker
wget -P ../data/annotations/${dataset_name}/repeats/ ${genome_url}/GCA_024206055.2.repeatMasker.out.gz
gunzip ../data/annotations/${dataset_name}/repeats/GCA_024206055.2.repeatMasker.out.gz
# -- Tandem Repeat Finder (TRF)
wget -P ../data/annotations/${dataset_name}/repeats/ ${genome_url}/bbi/GCA_024206055.2_GGswu.simpleRepeat.bb 
# --- extract data from TRF bigBed file (UCSC bigBedToBed utility from https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigBedToBed needed)
bigBedToBed ../data/annotations/${dataset_name}/repeats/GCA_024206055.2_GGswu.simpleRepeat.bb ../data/annotations/${dataset_name}/repeats/simpleRepeat.bed


