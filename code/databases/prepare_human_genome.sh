#!/bin/bash

# Define the output folder
HUMANGENOME_DIR="/home/mmacowan/mf33/Databases/shotgun/human"
mkdir -p $HUMANGENOME_DIR
cd $HUMANGENOME_DIR

# STEP 1: Install the CHM13 human genome
echo "Downloading the CHM13 human genome..."
wget -c https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
gzip -d chm13v2.0.fa.gz

# Prefix "CHM13_" to all chromosome names in the CHM13 genome fasta file
sed 's/^>chr/>CHM13_chr/' chm13v2.0.fa > chm13v2.0_modified.fasta

# STEP 2: Install the 1000 Genomes human genome
echo "Downloading the 1000 Genomes human genome..."
wget -c http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa

# STEP 3: Concatenate the two files and clean up
echo "Combining the two genomes into a single FASTA file..."
cat chm13v2.0_modified.fasta GRCh38_full_analysis_set_plus_decoy_hla.fa > chm13v2.0_GRCh38_full_plus_decoy.fasta
rm -rf chm13v2.0.fa chm13v2.0_modified.fasta GRCh38_full_analysis_set_plus_decoy_hla.fa
echo "Finished preparing the human genome."
cd ..