# Using the shotgun-sunbeam pipeline for shotgun metagenomics sequencing

This pipeline is based on Sunbeam, MetaLAFFA, and Anvi'o pipelines, which provide flexible Snakemake workflows for shotgun metagenomics analyses. The pipeline starts with Sunbeam for fastq files cleaning, host reads decontamination, and taxonomic profiling. MetaLAFFA tool is then used for functional profiling of the decontaminated reads. Anvi'o allows for analysis of the co-assembled shotgun sequencing reads by creating metagenome-assembled genomes (MAGs) and providing tools for subsequent analysis.

## Table of contents

- [Using the shotgun-sunbeam pipeline for shotgun metagenomics sequencing](#using-the-shotgun-sunbeam-pipeline-for-shotgun-metagenomics-sequencing)
  - [Table of contents](#table-of-contents)
  - [Working on the cluster](#working-on-the-cluster)
  - [1) SUNBEAM: Host reads decontamination and taxonomy profiling](#1-sunbeam-host-reads-decontamination-and-taxonomy-profiling)
    - [Installing Sunbeam on the cluster](#installing-sunbeam-on-the-cluster)
    - [Installing extensions](#installing-extensions)
    - [Databases](#databases)
    - [Initialise your sunbeam project](#initialise-your-sunbeam-project)
    - [Running sunbeam](#running-sunbeam)
    - [Getting host versus non-host read counts](#getting-host-versus-non-host-read-counts)
  - [2) MetaLAFFA: Functional profiling](#2-metalaffa-functional-profiling)
    - [Installation](#installation)
    - [Databases installation](#databases-installation)
    - [Creation a new metalaffa project folder](#creation-a-new-metalaffa-project-folder)
    - [Change configuration files to run MetaLAFFA on the cluster](#change-configuration-files-to-run-metalaffa-on-the-cluster)
    - [Running MetaLAFFA](#running-metalaffa)
  - [3) Anvi'o: Assembly-based metagenomic and pangenomic profiling](#3-anvio-assembly-based-metagenomic-and-pangenomic-profiling)
    - [Installation](#installation-1)
    - [Perform Sunbeam pipeline assembly and coassembly steps](#perform-sunbeam-pipeline-assembly-and-coassembly-steps)
      - [Start a new Anvi'o folder (anvio) for your project](#start-a-new-anvio-folder-anvio-for-your-project)
    - [Generate contigs database](#generate-contigs-database)
    - [Map reads to the coassembly](#map-reads-to-the-coassembly)
      - [Mapping reads with Sunbeam](#mapping-reads-with-sunbeam)
      - [Mapping reads with bash loops and bowtie2](#mapping-reads-with-bash-loops-and-bowtie2)
    - [Decontaminate samples using negative controls](#decontaminate-samples-using-negative-controls)
      - [Create contig count tables for each sample](#create-contig-count-tables-for-each-sample)
      - [Use R to prepare a phyloseq object from your counts](#use-r-to-prepare-a-phyloseq-object-from-your-counts)
      - [Use R and decontam to identify contaminants](#use-r-and-decontam-to-identify-contaminants)
      - [Clean your contigs FASTA](#clean-your-contigs-fasta)
    - [Re-prepare your contigs database](#re-prepare-your-contigs-database)
    - [Run NCBI COGs step](#run-ncbi-cogs-step)
    - [Extract protein sequences and eggNOG functional annotations](#extract-protein-sequences-and-eggnog-functional-annotations)
    - [Extract protein sequences and GhostKOALA functional annotations](#extract-protein-sequences-and-ghostkoala-functional-annotations)
      - [Download the GhostKOALA parser and local tools](#download-the-ghostkoala-parser-and-local-tools)
      - [The KEGG orthology table](#the-kegg-orthology-table)
      - [Parsing the results from GhostKOALA](#parsing-the-results-from-ghostkoala)
      - [Import the GhostKOALA functions](#import-the-ghostkoala-functions)
    - [Profile your BAM files and then create a merged profile](#profile-your-bam-files-and-then-create-a-merged-profile)
      - [Create the individual profiles from BAM files](#create-the-individual-profiles-from-bam-files)
      - [Merge the profiles](#merge-the-profiles)
    - [Visualise your merged Anvi'o profile](#visualise-your-merged-anvio-profile)
    - [Pangenomics analysis](#pangenomics-analysis)
      - [Split your bins into separate profiles](#split-your-bins-into-separate-profiles)
  - [Citation](#citation)
  - [Rights](#rights)


## Working on the cluster

Click [here](./code/Cluster-usage) for more information about how to work on the cluster and download data directly from basespace.

## 1) SUNBEAM: Host reads decontamination and taxonomy profiling

### Installing Sunbeam on the cluster

Sunbeam is a pipeline written in snakemake that simplifies and automates many of the steps in metagenomic sequencing analysis. See https://sunbeam.readthedocs.io/en/latest/index.html for more information.

```bash
# Load git module on cluster
module load git

# Clone sunbeam
git clone -b stable https://github.com/sunbeam-labs/sunbeam sunbeam-stable

# Change permissions (if not, creates issues with cluster)
cd sunbeam-stable
chmod u+w .git/objects/pack/*

# Install sunbeam
bash install.sh

# Test the installation
tests/run_tests.bash -e sunbeam
```

### Installing extensions

You will also need some extensions (in the `extensions` folder of sunbeam).

```bash
# Kraken2bracken extension
git clone https://github.com/respiratory-immunology-lab/sbx_kraken2bracken sunbeam-stable/extensions/sbx_kraken2bracken
```

Because the default sunbeam_config.yml does not contain the extensions parameters, update it by running:

```bash
cat sunbeam-stable/extensions/sbx_kraken2/config.yml >> /path/to/my_project/sunbeam_config.yml
```

### Databases

1) Host genome(s) for decontamination
2) Kraken databases for taxonomy
3) Bracken databases (related to kraken2)

All these databases are *available on the cluster* at `~/of33/Databases/shotgun`. Don't re-build your own unless absolutely necessary. If necessary, follow the instructions provided [here](https://github.com/respiratory-immunology-lab/microbiome-shotgun/tree/master/databases).

### Initialise your sunbeam project

sunbeam init takes one required argument: a path to your project folder. This folder will be created if it doesn’t exist. You can also specify the path to your gzipped fastq files, and Sunbeam will try to guess how your samples are named, and whether they’re paired.

```bash
conda activate sunbeam
sunbeam init --data_fp /path/to/fastq/files /path/to/my_project
```

In your project directory directory, a new config file and a new sample list were created (by default named `sunbeam_config.yml` and `samplelist.csv`, respectively). Edit the config file in your favorite text editor and `samplelist.csv` if necessary. You may want to check the paths to your project, databases, adapter sequences etc. An example of the `sunbeam_config.yml` is provided [here](./code/sunbeam_config.yml).

### Running sunbeam

These are the parameters for using the `--partition=genomics --qos=genomics` partition on the cluster.

```bash
# Filtering and host sequences decontamination
sunbeam run --configfile sunbeam_config.yml --cluster "sbatch --job-name=sunbeam_all_decontam --account=of33 --time=04:00:00 --mem-per-cpu=8G --ntasks=1 --cpus-per-task=20 --partition=genomics --qos=genomics" -j 8 -w 60 -p all_decontam

# Classification with Kraken2 and Bracken correction
sunbeam run --configfile sunbeam_config.yml --cluster "sbatch --job-name=sunbeam_all_kraken2bracken --account=of33 --time=04:00:00 --mem-per-cpu=8G --ntasks=1 --cpus-per-task=20 --partition=genomics --qos=genomics" -j 8 -w 60 -p --use-conda all_kraken2bracken
```

### Getting host versus non-host read counts

The total number of reads and the non-mapping number of reads can be retrieved using this wrapper script.

```bash
#!/bin/bash
for f in sunbeam_output/qc/log/decontam/*_1.txt; 
	do Basename=${f%_1*}; Sample=${Basename#*/*/*/*/*}; 
	Host=$(cut -f3 ${f} | tail -1); 
	Microbial=$(cut -f4 ${f} | tail -1); 
	echo $Sample$'\t'$Host$'\t'$Microbial; 
	done > sunbeam_output/qc/host_vs_microbial_counts.tsv
```

## 2) MetaLAFFA: Functional profiling

Functional profiling is performed using the MetaLAFFA tool (more information available [here](https://github.com/borenstein-lab/MetaLAFFA)). This tool is also written in Snakemake but a few steps are required to enable it to run on the cluster.

### Installation

As MetaLAFFA requires a specific version of python, the conda environment needs to be as following:

```bash
conda create -n metalaffa python=3.6.10 
conda activate metalaffa
conda install -c bioconda -c borenstein-lab metalaffa
```

If you see any issue with the installation, try using `conda clean --all` and `conda config --remove channels conda-forge` commands before you create the new conda environment.

### Databases installation

MetaLAFFA automatically installs the databases in the conda environment path. To choose another installation path, change the `file_organisation.py` file located in `~/miniconda3/envs/metalaffa/lib/python3.6/config/` with a new database location. 

Note that all databases are already installed in the cluster's database folder `~/of33/Databases/shotgun/metalaffa/`. See an example of the updated `file_organisation.py` file [here](./code/file_organization.py).

If you still need to install the databases, run:

```bash
# Download and prepare default reference databases
prepare_databases.py -hr -km -u -c
```

### Creation a new metalaffa project folder

With your MetaLAFFA conda environment active, you can create a new metalaffa project directory as following. This will also copy some of the parameter files needed to run the pipeline.

```
# Create a metalaffa project directory
create_new_MetaLAFFA_project.py [location_of_your_choice]/metalaffa

# Enter the directory
cd metalaffa
```

### Change configuration files to run MetaLAFFA on the cluster

A few files need to be updated or added to enable the use of MetaLAFFA on the cluster and tell MetaLAFFA to skip the QC and host decontamination steps (already performed by sunbeam).

1) `cluster.py` located in `[location_of_your_choice]/metalaffa/config/` needs to be updated to [THIS](./code/cluster.py).
2) `pipeline_steps.txt` located in `[location_of_your_choice]/metalaffa/` needs to be updated to [THIS](./code/pipeline_steps.txt).
3) A new job submission file specific to M3 needs `m3_submission_wrapper.py` needs to be added in `[location_of_your_choice]/src/`, this file is available [HERE](./code/m3_submission_wrapper.py).

Add executing permission to the `m3_submission_wrapper.py` file:

```bash
chmod +x [location_of_your_choice]/metalaffa/src/m3_submission_wrapper.py
```

### Running MetaLAFFA

Copy your clean and host decontaminated files into the MetaLAFFA `data` folder.

```bash
cp [sunbeam_location]/sunbeam_output/qc/decontam/*fastq.gz [location_of_your_choice]/metalaffa/data/
```

MetaLAFFA requires specific sample names finishing in `.R1.fastq.gz` and `.R2.fastq.gz`. If required, rename files as following:

```bash
# If files finish with _1.fastq.gz and _2.fastq.gz
rename _1. .R1. *
rename _2. .R2. *

# If files finish with _R1.fastq.gz and _R2.fastq.gz
rename _R1. .R1. *
rename _R2. .R2. *
```

You are now finally ready to use MetaLAFFA. Don't forget the `--use-cluster` flag to run the pipeline on the cluster.

```bash
# Run MetaLAFFA (in your metalaffa directory)
./MetaLAFFA.py --use-cluster
```

## 3) Anvi'o: Assembly-based metagenomic and pangenomic profiling

### Installation

Anvi'o provides detailed installation instruction [here](https://anvio.org/install/). You will want to have this installed on **both** the cluster and your local computer.

Once you have followed the instructions, whenever you want to use the Anvi'o tools, simply activate the environment.

```bash
conda activate anvio-7.1
```

### Perform Sunbeam pipeline assembly and coassembly steps

```bash
# Assembly with Megahit - assembles reads to produce longer contiguous sequences
sunbeam run --configfile sunbeam_config.yml --cluster "sbatch --job-name=sunbeam_all_assembly --account=of33 --time=04:00:00 --mem-per-cpu=8G --ntasks=1 --cpus-per-task=20 --partition=genomics --qos=genomics" -j 8 -w 60 -p all_assembly --max-jobs-per-second 1 --keep-going

# Coassembly - produces a single file with all contiguous sequences
sunbeam run --configfile sunbeam_config.yml --cluster "sbatch --job-name=sunbeam_all_coassembly --account=of33 --time=04:00:00 --mem-per-cpu=8G --ntasks=1 --cpus-per-task=20 --partition=genomics --qos=genomics" -j 8 -w 60 -p --use-conda all_coassemble --rerun-incomplete --max-jobs-per-second 1 --keep-going
```

#### Start a new Anvi'o folder (anvio) for your project

Anvi'o will create a lot of output files. Therefore it is a good idea to create a new folder specifically for these analyses.

We will create this new folder within the main project directory, i.e. the one that contains the `sunbeam_config.yml` and `samples.csv` files.

```bash
# While in the main project directory...
mkdir anvio; cd anvio

# Copy the coassembly into the new folder
cp ../sunbeam_output/assembly/coassembly/all_final_contigs.fa .
```

### Generate contigs database

Firstly we need to reformat the coassembly file as Anvi'o requires simple headers. We can also filter for contig length at this stage using the `-l` argument. Then we will create a contigs database which will keep all of the original contig information (ORFs, k-mer frequencies, functional and taxonomic information etc.)

* The `-T` argument in `anvi-gen-contigs-database` specifies the number of processors to use, while the `-n` argument allows you to give a project name.

Then we will run the hidden Markov models (HMM) to decorate our contigs database with hits from HMM models that ship with the platform (which, at this point, constitute multiple published bacterial single-copy gene collections).

```bash
# Reformat fasta file and filter for contigs >1000
anvi-script-reformat-fasta all_final_contigs.fa -o contigs-fixed.fa -l 1000 --simplify-names

# Create a contig database
anvi-gen-contigs-database -f contigs-fixed.fa -o contigs.db -T 12 -n 'Shotgun Sequencing'

# Run hmms (hidden markov models using single-copy core gene collections)
anvi-run-hmms -c contigs.db -T 12
```

At this stage you should transfer your outputs to a local computer (rather than the cluster) so you can use the interactive visualisation tools not available on the cluster.

The most efficient way to do this is with rclone &ndash; see [here]() for installation instructions.

```bash
# {LOCAL}
# Navigate to local folder you want to transfer data into
cd [/path/to/local/anvio]

# Copy cluster files into the local folder
rclone copy -v massive:mf33_scratch/Matt/ShotgunSequencing/anvio/ .
```

Now that we have our files locally too, we can view the contig statistics.

```bash
# {LOCAL}
# Have a look at contig stats
anvi-display-contigs-stats contigs.db
```

### Map reads to the coassembly

Among other things (like enabling variant detection), mapping our reads for each sample to the coassembly gives us coverage information for each contig in each sample, which will help us with our efforts to recover metagenome-assembled genomes (MAGs).

For this purpose we need to generate alignment BAM files for each of our individual samples.

There are two possibilities here, and in theory you should be able to simply use the `all_mapping` tool from the Sunbeam pipeline, however this seems to not always work. Therefore, we discuss two potentials options: the default Sunbeam option, and the work-around using bash loops.

#### Mapping reads with Sunbeam

To map your reads with Sunbeam, the code is simple, and follows the same pattern as previous steps, such as the QC and taxonomic assignment steps.

Before we can get this to work though, we need to edit the `sunbeam_config.yml` file to provide the location of the coassembly `contigs-fixed.fa` file. There is a section of this file called mapping, and it should be edited similar to the following example.

* The `samtools_opts: '-F 4'` line instructs samtools to discard any unmapped reads and reduces overall file size.

```bash
mapping:
  suffix: mapping
  genomes_fp: /fs03/mf33/Matt/ShotgunSequencing/anvio/contigs-fixed.fa
  samtools_opts: '-F 4'
  threads: 16
```

From here, we can run the call to Sunbeam's `all_mapping` tool.

```bash
# All mapping - maps coassembly back to the original sequences
sunbeam run --configfile sunbeam_config.yml --cluster "sbatch --job-name=sunbeam_all_mapping --account=of33 --time=04:00:00 --mem-per-cpu=8G --ntasks=1 --cpus-per-task=20 --partition=genomics --qos=genomics" -j 8 -w 60 -p all_mapping --max-jobs-per-second 1 --keep-going
```

If this doesn't work, i.e. there is no subdirectory created within `sunbeam_output` called `mapping`, then proceed with the alternative method below.

#### Mapping reads with bash loops and bowtie2

We first need to use bowtie2 to create an index from our `contigs-fixed.fa` file. This tool should have been installed when you installed Anvi'o.

```bash
bowtie2-build contigs-fixed.fa assembly
```

Now we can loop through our samples and map our individual samples to the coassembly. We can do this with the following code. You may need to adjust the base file paths for `R1s` and `R2s` as required if the relative paths don't work for you.

The indexed coassembly should now be present in your current folder as `assembly.1.bt2`, `assembly.2.bt2` etc. You need to use `./assembly` for the `-x` argument of `bowtie2`. Or rather, if you have done things exactly as above, there is no need to change anything!

```bash
#!/bin/bash

# A simple loop to serially map all samples.

# How many threads should each mapping task use?
NUM_THREADS=8

# Create a directory for mapping results if it doesn't exist
mkdir -p mapping

# This assumes that your main Sunbeam folder is the parent folder 
# of your current "anvio" folder, and that you have not renamed 
# the samples.csv file created by sunbeam init
for sample in `awk -F, 'BEGIN {OFS=","} { print $1 }' ../samples.csv`
do
    if [ "$sample" == "sample" ]; then continue; fi
    
    # you need to make sure you "ls 01_QC/*QUALITY_PASSED_R1*" returns R1 files for all your samples in samples.csv
    R1s=`ls ../sunbeam_output/qc/decontam/$sample*_1* | python -c 'import sys; print(",".join([x.strip() for x in sys.stdin.readlines()]))'`
    R2s=`ls ../sunbeam_output/qc/decontam/$sample*_2* | python -c 'import sys; print(",".join([x.strip() for x in sys.stdin.readlines()]))'`
    
    echo "Running:" $R1s
    echo "Running:" $R2s
    
    bowtie2 --threads $NUM_THREADS -x ./assembly -1 $R1s -2 $R2s --no-unal -S mapping/$sample.sam
    samtools view -F 4 -bS mapping/$sample.sam > mapping/$sample-RAW.bam
    anvi-init-bam mapping/$sample-RAW.bam -o mapping/$sample.bam
    rm mapping/$sample.sam mapping/$sample-RAW.bam
done

# Mapping is done, and we no longer need bowtie2-build files
rm mapping/*.bt2
```

A breakdown of the code (in case you want to edit this) is as follows:

**bowtie2 options**:

* **--threads(-p)**: specifies how many CPUs we want to use.
* **-x**: the "basename" of the index we built before; in our case it is called "assembly".
* **-1/-2**: the forward and reverse reads of the samples we're using.
* **--no-unal**: tells `bowtie2` we don't want to record the reads that don't align to save storage space.
* **-S**: specifies the name out the output SAM file we want to use.

**samtools options**:

* **view**: is the subprogram of `samtools` that we are calling.
* **-F 4**: exclude alignments with a `4` in the header - this is the marker for an unmapped read.
* **-b**: output file in the BAM format.
* **-S**: included just for backward compatability if the input is a SAM format file, but now `samtools` detected the file type itself.

You may have also noticed that we snuck the `anvi-init-bam` step into the loop, which prepares our BAM files by sorting and indexing them :star_struck:. Conveniently, we then delete the intermediate files including the unsorted BAM files.

### Decontaminate samples using negative controls

If you have negative controls for your shotgun sequencing data, then you can decontaminate your samples using the R `decontam` package. We will describe here the process for doing this.

#### Create contig count tables for each sample

Firstly we need to run a bash loop on our BAM files from the previous step to create a counts table for the contig matches as follows. Create the new bash script in your main project directory, and it will create a new folder within your mapping folder filled with whitespace-delimited counts of each contig for each sample.

```bash
#!/bin/bash

# Create a directory for mapping results if it doesn't exist
mkdir -p mapping/alignment_counts

# Generate contig counts
for FILE_NAME in `ls mapping/*.bam`
do
    FILE="${FILE_NAME##*/}"
    rm -f "mapping/alignment_counts/${FILE}_RNAME.txt"
    samtools view "mapping/${FILE}" > "mapping/alignment_counts/tmp.txt"
    echo "count  RNAME" >> "mapping/alignment_counts/${FILE}_RNAME.txt"
    cut -f 3 "mapping/alignment_counts/tmp.txt" | sort | uniq -c >> "mapping/alignment_counts/${FILE}_RNAME.txt"
    rm "mapping/alignment_counts/tmp.txt"
done
```

#### Use R to prepare a phyloseq object from your counts

We will read in each of the contig alignment counts into a list element, adding the sample name as a third column via the `mutate` function. We need to use `read_table` here because the way that the bash `uniq -c` function outputs the data includes an initial right-aligned column for the counts, and then a second left-aligned column for the contig IDs. Therefore the usual `read_csv` or `read_tsv` functions cannot handle this.

```R
# Set base file path of alignment read counts
base_fp <- here('anvio', 'mapping', 'alignment_counts')

# Read files into a list
alignment_counts_filenames <- list.files(path = base_fp, pattern = '.txt')
alignment_counts_raw <- list()
for (file in alignment_counts_filenames) {
  sample_name <- gsub('.bam_RNAME.txt', '', file)
  alignment_counts_raw[[sample_name]] <- read_table(here(base_fp, file), col_types = 'nc') %>%
    mutate(sample = sample_name)
}
```

From here, we will combine the list element via `rbind` using the `do.call` function, and pivot the data wider which in one step gives us the count table structure :tada: From here, we will replace all of the `NA` values (i.e. contigs that didn't appear in a sample) with `0`. Next, creating a column with contig IDs as numeric data will let us reorder the contigs numerically &ndash; after ordering we can delete this as we no longer need it.

```R
# Reformat list into a single wide data.frame
alignment_counts <- do.call(rbind, alignment_counts_raw) %>%
  remove_rownames() %>%
  pivot_wider(names_from = 'sample', values_from = 'count') %>%
  replace(is.na(.), 0)  %>% # fill in all the gaps with zero
  mutate(contig_num = as.numeric(gsub('c_0*', '', RNAME))) %>% # create column to order contigs numerically
  arrange(contig_num) %>%
  dplyr::select(-contig_num) %>%
  column_to_rownames(var = 'RNAME')
```

We are assuming here that you have a set of metadata for your samples and negative controls, with rownames identical to the sample names used for sequencing. As such, we will reorder the samples to match the metadata order, double check that the sample names are identical, and then incorporate the data into a phyloseq object. For this purpose we also need to create the contig ID version of a `phyloseq` `tax_table`.

```R
# Match column order to metadata
alignment_counts <- alignment_counts[, rownames(metadata_filtered)]
identical(colnames(alignment_counts), rownames(metadata_filtered))

# Generate a "taxonomy" table for the contig data
contig_df <- data.frame('contig_id' = rownames(alignment_counts), row.names = rownames(alignment_counts))

# Assemble contig counts into a phyloseq object
OTU <- otu_table(alignment_counts, taxa_are_rows = TRUE)
META <- sample_data(metadata_filtered)
sample_names(META) <- colnames(alignment_counts)
TAX <- tax_table(as.matrix(contig_df))

contig_data_raw <- phyloseq(OTU, META, TAX)

saveRDS(contig_data_raw, here(base_fp, 'contig_alignment_counts_ps.rds'))
```

#### Use R and decontam to identify contaminants

To do this, we will use the `decontam` package available from Bioconductor. This method uses the prevalence (presence/absence across samples) of each sequence feature in true positive samples compared to those in negative controls to identify contaminants. Because we want to be strict with this, we will use the special prevalence threshold value of `0.5`, which identifies contaminants as anything more prevalent in negative controls than in true samples.

```R
# Recover phyloseq object
base_fp <- here('anvio', 'mapping', 'alignment_counts')
contig_data_raw <- readRDS(here(base_fp, 'contig_alignment_counts_ps.rds'))

# Re-identify the negative controls
sample_data(contig_data_raw)$is_neg <- sample_data(contig_data_raw)$sample_type == 'negative_control'

# Run the isContaminant function
contamdf_prev <- isContaminant(contig_data_raw, method = 'prevalence', neg = 'is_neg', threshold = 0.5)
table(contamdf_prev$contaminant)
```

We can see how many contigs were identified as contaminants with the `table` function above, but we can also generate a plot to visualise this, as shown below.

```R
# Make phyloseq object of presence-absence in negative controls and true samples
ps_pa <- transform_sample_counts(contig_data_raw, function(abund) 1 * (abund > 0))
ps_pa_pos <- subset_samples(ps_pa, is_neg == FALSE) # only true samples
ps_pa_neg <- subset_samples(ps_pa, is_neg == TRUE) # only negative controls

# Make data.frame of prevalence in positive and negative samples
df_pa <- data.frame('pa_pos' = taxa_sums(ps_pa_pos), 
                    'pa_neg' = taxa_sums(ps_pa_neg),
                    'contaminant' = contamdf_prev$contaminant)

# Visualise the contaminants
(decontam_plot <- ggplot(data = df_pa, aes(x = pa_neg, y = pa_pos)) + 
    geom_point(aes(colour = contaminant, fill = contaminant), 
               shape = 21, alpha = 0.5, 
               position = position_jitter(width = 0.05, height = 0.05)) +
    geom_abline(slope = 9, linetype = 2) +
    scale_fill_npg(name = 'Contaminant') +
    scale_colour_npg(name = 'Contaminant') +
    labs(title = 'Decontam results',
         subtitle = 'Prevalence method threshold: 0.5',
         x = 'Prevalence (Negative Controls)',
         y = 'Prevalence (True Samples)')
)
ggsave(here('figures', '01_decontam', 'contaminant_scatter.pdf'), decontam_plot,
       width = 18, height = 14, units = 'cm')
```

<div align="center">
  <img src="./assets/contaminant_scatter.jpg", width=75%>
</div>

From here, we will remove the contaminant contigs from the phyloseq object, and save it to an RDS file.

```R
# Remove contaminants
contig_data_clean <- prune_taxa(!contamdf_prev$contaminant, contig_data_raw)

# Keep only samples
contig_data_clean <- subset_samples(contig_data_clean, is_neg == FALSE)
saveRDS(contig_data_clean, here('output', '01_decontam', 'contig_data_clean_decontam.rds'))
```

#### Clean your contigs FASTA

Now that we have a list of all the remaining contigs we want to keep, we will filter our `contigs-fixed.fa` file, using the [`phylotools`](https://rdrr.io/cran/phylotools/) package to read and write the FASTA file.

```R
# Read in the contigs file
contigs_fixed <- phylotools::read.fasta(file = here('anvio', 'contigs-fixed.fa'))

# Filter the contigs using the contig IDs from your decontaminated phyloseq
contigs_to_keep <- as.vector(tax_table(contig_data_clean)[,1])
contigs_fixed <- contigs_fixed %>%
  dplyr::filter(seq.name %in% contigs_to_keep)
saveRDS(contigs_fixed, here('output', '01_decontam', 'contigs_fixed_fasta_df.rds'))

# Rewrite the contigs back to FASTA format
phylotools::dat2fasta(contigs_fixed, here('anvio', 'contigs-clean.fa'))
```

### Re-prepare your contigs database

Now that we have a clean contigs FASTA file, we need to go back and re-do the steps above, from [generating the contigs database](#generate-contigs-database) down to [mapping the reads](#mapping-reads-with-bash-loops-and-bowtie2). We already have our cleaned counts data ready for use in R however, so we don't have to redo anything there.

You can quickly copy everything new back from your local computer to the cluster with `rclone` while you are inside your main Anvi'o project directory.

```bash
# Copy cluster files into the local folder
rclone copy -v . massive:mf33_scratch/Matt/ShotgunSequencing/anvio/
```

Unless you prefer to delete the original files to start completely fresh, it is suggested to add `-clean` to the end of your file names. This will however require you to adjust the code above to make use of the new, cleaned file. E.g. `contigs-clean.fa` etc.

### Run NCBI COGs step

Let's head back to the cluster and run the NCBI clusters of orthologous genes (COGs) steps to annotate genes with functions.

```bash
# Install COGs database (only the first time)
anvi-setup-ncbi-cogs -T 12

# Run COGs to annotate genes with functions
anvi-run-ncbi-cogs -c contigs-clean.db -T 12 --sensitive
```

### Extract protein sequences and eggNOG functional annotations

***Do not use just yet... There seems to be an issue with the parser for the eggNOG-mapper outputs...*** :exploding_head: ***I'll come back to this later*** :thinking:

We will now extract the translated protein sequences for our genes calls, and output the result to a new file called `amino-acid-sequences.fa`. Anvi'o also struggles to read back in eggNOG annotation outputs, so to help it match up the gene caller IDs, we need to add a `g` to the start of each defline of the FASTA file.

```bash
# Get amino acid sequences
anvi-get-sequences-for-gene-calls -c contigs-clean.db --get-aa-sequences -o amino-acid-sequences.fa

# Because Anvi'o struggles to read eggNOG output, add 'g' to start of each line
sed -i 's/>/>g_/' amino-acid-sequences.fa
```

Secondly, we can use this file with eggNOG-mapper to get an idea about the functionality of our gene calls, and then use another Anvi'o function `anvi-script-run-eggnog-mapper` to import the results. For eggNOG-mapper installation instructions, see [here](https://github.com/eggnogdb/eggnog-mapper). You will need to make sure you have the eggNOG DIAMOND database installed as per their instructions.

```bash
#!/bin/bash
#SBATCH --job-name=eggnog_bac
#SBATCH --account=of33
#SBATCH --time=4:00:00
#SBATCH --mem-per-cpu=8G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --partition=genomics
#SBATCH --qos=genomics
mkdir -p emapper-results tmp
emapper.py -i amino-acid-sequences.fa --output amino-acid-sequences.fa --itype proteins -m diamond --data_dir /home/mmacowan/mf33/Databases/eggNOG --output_dir ./emapper-results --temp_dir ./tmp --cpu 12
```

Now we have the results, we can import them into our `contigs-clean.db` database.

```bash
# Use eggNOG database and emapper for functional annotation
anvi-script-run-eggnog-mapper -c contigs.db \
  -T 12 \
  --annotation emapper-results/amino-acid-sequences.fa.emapper.annotations \
  --use-version 2.1.6
```

### Extract protein sequences and GhostKOALA functional annotations

:ghost::koala:

As with the eggNOG steps above, we will extract the translated protein sequences for our genes calls, and output the result to a new file called `amino-acid-sequences.fa`. The parser used by GhostKOALA for reading in FASTA files throws an error if we provide it with deflines starting with numbers, so again, we'll add a prefix to help.

```bash
# Get amino acid sequences
anvi-get-sequences-for-gene-calls -c contigs-clean.db --get-aa-sequences -o amino-acid-sequences-gk.fa

# Add genecall_ to the start of each defline
sed -i 's/>/>genecall_/' amino-acid-sequences-gk.fa
```

Now, submit the `amino-acid-sequences-gk.fa` file to the [GhostKOALA webserver](http://www.kegg.jp/ghostkoala/). Click the 'Choose File' button beneath the section that says 'Upload query amino acid sequences in FASTA format'. 

You will then be asked to provide an email address. You will receive an email and have to click a provided link to actually submit your job.

#### Download the GhostKOALA parser and local tools

Clone the GhostKOALA parser repository from GitHub.

```bash
# Create a new GhostKOALA folder within your main anvio folder
mkdir GhostKOALA; cd GhostKOALA

# Clone the GitHub repository into this new folder
git clone https://github.com/edgraham/GhostKoalaParser.git
```

#### The KEGG orthology table

There is a file in the parser folder called `KO_Orthology_ko00001.txt`, the head of it looks like this:

| Metabolism | Overview | 01200 Carbon metabolism [PATH:ko01200] | K00844 | HK; hexokinase [EC:2.7.1.1] |
|---|---|---|---|---|
| Metabolism | Overview | 01200 Carbon metabolism [PATH:ko01200] | K12407 | GCK; glucokinase [EC:2.7.1.2] |
| Metabolism | Overview | 01200 Carbon metabolism [PATH:ko01200] | K00845 | glk; glucokinase [EC:2.7.1.2] |
| Metabolism | Overview | 01200 Carbon metabolism [PATH:ko01200] | K00886 | ppgK; polyphosphate glucokinase [EC:2.7.1.63] |
| Metabolism | Overview | 01200 Carbon metabolism [PATH:ko01200] | K08074 | ADPGK; ADP-dependent glucokinase [EC:2.7.1.147] |

#### Parsing the results from GhostKOALA

The file you download from GhostKOALA will be called `user_ko.txt`; go ahead and change it to something more identifiable, such as `ghost-koala-results.txt` and then move it into the `GhostKOALA` folder.

```bash
# Convert the KEGG annotations for use with Anvi'o
python GhostKoalaParser/KEGG-to-anvio \
  --KeggDB GhostKoalaParser/samples/KO_Orthology_ko00001.txt \
  -i ghost-koala-results.txt

# Rename the output file
mv KeggOrthology_Table1.txt ghost-koala-results-anvio.txt
```

#### Import the GhostKOALA functions

We can head back to the main Anvi'o folder now, and simply call the following function:

```bash
anvi-import-functions -c contigs-clean.db -i GhostKOALA/ghost-koala-results-anvio.txt
```

### Profile your BAM files and then create a merged profile

#### Create the individual profiles from BAM files

In contrast to the contigs-db, an Anvi’o single-profile-db stores sample-specific information about contigs. Profiling a BAM file with Anvi’o using anvi-profile creates a single profile that reports properties for each contig in a single sample based on mapping results. Each single-profile-db links to a single contigs-db, and Anvi’o can merge single profiles that link to the same contigs database into merged profile database (which will be covered later).

In other words, the profiling step makes sense of each BAM file separately by utilizing the information stored in the contigs database. It is one of the most critical (and also most complex and computationally demanding) steps of the metagenomic workflow.

To this process for each of our samples, we will need to run the following bash script. You may want to change the name of the `profiled` folder to something like `profiled_2500` if you think you may need to test multiple minimum contig lengths. 2500 is the recommended minimum length, and although you can try shorter lengths, **NEVER** go below 1000.

```bash
#!/bin/bash

# A simple loop to serially profile all samples.

# How many threads should each mapping task use?
NUM_THREADS=12

# Create a directory for mapping results if it doesn't exist
mkdir -p profiled

# Profile each file
for sample in `awk -F, 'BEGIN {OFS=","} { print $1 }' ../samples.csv`
do
    file="mapping-clean/$sample.bam"
    output_name="profiled_$sample"
    output_dir="profiled/$sample"
    
    echo $file
    
    anvi-profile -i $file \
    -c contigs-clean.db \
    --output-dir $output_dir \
    --sample-name $output_name \
    --min-contig-length=2500 \
    -T $NUM_THREADS
done
```

#### Merge the profiles

Next we wil merge all of the Anvi'o profiles using the program `anvi-merge`. Change the main folder name if required, e.g. `profiled_2500`.

```bash
anvi-merge profiled/*/PROFILE.db -o MetaG-merge -c contigs-clean.db --enforce-hierarchical-clustering
```

### Visualise your merged Anvi'o profile

You can visualise your merged Anvi'o profile by copying your data from the cluster to your local computer as above.

Then, the following basic command will allow you to visualise your data, and do several things such as manual binning of your metagenomic sequences.

```bash
anvi-interactive -p MetaG-merge/PROFILE.db -c contigs-clean.db
```

Once your click the `Draw` button at the bottom left of the screen, you will be shown a circular plot, with the *de novo* phylogenetic tree in the centre, and your samples around the outside. Various summary statistics are shown in the top-right 90&deg; of the circle, such as mean coverage etc.

To manually bin your sequences, navigate to the `Bins` tab, and by trial and error select different branches in the phylogenetic tree. You will be shown the genome completeness and redundancy metrics to the right. Ideally you do not want to see it turn red, but keeping redundancy below 15% is probably okay for now; you can always filter this later, but we may miss out on information if we are too strict with lower depth sequencing runs.

You can click the `Recalculate / Show Taxonomy for Bins` button below the bins to check taxonomy and name your bins appropriately.

Make sure to save your bins using the `Store bin collection` button.

### Pangenomics analysis

#### Split your bins into separate profiles

Once you have your bins saved (with a certain name, e.g. `bins_manual`), you can use `anvi-split` to separate your sequences into their respective genomes. The `-C` argument is the collection name (in our case `bins_manual`) and the `-o` output argument should be the name of a new output folder (i.e. doesn't exist currently) and will contain a new folder for each bin name.

```bash
anvi-split -p MetaG-merge/PROFILE.db -c contigs-clean.db -C bins_manual -o genomes_split
```

## Citation

If you used this repository in a publication, please mention its url.

In addition, you may cite the tools used by this pipeline:

* **Sunbeam**: EL Clarke, LJ Taylor, C Zhao et al. Sunbeam: an extensible pipeline for analyzing metagenomic sequencing experiments. Microbiome 7:46 (2019).
* **MetaLAFFA**: Eng, A., Verster, A. J., & Borenstein, E. (2020). MetaLAFFA: a flexible, end-to-end, distributed computing-compatible metagenomic functional annotation pipeline. BMC bioinformatics, 21(1), 1-9.
*  **Anvi'o**: Eren AM, Esen ÖC, Quince C, Vineis JH, Morrison HG, Sogin ML, Delmont TO. 2015. Anvi’o: an advanced analysis and visualization platform for ‘omics data. PeerJ 3:e1319 https://doi.org/10.7717/peerj.1319

## Rights

* Copyright (c) 2023 Respiratory Immunology lab, Monash University, Melbourne, Australia.
* License: The R Notebook template (.Rmd) is provided under the MIT license (See LICENSE.txt for details)
* Authors: C. Pattaroni and M. Macowan
