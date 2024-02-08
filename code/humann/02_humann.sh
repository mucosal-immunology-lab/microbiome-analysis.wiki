#!/bin/bash

log_dir="$(pwd)"
log_file="log/humann-analysis.log.txt"

echo "started at: `date`"

# Run HUMAnN Snakemake
snakemake --configfile config.yaml --cluster 'sbatch --job-name=humann --account=mf33 --time=04:00:00 --mem-per-cpu=8GB --ntasks=1 --cpus-per-task=20 --partition=genomics --qos=genomics' -j 4 -w 200 --rerun-incomplete --use-conda &> $log_dir/$log_file
  
echo "finished with exit code $? at: `date`"
