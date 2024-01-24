#!/bin/bash

# Concatenate files for use with humann
while IFS= read -r LINE; do
	echo $LINE
	FOR="../sunbeam_output/qc/decontam/${LINE}_1.fastq.gz"
	REV="../sunbeam_output/qc/decontam/${LINE}_2.fastq.gz"
	cat $FOR $REV > merged/${LINE}.fastq.gz
done < list_files.txt
