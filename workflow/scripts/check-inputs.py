#!/usr/bin/env python3

"""
A python script to check the validity of input files and parameters to the snakemake workflow. 
It will check the following and raise assertion errors if they fail.
- Fastq table samples matches that in samples.tsv
- The contrasts in config.yaml exist in samples.tsv treatment column
- The genome reference fasta chromosome headers match the config yaml
- The gff file chromosomes match the config yaml
- The gene_names.tsv file has appropriate column names.
"""

import sys
sys.stderr = open(snakemake.log[0], "w")
import os
import pandas as pd
import numpy as np
import rnaseqpoptools as rnaseqpop

# Read in parameters 
metadata = rnaseqpop.load_metadata(snakemake.params['metadata'])
ref = snakemake.input['ref']
gffpath = snakemake.params['gffpath']
contigs = snakemake.params['contigs']
autofastq = snakemake.params['fastq']

## Read fasta file and collect chromosome names, check if they match config
refchroms = set()
with open(ref, "r") as file:
    for line in file:
        if line.startswith(">"):
            refchroms.add(line[1:].split()[0])
assert (np.isin(contigs, list(refchroms))).all(), f"Not all chromosome names specified in config.yaml are found in the reference fasta file ({ref})"


# Check that the contrasts specified in config.yaml are all in the treatment column
comparisons = pd.DataFrame(snakemake.params['contrasts'], columns=['contrast'])
comparisons = comparisons.contrast.str.split("_", expand=True) # split contrasts into case v control 
comparisons = comparisons.values.ravel() # make 1d array 
assert (np.isin(comparisons, metadata['treatment']).all()), f"treatments specified in config.yaml contrasts do not exist in samples.tsv. {comparisons}"


# Check that samples in fastq.tsv match those in metadata.tsv
if autofastq == True:
    # Check to see if fastq files match the metadata
    for sample in metadata['sampleID']:
        for n in [1,2]:
            fqpath = f"resources/reads/{sample}_{n}.fastq.gz"
            
            if os.path.exists(f"resources/alignments/{sample}.bam"):
                assert os.path.exists(fqpath), f"{sample} in 'samples.tsv' do not match a .fastq.gz file in the resources/reads/ directory, please rename or consider using the fastq table option"


# Check column names of gene_names.tsv
gene_names = pd.read_csv(snakemake.params['gene_names'], sep="\t")
colnames = ['GeneID', 'TranscriptID', 'GeneDescription', 'GeneName']
assert (gene_names.columns.isin(colnames)).all(), f"Column names of gene_names.tsv should be {colnames}"


# Check that the chromosomes are present in the gff file (read only seqid column)
gff_seqids = set()
with open(gffpath, "r") as gff_file:
    for line in gff_file:
        if not line or line.startswith("#"):
            continue
        gff_seqids.add(line.split("\t", 1)[0])
assert np.isin(contigs, list(gff_seqids)).all(), f"All provided chromosome names ({contigs}) are not present in the reference GFF file"