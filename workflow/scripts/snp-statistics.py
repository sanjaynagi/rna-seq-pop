#!/usr/bin/env python3

"""
A script to calculate various SNP statistics, windowed population genetic statistics (Fst, PBS) and PCA.
Currently not modularised further to reduce the repetition of loading and filtering VCFs (which is slow). 
"""

import sys
sys.stderr = open(snakemake.log[0], "w")

import pandas as pd
import numpy as np
import allel
import rnaseqpoptools as rnaseqpop

# Read in parameters from snakemake
dataset = snakemake.params['dataset']
metadata = rnaseqpop.load_metadata(snakemake.input['metadata'])
metadata = metadata.sort_values(by='species')
contigs = snakemake.params['contigs']
ploidy = snakemake.params['ploidy']
numbers = rnaseqpop.get_numbers_dict(ploidy)
qualflt = snakemake.params['qualflt']
missingprop = snakemake.params['missingprop']
gffpath = snakemake.input['gff']

# load gff
features = allel.gff3_to_dataframe(gffpath,
                        attributes=["ID", "Parent", "description"])

# define functions
def isnotmissing(gn):
    """
    Function to check if missing values are present at a SNP
    """
    return((gn != -1).all())

#initialise dicts
snpsPerGff = {}
total_snps_per_chrom = {}
snps_per_gene_allchroms = {}
snpeffdict = {}

seqdivdictchrom = {}
thetadictchrom = {}
coefdictchrom= {}

for i, contig in enumerate(contigs):
    
    # Read in and Filter VCF
    path = f"results/variantAnalysis/vcfs/{dataset}.{contig}.vcf.gz"
    vcf, geno, acsubpops, pos, alts, depth, snpeff, subpops, populations = rnaseqpop.read_and_filter_vcf(path=path,
                                                           contig=contig,
                                                           samples=metadata,
                                                           ploidy=ploidy,
                                                           qualflt=qualflt,
                                                           missingfltprop=missingprop,
                                                           need_ac_subpops=False)
    # Store total SNPs per chromosome
    # And summaries from SnpEff
    total_snps_per_chrom[contig] = geno.shape[0]
    snpeffdict[contig] = snpeff[1].value_counts(normalize=True)

    # Plot SNP density
    rnaseqpop.plot_density(pos, 
                window_size=100000, 
                title=f"Variant Density | {dataset} | Chromosome {contig}", 
                path=f"results/variantAnalysis/diversity/{dataset}_SNPdensity_{contig}.svg")

    ######## SNP counts per gene ########
    # Subset GFF to appropriate chromosome
    gff = features.query("seqid == @contig").sort_values('start').reset_index(drop=True)
    genes = gff.query("type == 'gene'")
    
    ## Proportion SNPs per GFF feature
    snpsPerGff[contig] = rnaseqpop.get_snp_gff_stats(gff,  pos)
    snpsPerGff[contig]['chromosome'] = contig

    ## Calculate missing SNPs per sample and SNPs per gene using vectorized prefix sums
    pop_to_idx = {}
    for idx, pop in enumerate(populations):
        pop_to_idx.setdefault(pop, idx)
    sample_ids = metadata['sampleID'].tolist()
    sample_cols = np.array([pop_to_idx[s] for s in sample_ids], dtype=np.intp)
    geno_arr = np.asarray(geno)
    if geno_arr.ndim == 3:
        present_matrix = (geno_arr[:, sample_cols, :] != -1).all(axis=2)
    else:
        present_matrix = geno_arr[:, sample_cols] != -1

    cs = np.zeros((present_matrix.shape[0] + 1, present_matrix.shape[1]), dtype=np.int64)
    np.cumsum(present_matrix, axis=0, out=cs[1:])

    pos_arr = np.asarray(pos)
    los = np.searchsorted(pos_arr, genes['start'].to_numpy(), side='left')
    his = np.searchsorted(pos_arr, genes['end'].to_numpy(), side='right')
    counts_matrix = cs[his] - cs[los]

    snps_per_gene_allchroms[contig] = pd.DataFrame(
        counts_matrix, index=genes['ID'].to_numpy(), columns=sample_ids
    )

snpsPerGff = pd.concat(snpsPerGff).reset_index().rename(columns={'level_1':'feature'})
snpsPerGff = snpsPerGff.groupby('feature').agg({'ReferenceGenomeProportion': 'mean', 'called':'sum', 'proportion': 'mean', 'total':'sum'})
snpsPerGff.to_csv(snakemake.output['snpsPerGenomicFeature'], sep="\t", index=True)

# Total SNPs per contig, all samples
totalsnpsdf = pd.DataFrame.from_dict(total_snps_per_chrom, orient='index', columns=['Total_SNPs'])
totalsnpsdf.to_csv(f"results/variantAnalysis/SNPstats/totalSNPs.tsv", sep="\t", index=True)

# SNPcount per gene
snpcountsdf = pd.concat(snps_per_gene_allchroms)  
snpcountsdf.to_csv("results/variantAnalysis/SNPstats/nSNPsPerGene.tsv", sep="\t", index=True)
genesNoSNPs = pd.DataFrame((snpcountsdf == 0).sum(axis=0), columns=['Genes with zero SNPs'])
genesNoSNPs.to_csv("results/variantAnalysis/SNPstats/nGenesZeroSNPs.tsv", sep="\t", index=True)

# snpEff summary
snpeffdf = pd.concat(snpeffdict)
snpeffdf.to_csv("results/variantAnalysis/SNPstats/snpEffProportions.tsv", sep="\t", index=True)