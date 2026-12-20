#!/usr/bin/env python3

"""
A script to perform Fst and population branch statistic analysis by gene on genotype data
"""
import sys
sys.stderr = open(snakemake.log[0], "w")

import rnaseqpoptools as rnaseqpop
import pandas as pd
import numpy as np
import allel
from scipy import stats
from functools import partial, reduce
import warnings
warnings.filterwarnings('ignore') # suppress numpy runtime warnings, this is a bit dangerous, should be removed for release or resolve source of warnings

# snakemake inputs and params
dataset = snakemake.params['dataset']
metadata_path = snakemake.input['metadata']
metadata = rnaseqpop.load_metadata(metadata_path)
gffpath = snakemake.input['gff']
pbs = snakemake.params['pbs']
pbscomps = snakemake.params['pbscomps']
contigs = snakemake.params['contigs']
ploidy = snakemake.params['ploidy']
numbers = rnaseqpop.get_numbers_dict(ploidy)
missingprop = snakemake.params['missingprop']

# gff
features = allel.gff3_to_dataframe(gffpath,
                       attributes=["ID", "description"])
gff = features[features.type == 'gene']
# gene names file, rename
gene_names = pd.read_csv(snakemake.input['geneNames'], sep="\t").drop(columns=['TranscriptID']).drop_duplicates()

### main ####
# Read in list of contrasts
comparisons = [c.split("_") for c in snakemake.params['DEcontrasts']]

print(f"The pairwise comparisons for Fst are {comparisons}")

fstbychrom={}
if pbs: pbsbychrom={}
tajdbychrom={}
gdivbychrom = {}
dxybychrom = {}

for contig in contigs:

    # path to vcf
    path = f"results/variantAnalysis/vcfs/{dataset}.{contig}.vcf.gz"
    # function to read in vcfs and associated SNP data
    vcf, geno, acsubpops, pos, alts, depth, snpeff, subpops, pops = rnaseqpop.read_and_filter_vcf(path=path,
                                                               contig=contig, 
                                                               samples=metadata,
                                                               ploidy=ploidy,
                                                               qualflt=30,
                                                               missingfltprop=missingprop,
                                                               need_snpeff=False)
    # subset gff to appropriate contig
    genes = gff[gff.seqid == contig].sort_values('start').reset_index(drop=True)

    ### Average Fst, pbs, tajima d for each gene
    pos_arr = np.asarray(pos)
    gene_ids = genes['ID'].to_numpy()
    gene_starts = genes['start'].to_numpy()
    gene_ends = genes['end'].to_numpy()
    los = np.searchsorted(pos_arr, gene_starts, side='left')
    his = np.searchsorted(pos_arr, gene_ends, side='right')

    comp_names = [f"{c1}_{c2}" for c1, c2 in comparisons]
    pbs_tuples = [pbscomp.split("_") for pbscomp in pbscomps] if pbs is True else []

    retained_ids = []
    n_list = []
    mid_list = []
    fst_cols = {name: [] for name in comp_names}
    se_cols = {name: [] for name in comp_names}
    dxy_cols = {name: [] for name in comp_names}
    tajd_cols = {subpop: [] for subpop in subpops}
    gdiv_cols = {subpop: [] for subpop in subpops}
    pbs_cols = {pbscomp: [] for pbscomp in pbscomps} if pbs is True else {}

    # loop through each gene and calculate fst, pbs, tajimas d, or sequence diversity for each comparison
    for ID, start, end, lo, hi in zip(gene_ids, gene_starts, gene_ends, los, his):
        nsnps = int(hi - lo)

        # if there are less than 2 snps in this gene then skip to next in loop
        if nsnps < 2:
            continue

        retained_ids.append(ID)
        n_list.append(nsnps)
        mid_list.append((start + end) / 2)

        genepos = pos[lo:hi]

        # fst and dxy per gene between each comparison
        for (comp1, comp2), name in zip(comparisons, comp_names):
            ac1 = acsubpops[comp1][lo:hi]
            ac2 = acsubpops[comp2][lo:hi]

            fst_val, se_val, _, _ = allel.average_hudson_fst(ac1, ac2, blen=1)
            fst_cols[name].append(fst_val)
            se_cols[name].append(se_val)
            dxy_cols[name].append(allel.sequence_divergence(genepos, ac1, ac2))

        # tajimas d and sequence diversity per gene for each subpop(i.e treatment)
        for subpop in subpops:
            ac = acsubpops[subpop][lo:hi]
            tajd_cols[subpop].append(allel.tajima_d(ac=ac, pos=genepos))
            gdiv_cols[subpop].append(allel.sequence_diversity(ac=ac, pos=genepos))

        # pbs for each gene for each pbc comparison as defined in config.yaml
        if pbs is True:
            for pbscomp, (pop1, pop2, outpop) in zip(pbscomps, pbs_tuples):
                pbs_val, _, _, _ = rnaseqpop.mean_pbs(
                    acsubpops[pop1][lo:hi],
                    acsubpops[pop2][lo:hi],
                    acsubpops[outpop][lo:hi],
                    window_size=1,
                    normalise=True,
                )
                pbs_cols[pbscomp].append(pbs_val)

    print(f"Chromosome {contig} complete...\n")
    for name in comp_names:
        a = np.asarray(fst_cols[name], dtype=float)
        print(f"Overall Fst (averaged across genes) for chromosome {contig} between {name} is {np.nanmean(a)}")

    # Build per-statistic DataFrames directly without chained outer merges
    ndf = pd.DataFrame({'GeneID': retained_ids, 'nSNPs': n_list})
    posdf = pd.DataFrame({'GeneID': retained_ids, 'Gene_midpoint': mid_list})

    fst_data = {'GeneID': retained_ids}
    dxy_data = {'GeneID': retained_ids}
    for name in comp_names:
        fst_data[f"{name}_zFst"] = fst_cols[name]
        dxy_data[f"{name}_dxy"] = dxy_cols[name]
    for name in comp_names:
        fst_data[f"{name}_SE"] = se_cols[name]
    fst_allcomparisons = pd.DataFrame(fst_data)
    fst_allcomparisons['contig'] = contig
    dxy_allcomparisons = pd.DataFrame(dxy_data)
    dxy_allcomparisons['contig'] = contig

    tajd_data = {'GeneID': retained_ids}
    gdiv_data = {'GeneID': retained_ids}
    for subpop in subpops:
        tajd_data[f"{subpop}_Tajima_d"] = tajd_cols[subpop]
        gdiv_data[f"{subpop}_SeqDiv"] = gdiv_cols[subpop]
    tajdall = pd.DataFrame(tajd_data)
    gdivall = pd.DataFrame(gdiv_data)
    tajdall['contig'] = contig
    gdivall['contig'] = contig

    if pbs is True:
        pbs_data = {'GeneID': retained_ids}
        for pbscomp in pbscomps:
            pbs_data[f"{pbscomp}PBS"] = pbs_cols[pbscomp]
        pbs_allcomparisons = pd.DataFrame(pbs_data)
        pbs_allcomparisons['contig'] = contig

    common_meta = gene_names.merge(ndf, on='GeneID', how='inner').merge(posdf, on='GeneID', how='inner')
    fstbychrom[contig] = fst_allcomparisons.merge(common_meta, on='GeneID', how='inner')
    tajdbychrom[contig] = tajdall.merge(common_meta, on='GeneID', how='inner')
    gdivbychrom[contig] = gdivall.merge(common_meta, on='GeneID', how='inner')
    dxybychrom[contig] = dxy_allcomparisons.merge(common_meta, on='GeneID', how='inner')
    if pbs is True:
        pbsbychrom[contig] = pbs_allcomparisons.merge(common_meta, on='GeneID', how='inner')
    

## Concatenate chromosome dfs to one big data frame and remove duplicates
fstall = pd.concat(fstbychrom.values(), ignore_index=True).drop_duplicates()
tajdall = pd.concat(tajdbychrom.values(), ignore_index=True).drop_duplicates()
gdivall = pd.concat(gdivbychrom.values(), ignore_index=True).drop_duplicates()
dxyall = pd.concat(dxybychrom.values(), ignore_index=True).drop_duplicates()

# Write to csv
fstall.to_csv(f"results/variantAnalysis/selection/FstPerGene.tsv", index=False, sep="\t")
tajdall.to_csv(f"results/variantAnalysis/selection/TajimasDPerGene.tsv", index=False, sep="\t")
gdivall.to_csv(f"results/variantAnalysis/diversity/SequenceDivPerGene.tsv", index=False, sep="\t")
dxyall.to_csv(f"results/variantAnalysis/diversity/DxyPerGene.tsv", index=False, sep="\t")

if pbs is True:
    pbsall = pd.concat(pbsbychrom.values(), ignore_index=True).drop_duplicates()
    pbsall.to_csv(f"results/variantAnalysis/selection/PbsPerGene.tsv", index=False, sep="\t")
