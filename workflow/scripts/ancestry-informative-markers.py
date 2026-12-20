#!/usr/bin/env python3

"""
A script to determine the proportion of Anopheles gambiae/coluzzii (and arabiensis)
alleles at Ancestry Informative Markers across the genome.
"""
import sys

if "snakemake" in globals():
    sys.stderr = open(snakemake.log[0], "w")

import rnaseqpoptools as rnaseqpop
import pandas as pd
import numpy as np
import zarr
from collections import defaultdict


def _score_aims_contig(geno, ref, alt, aim_positions, target_allele_1, target_allele_2, subpops, treatments):
    """Vectorized AIM scoring using integer allele matching (no string coercion or O(N^2) flips)."""
    geno_arr = np.asarray(geno)
    n_aims = len(aim_positions)
    scores_1 = {t: np.full(n_aims, np.nan, dtype=np.float64) for t in treatments}
    scores_2 = {t: np.full(n_aims, np.nan, dtype=np.float64) for t in treatments}

    if n_aims == 0:
        return scores_1, scores_2

    # Map each AIM's target alleles to VCF integer allele codes: 0=REF, 1..3=ALT[0..2], -2=absent
    def _allele_codes(target_alleles):
        codes = np.full(n_aims, -2, dtype=np.int16)
        ref_arr = np.asarray(ref)
        alt_arr = np.asarray(alt)
        t_arr = np.asarray(target_alleles)
        # Handle bytes vs str transparently
        if ref_arr.dtype.kind == "S":
            ref_arr = ref_arr.astype(str)
        if alt_arr.dtype.kind == "S":
            alt_arr = alt_arr.astype(str)
        if t_arr.dtype.kind == "S":
            t_arr = t_arr.astype(str)

        codes[ref_arr == t_arr] = 0
        n_alts = alt_arr.shape[1] if alt_arr.ndim == 2 else 0
        for a_idx in range(n_alts):
            match = (codes == -2) & (alt_arr[:, a_idx] == t_arr)
            codes[match] = a_idx + 1
        return codes

    code_1 = _allele_codes(target_allele_1)
    code_2 = _allele_codes(target_allele_2)

    for trt in treatments:
        idx = subpops.get(trt)
        if not idx:
            continue
        sub_gt = geno_arr[:, idx, :] if geno_arr.ndim == 3 else geno_arr[:, idx]
        axes = (1, 2) if sub_gt.ndim == 3 else (1,)
        valid = sub_gt != -1
        denom = valid.sum(axis=axes)
        has_calls = denom > 0

        if sub_gt.ndim == 3:
            c1 = code_1[:, None, None]
            c2 = code_2[:, None, None]
        else:
            c1 = code_1[:, None]
            c2 = code_2[:, None]

        hits_1 = (valid & (sub_gt == c1)).sum(axis=axes)
        hits_2 = (valid & (sub_gt == c2)).sum(axis=axes)
        np.divide(hits_1, denom, out=scores_1[trt], where=has_calls)
        np.divide(hits_2, denom, out=scores_2[trt], where=has_calls)

    return scores_1, scores_2


def run_aims_comparison(
    dataset,
    metadata,
    contigs,
    ploidy,
    qualflt,
    missingprop,
    zarr_path,
    allele_key_1,
    allele_key_2,
    species1,
    species2,
    suffix_1,
    suffix_2,
    chrom_tsv_template,
    chrom_fig_template,
    summary_tsv,
    n_aims_tsv,
    per_aim_tsv,
    whole_genome_fig,
    label,
):
    aims = zarr.open(zarr_path, mode="r")
    treatments = list(metadata["treatment"].unique())

    aims_chrom_1 = {}
    aims_chrom_2 = {}
    n_aims_per_chrom = {}
    all_1 = defaultdict(list)
    all_2 = defaultdict(list)
    ancestry_per_aim = {}

    for contig in contigs:
        path = f"results/variantAnalysis/vcfs/{dataset}.{contig}.vcf.gz"
        vcf, geno, acsubpops, pos, alts, depth, snpeff, subpops, pops = rnaseqpop.read_and_filter_vcf(
            path=path,
            contig=contig,
            samples=metadata,
            ploidy=ploidy,
            qualflt=qualflt,
            missingfltprop=missingprop,
        )
        aimspos = aims[contig]["POS"][:]
        aims_pos_mask, aims_mask_2 = pos.locate_intersection(aimspos)
        our_aims = pos[aims_pos_mask]
        print(
            f"\n In the data, across all samples there are {our_aims.shape[0]} "
            f"{label} Ancestry Informative markers on Chromosome {contig}"
        )

        aims_a1 = aims[contig][allele_key_1][:][aims_mask_2]
        aims_a2 = aims[contig][allele_key_2][:][aims_mask_2]

        mask = np.searchsorted(vcf["variants/POS"], pos)
        ref = vcf["variants/REF"][mask][aims_pos_mask]
        alt = vcf["variants/ALT"][mask][aims_pos_mask]
        geno_aims = geno.compress(aims_pos_mask, axis=0)

        scores_1, scores_2 = _score_aims_contig(
            geno_aims, ref, alt, our_aims, aims_a1, aims_a2, subpops, treatments
        )

        prop_1 = {}
        prop_2 = {}
        n_aims_per_sample = {}
        for trt in treatments:
            arr_1 = scores_1[trt]
            arr_2 = scores_2[trt]
            m1 = np.nanmean(arr_1) if arr_1.size else np.nan
            m2 = np.nanmean(arr_2) if arr_2.size else np.nan
            prop_1[trt] = m1
            prop_2[trt] = m2
            all_1[trt].append(m1)
            all_2[trt].append(m2)
            n_aims_per_sample[trt] = int(np.sum(~np.isnan(arr_1)))

        aims_chrom_1[contig] = prop_1
        aims_chrom_2[contig] = prop_2
        n_aims_per_chrom[contig] = n_aims_per_sample

        df_s1 = pd.DataFrame({trt: scores_1[trt] for trt in treatments}, index=our_aims).add_suffix(suffix_1)
        df_s2 = pd.DataFrame({trt: scores_2[trt] for trt in treatments}, index=our_aims).add_suffix(suffix_2)
        per_aim_df = pd.concat([df_s1, df_s2], axis=1)
        per_aim_df["contig"] = contig
        ancestry_per_aim[contig] = per_aim_df

        df_1 = pd.DataFrame.from_dict(prop_1, orient="index", columns=[f"AIM_fraction_{species2}"])
        df_2 = pd.DataFrame.from_dict(prop_2, orient="index", columns=[f"AIM_fraction_{species1}"])
        perchromdf = df_1.merge(df_2, left_index=True, right_index=True)
        aimsperchromdf = pd.DataFrame.from_dict(n_aims_per_sample, orient="index", columns=["n_AIMs"])

        perchromdf.to_csv(chrom_tsv_template.format(contig=contig), sep="\t", index=True)
        rnaseqpop.plot_aims(
            perchromdf,
            aimsperchromdf,
            species1=species1,
            species2=species2,
            figtitle=chrom_fig_template.format(contig=contig),
            total=False,
        )

    n_aims_flipped = rnaseqpop.flip_dict(n_aims_per_chrom)
    pd.concat(ancestry_per_aim, axis=0).to_csv(per_aim_tsv, sep="\t")

    avg_1 = {k: np.nanmean(v) for k, v in all_1.items()}
    avg_2 = {k: np.nanmean(v) for k, v in all_2.items()}

    df1 = pd.DataFrame.from_dict(avg_1, orient="index", columns=[f"AIM_fraction_{species2}"])
    df2 = pd.DataFrame.from_dict(avg_2, orient="index", columns=[f"AIM_fraction_{species1}"])
    n_aimsdf = pd.DataFrame.from_dict(n_aims_flipped)
    n_aimsdf.to_csv(n_aims_tsv, sep="\t", index=True)

    summary_df = df1.merge(df2, left_index=True, right_index=True)
    summary_df.to_csv(summary_tsv, sep="\t", index=True)
    rnaseqpop.plot_aims(
        summary_df,
        n_aimsdf,
        species1=species1,
        species2=species2,
        figtitle=whole_genome_fig,
        total=True,
    )


def main():
    dataset = snakemake.params["dataset"]
    metadata = rnaseqpop.load_metadata(snakemake.input["metadata"])
    metadata = metadata.sort_values(by="species").reset_index(drop=True)
    contigs = snakemake.params["contigs"]
    ploidy = snakemake.params["ploidy"]
    qualflt = snakemake.params["qualflt"]
    missingprop = snakemake.params["missingprop"]

    run_aims_comparison(
        dataset=dataset,
        metadata=metadata,
        contigs=contigs,
        ploidy=ploidy,
        qualflt=qualflt,
        missingprop=missingprop,
        zarr_path=snakemake.input["aims_zarr_gambcolu"],
        allele_key_1="gamb_allele",
        allele_key_2="colu_allele",
        species1="coluzzii",
        species2="gambiae",
        suffix_1="_gamb",
        suffix_2="_colu",
        chrom_tsv_template="results/variantAnalysis/ancestry/AIM_fraction_{contig}.tsv",
        chrom_fig_template="AIM_fraction_{contig}",
        summary_tsv="results/variantAnalysis/ancestry/AIMs_summary.tsv",
        n_aims_tsv="results/variantAnalysis/ancestry/n_AIMS_per_chrom.tsv",
        per_aim_tsv="results/variantAnalysis/ancestry/ancestryScorePerAim.tsv",
        whole_genome_fig="AIM_fraction_whole_genome",
        label="gamb-colu",
    )

    if metadata["species"].isin(["arabiensis"]).any():
        run_aims_comparison(
            dataset=dataset,
            metadata=metadata,
            contigs=contigs,
            ploidy=ploidy,
            qualflt=qualflt,
            missingprop=missingprop,
            zarr_path=snakemake.input["aims_zarr_arab"],
            allele_key_1="gambcolu_allele",
            allele_key_2="arab_allele",
            species1="arabiensis",
            species2="gambiae",
            suffix_1="_gamb",
            suffix_2="_arab",
            chrom_tsv_template="results/variantAnalysis/ancestry/AIM_fraction_{contig}.arab.tsv",
            chrom_fig_template="AIM_fraction_arab_{contig}",
            summary_tsv="results/variantAnalysis/ancestry/AIMs_summary_arab.tsv",
            n_aims_tsv="results/variantAnalysis/ancestry/n_AIMS_per_chrom_arab.tsv",
            per_aim_tsv="results/variantAnalysis/ancestry/ancestryScorePerAim_arab.tsv",
            whole_genome_fig="AIM_fraction_whole_genome_arab",
            label="gamb-arab",
        )


if __name__ == "__main__" and "snakemake" in globals():
    main()
