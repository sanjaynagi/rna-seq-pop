import allel
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from collections import defaultdict

def _scaled_font(n_items, min_size=6, max_size=18, base=42):
    n_items = max(int(n_items), 1)
    return float(np.clip(base / np.sqrt(n_items), min_size, max_size))


def _plot_empty_heatmap(path, figsize, message="No variant data available", dpi=300):
    plt.figure(figsize=figsize)
    plt.text(0.5, 0.5, message, ha="center", va="center", fontsize=14)
    plt.axis("off")
    for p in ([path] if isinstance(path, (str, os.PathLike)) else path):
        plt.savefig(p, bbox_inches="tight", dpi=dpi)
    plt.close()


def load_metadata(metadata_path):
    # load panel metadata
    if metadata_path.endswith('.xlsx'):
        metadata = pd.read_excel(metadata_path, engine='openpyxl')
    elif metadata_path.endswith('.tsv'):
        metadata = pd.read_csv(metadata_path, sep="\t")
    elif metadata_path.endswith('.csv'):
        metadata = pd.read_csv(metadata_path, sep=",")
    else:
        raise ValueError("Metadata file must be .xlsx or .csv")
    return metadata


def plot_windowed(statName, cohortText, cohortNoSpaceText, values, midpoints, prefix, contig, ylim, colour, save=True):

    """
    Saves to .tsv and plots windowed statistics
    """
    
    assert midpoints.shape == values.shape, f"arrays not same shape, midpoints shape - {midpoints.shape}, value shape - {values.shape}"
    
    if save:
        # store windowed statistics as .tsv 
        df = pd.DataFrame({'midpoint':midpoints, statName:values})
        df.to_csv(f"{prefix}/{cohortNoSpaceText}.{statName}.{contig}.tsv", sep="\t", index=False)

    xtick = np.arange(0, midpoints.max(), 2000000)
    ylim = np.max([ylim, values.max()])
    plt.figure(figsize=[16,8])
    sns.lineplot(x=midpoints, y=values, color=colour, linewidth=3)
    plt.xlim(0, midpoints.max()+1000)
    plt.ylim(0, ylim)
    plt.yticks(fontsize=14)
    plt.xticks(xtick, rotation=45, ha='right', fontsize=14)
    plt.ticklabel_format(style='plain', axis='x')
    plt.title(f"{statName} | {cohortText} | Chromosome {contig}", fontdict={'fontsize':20})
    if save: plt.savefig(f"{prefix}/{cohortNoSpaceText}.{statName}.{contig}.svg",format="svg", dpi=300)
    if save: plt.savefig(f"{prefix}/{cohortNoSpaceText}.{statName}.{contig}.pdf",format="pdf", dpi=300)
    plt.close()

    

def plot_rectangular(voiFreqTable, path, annot=True, xlab="Sample", ylab="Variant Of Interest", title=None, figsize=[10,10], cbar=True, vmax=None, rotate=True, cmap=sns.cubehelix_palette(start=.5, rot=-.75, as_cmap=True), dpi=300):
    if voiFreqTable is None or voiFreqTable.empty:
        _plot_empty_heatmap(path=path, figsize=figsize, dpi=dpi)
        return

    n_rows = voiFreqTable.shape[0]
    n_cols = voiFreqTable.shape[1]
    annot_fontsize = _scaled_font(n_rows, min_size=6, max_size=18, base=42)
    xtick_fontsize = _scaled_font(n_cols, min_size=8, max_size=16, base=38)
    ytick_fontsize = _scaled_font(n_rows, min_size=8, max_size=14, base=32)

    plt.figure(figsize=figsize)
    sns.heatmap(voiFreqTable, cmap=cmap, vmax=vmax, cbar=cbar,
                   linewidths=0.8, linecolor="white", annot=annot, fmt='', annot_kws={"size": annot_fontsize})
    if title != None: plt.title(title, pad=10)
    
    if rotate:
        plt.xticks(fontsize=xtick_fontsize, rotation=45, ha='right', rotation_mode="anchor")
    else:
        plt.xticks(fontsize=xtick_fontsize)
        
    plt.yticks(fontsize=ytick_fontsize)
    plt.xlabel(xlab, fontdict={'fontsize':14}, labelpad=20)
    plt.ylabel(ylab, fontdict={'fontsize':14})
    for p in ([path] if isinstance(path, (str, os.PathLike)) else path):
        plt.savefig(p, bbox_inches='tight', dpi=dpi)
    plt.close()
    
def get_allele_freq_table(muts, Path, var="sample", mean_=False, lowCov=10, id_col="Name"):
    freq_frames = []
    cov_frames = []
    cov_var = "cov" if mean_== False else "cov_mean"

    if id_col not in muts.columns:
        raise ValueError(f"id_col '{id_col}' is not present in mutation table.")

    if mean_:
        row_iter = zip(muts[id_col], muts["Name"], muts["Gene"])
    else:
        row_iter = ((mid, mname, None) for mid, mname in zip(muts[id_col], muts["Name"]))

    for mut_id, mut_name, mut_gene in row_iter:
        mut_id = str(mut_id)
        mut_name = str(mut_name)
        csv_path = Path.format(mut=mut_id, mut_id=mut_id, name=mut_name)
        if not os.path.exists(csv_path):
            continue

        df = pd.read_csv(csv_path)
        if df.empty:
            continue

        if mean_:
            df['gene'] = mut_gene
        df['name'] = df['chrom'].astype(str) + ":"+ df['pos'].astype(str) + "  " + df['gene'].astype(str) + " | " + df['mutation'].astype(str)
        df['frequency'] = df.filter(like="proportion").sum(axis=1)
        if var not in df.columns or cov_var not in df.columns:
            continue
        freq_frames.append(df[['name', var, 'frequency']])
        cov_frames.append(df[['name', var, cov_var]])

    if not freq_frames or not cov_frames:
        return (pd.DataFrame(), pd.DataFrame())

    voiData = pd.concat(freq_frames, ignore_index=True)
    covData = pd.concat(cov_frames, ignore_index=True)
    voiFreqTable = voiData.pivot_table(index="name", columns=var, values="frequency", aggfunc="first").round(2)
    voiCovTable = covData.pivot_table(index="name", columns=var, values=cov_var, aggfunc="first").round(2)

    annotTable = voiFreqTable.map(_format_annot_value)
    asteriskTable = pd.DataFrame(
        np.where(voiCovTable.notna() & (voiCovTable < lowCov), "*", ""),
        index=voiCovTable.index,
        columns=voiCovTable.columns,
    )
    annotTable = annotTable + asteriskTable
    return(voiFreqTable, annotTable)

def _format_annot_value(x):
    if pd.isna(x):
        return ""
    if x == 1:
        return "1"
    if x == 0:
        return "0"
    return f"{x:.2f}".rstrip("0").rstrip(".")

def plot_two_rectangular(FreqTable1, annotdf1, FreqTable2, annotdf2, path, ylab="Variant Of Interest", annotFontsize=50, ylabfontsize=28 ,ytickfontsize=18, title1=None, title2=None, figsize=[20,10], ratio='auto', vmax=None, rotate=True, cmap=sns.cubehelix_palette(start=.5, rot=-.75, as_cmap=True), dpi=100):
    if FreqTable1 is None or FreqTable1.empty or FreqTable2 is None or FreqTable2.empty:
        _plot_empty_heatmap(path=path, figsize=figsize, dpi=dpi)
        return
    
    if ratio=='auto':
        ratio=[FreqTable1.shape[1],FreqTable2.shape[1]]
    else:
        ratio=[2,1]
        
    ## Load subplots
    fig, ax = plt.subplots(1,2, figsize=figsize, constrained_layout=True, gridspec_kw={'width_ratios': ratio})
    if title1 != None: ax[0].set_title(title1, fontsize=28)
    ## First heatmap
    sns.heatmap(ax=ax[0],
                data=FreqTable1, 
                cmap=cmap, 
                vmax=vmax, 
                cbar=False,
                linewidths=0.8,
                linecolor="white",
                annot=annotdf1,
                fmt = '', 
                annot_kws={"size": _scaled_font(len(FreqTable1), min_size=6, max_size=16, base=40)})
    ax[0].set(xlabel="")
    plt.setp(ax[0].get_xticklabels(), fontsize=_scaled_font(FreqTable1.shape[1], min_size=8, max_size=16, base=36), rotation=45, ha='right', rotation_mode="anchor")
    ax[0].set_ylabel(ylab, fontsize=ylabfontsize)
    plt.xlabel(None)     
    plt.setp(ax[0].get_yticklabels(), fontsize=_scaled_font(FreqTable1.shape[0], min_size=8, max_size=16, base=30))
    
    ## Second heatmap
    sns.heatmap(ax=ax[1],
                data=FreqTable2, 
                cmap=cmap, 
                vmax=vmax, 
                cbar=True,
                linewidths=0.8,
                linecolor="white",
                annot=annotdf2, 
                yticklabels=False, 
                fmt = '', 
                annot_kws={"size": _scaled_font(len(FreqTable2), min_size=6, max_size=16, base=40)})
    
    plt.setp(ax[1].get_xticklabels(), fontsize=_scaled_font(FreqTable2.shape[1], min_size=8, max_size=16, base=36), rotation=45, ha='right', rotation_mode="anchor")
    ax[1].set(xlabel="", ylabel="")
    if title2 != None: plt.title(title2, fontsize=28)
    if path != None:
        for p in ([path] if isinstance(path, (str, os.PathLike)) else path):
            plt.savefig(p, bbox_inches='tight', dpi=dpi)
    plt.close(fig)

    

# get indices of duplicate names
def list_duplicates(seq):
    """
    This function will find duplicate records and record their index 
    """
    tally = defaultdict(list)
    for i,item in enumerate(seq):
        tally[item].append(i)
    return (tally)

def replace_with_dict2_generic(ar, dic, assume_all_present=False):
    """
    This function replaces values in a numpy array depending on a supplied dictionary
    """
    # Extract out keys and values
    k = np.array(list(dic.keys()))
    v = np.array(list(dic.values()))

    # Get argsort indices
    sidx = k.argsort()

    ks = k[sidx]
    vs = v[sidx]
    idx = np.searchsorted(ks,ar)

    if assume_all_present==0:
        idx[idx==len(vs)] = 0
        mask = ks[idx] == ar
        return np.where(mask, vs[idx], ar)
    else:
        return vs[idx]
        
def get_colour_dict(populations, palette="Set1"):
    """
    This function creates a colour palette for a provided list, returning a dict
    """

    cmap = plt.get_cmap(palette, len(np.unique(populations)))    # PiYG
    colors = []
    for i in range(cmap.N):
        rgb = cmap(i)[:3] # will return rgba, we take only first 3 so we get rgb
        colors.append(matplotlib.colors.rgb2hex(rgb))

    pop_colours = {A: B for A, B in zip(np.unique(populations), colors)}
    return(pop_colours)


def get_numbers_dict(ploidy):
    numbers = {
        'samples':1,
        'variants/CHROM': 1,
        'variants/POS': 1,
        'variants/ID': 1,
        'variants/REF': 1,
        'variants/ALT': 'A',
        'variants/QUAL': 1,
        'variants/DP': 1,
        'variants/AN': 1,
        'variants/AC': 'A',
        'variants/AF': 'A',
        'variants/MQ': 1,
        'variants/ANN': 1,
        'calldata/DP': 1,
        'calldata/GT': ploidy,
        'calldata/GQ': 1,
        'calldata/HQ': 2,
        'calldata/AD': 'R',
        'calldata/MQ0': 1,
        'calldata/MQ': 1,
        }
    return(numbers)


def read_and_filter_vcf(
    path,
    contig,
    samples,
    ploidy,
    qualflt=30,
    missingfltprop=0.6,
    verbose=False,
    fields=None,
    need_ac_subpops=True,
    need_snpeff=True,
    return_mask=False,
):

    """
    This function reads a VCF file, and filters it to a given quality and missingness proportion
    """
    numbers = get_numbers_dict(ploidy)
    if fields is None:
        fields = ['calldata/*', 'variants/*', 'samples']
    
    print(f"\n-------------- Reading VCF for chromosome {contig} --------------")
    vcf = allel.read_vcf(path, 
                      numbers=numbers,
                      fields=fields)
    
    #get sample names and indices
    samplenames = vcf['samples']
    sample_to_treatment = {}
    for sid, trt in zip(samples['sampleID'], samples['treatment']):
        sample_to_treatment.setdefault(sid, trt)
    ind = defaultdict(list)
    for s, name in enumerate(samplenames):
        ind[sample_to_treatment[name]].append(s)
    subpops = dict(ind)

    if verbose: print(subpops, "\n")
    
    print(f"------- Filtering VCF at QUAL={qualflt} and missingness proportion of {missingfltprop} -------")
    #apply quality filters
    qual = vcf['variants/QUAL']
    passfilter = qual >= qualflt
    print(f"QUAL filter will retain {passfilter.sum()} SNPs retained out of {passfilter.shape[0]} for chromosome {contig}")

    # missingness filters: count called alleles (non-missing >= 0) without allocating AlleleCountsArray
    gt = vcf['calldata/GT']
    if gt.ndim == 3:
        snpcounts = (gt >= 0).sum(axis=(1, 2))
    else:
        snpcounts = (gt >= 0).sum(axis=1)
    missingflt = snpcounts.max()*missingfltprop # must have at least 1/p alleles present
    missingness_flt = snpcounts >= missingflt
    print(f"Missingness filter will retain {missingness_flt.sum()} SNPs out of {missingness_flt.shape[0]} for chromosome {contig}")

    passfilter = np.logical_and(passfilter, missingness_flt)
    print(f"The combined filter will retain {passfilter.sum()} SNPs out of {passfilter.shape[0]} for chromosome {contig}")
    
    if ploidy == 1:
        geno = allel.HaplotypeArray(gt.compress(passfilter, axis=0))
    else: 
        geno = allel.GenotypeArray(gt.compress(passfilter, axis=0))

    pos = allel.SortedIndex(vcf['variants/POS'].compress(passfilter, axis=0))     
    depth = vcf['variants/DP'].compress(passfilter, axis=0) if 'variants/DP' in vcf else None
    alts = vcf['variants/ALT'][passfilter] if 'variants/ALT' in vcf else None
    #extract snpeff info only for passing variants
    if need_snpeff and 'variants/ANN' in vcf:
        snpeff = pd.Series(vcf['variants/ANN'][passfilter]).str.split("|", expand=True)
    else:
        snpeff = None
    
    ac_subpops = geno.count_alleles_subpops(subpops) if need_ac_subpops else None
    
    if return_mask:
        return(vcf, geno, ac_subpops, pos, alts, depth, snpeff, subpops, samplenames, passfilter)
    return(vcf, geno, ac_subpops, pos, alts, depth, snpeff, subpops, samplenames)
    

def mean_pbs(ac1, ac2, ac3, window_size, normalise):
    """
    This function calculate PBS on allele counts arrays and then takes the mean of all pbs values.
    """
    #pbs per variant
    pbs = allel.pbs(ac1, ac2, ac3, window_size=window_size, normed=normalise)
    #get average of all pbs values (will be per gene)
    meanpbs = np.nanmean(pbs)
    
    _, se, stats = allel.stats.misc.jackknife(pbs, statistic=lambda n: np.mean(n))
    
    return(meanpbs, se, pbs, stats)


def windowed_diversity(geno, pos, subpops, statistic='pi', window_size=20000):
    ### Estimate in windows separately
    pi_dict = {}
    for pop, idx in subpops.items():
        ac = geno.take(idx, axis=1).count_alleles()
        if statistic == 'pi':
            pi, windows, d, f = allel.windowed_diversity(pos, ac, size=window_size)
        elif statistic == 'theta':
            pi, windows, d, f = allel.windowed_watterson_theta(pos, ac, size=window_size)
        else:
            assert "statistic is neither pi or theta"
        pi_dict[pop] = pd.DataFrame(pi).rename(columns={0:statistic})

    pi = pd.concat(pi_dict).reset_index().rename(columns={'level_0':'treatment'})
    return(pi)

def diversity_ci_table(div_dict, statistic='pi'):
    div_stat = pd.concat(div_dict)
    stats = div_stat.groupby(['treatment'])[statistic].agg(['mean', 'count', 'std'])

    margin = 1.96 * stats['std'] / np.sqrt(stats['count'])
    stats['ci95_hi'] = stats['mean'] + margin
    stats['ci95_lo'] = stats['mean'] - margin
    return(stats)













def flip_dict(dict_):
    """
    Inverts a nested dictionary
    """
    flipped = defaultdict(dict)
    for key, val in dict_.items():
        for subkey, subval in val.items():
            flipped[subkey][key] = subval
    return(flipped)

def ld_prune(gn, size, step, threshold=.1, n_iter=1):
    """
    Performs LD pruning, originally from Alistair Miles' blog. 
    """
    for i in range(n_iter):
        loc_unlinked = allel.locate_unlinked(gn, size=size, step=step, threshold=threshold)
        n = np.count_nonzero(loc_unlinked)
        n_remove = gn.shape[0] - n
        print('iteration', i+1, 'retaining', n, 'removing', n_remove, 'variants')
        gn = gn.compress(loc_unlinked, axis=0)
    return gn

def plot_ld(gn, title):
    m = allel.rogers_huff_r(gn) ** 2
    ax = allel.plot_pairwise_ld(m)
    ax.set_title(title)

def plot_density(pos, window_size, title, path):
    
    fig, ax = plt.subplots(figsize=(30, 10))
    sns.despine(ax=ax, offset=5)
    y, windows = allel.windowed_count(pos, size=window_size)
    x = np.mean(windows, axis=1)
    ax.plot(x, y/window_size)
    ax.set_ylabel('Density (bp$^{-1}$)')
    ax.set_xlabel('Position (bp)')
    if title:
        ax.set_title(title)
    fig.savefig(path)

def legend_without_duplicate_labels(ax, **kwargs):
    handles, labels = ax.get_legend_handles_labels()
    seen = set()
    unique = []
    for h, l in zip(handles, labels):
        if l not in seen:
            seen.add(l)
            unique.append((h, l))
    ax.legend(*zip(*unique), **kwargs)

def plot_pca_coords(coords, model, pc1, pc2, ax, sample_population, samples, pop_colours):
        sns.despine(ax=ax, offset=5)
        x = coords[:, pc1]
        y = coords[:, pc2]
        sample_to_treatment = {}
        for sid, trt in zip(samples['sampleID'], samples['treatment']):
            sample_to_treatment.setdefault(sid, trt)
        treatments = np.array([sample_to_treatment[pop] for pop in sample_population])
        for treatment in dict.fromkeys(treatments):
            flt = treatments == treatment
            ax.plot(x[flt], y[flt], marker='o', linestyle=' ', color=pop_colours[treatment], 
                    label=treatment, markersize=14, mec='k', mew=.5)

        #texts = [plt.text(x[i], y[i], pop, fontsize='small', ha='center', va='center') for i, pop in enumerate(sample_population)]
        #adjust_text(texts)

        ax.set_xlabel('PC%s (%.1f%%)' % (pc1+1, model.explained_variance_ratio_[pc1]*100))
        ax.set_ylabel('PC%s (%.1f%%)' % (pc2+1, model.explained_variance_ratio_[pc2]*100))

def fig_pca(coords, model, title, path, samples, pop_colours,sample_population=None):
        if sample_population is None:
            sample_population = samples['sampleID'].values
        # plot coords for PCs 1 vs 2, 3 vs 4
        fig = plt.figure(figsize=(10, 5))
        ax = fig.add_subplot(1, 2, 1)
        plot_pca_coords(coords, model, 0, 1, ax, sample_population, samples, pop_colours)
        ax = fig.add_subplot(1, 2, 2)
        plot_pca_coords(coords, model, 2, 3, ax, sample_population, samples, pop_colours)
        legend_without_duplicate_labels(ax)
        fig.suptitle(title, y=1.02)
        
        fig.savefig(f"{path}.svg", format='svg', bbox_inches='tight', dpi=300)
        fig.savefig(f"{path}.pdf", format='pdf', bbox_inches='tight', dpi=300)


def pca(geno, contig, ploidy, dataset, populations, samples, pop_colours, prune=True, scaler=None):
    if prune is True:
        if ploidy > 1:
            geno = geno.to_n_alt()
        geno = ld_prune(geno, size=500, step=250,threshold=0.01)
    else:
        if ploidy > 1:
            geno = geno.to_n_alt()
        
    n_components = 6
    coords1, model1 = allel.pca(geno, n_components=n_components, scaler=scaler)
    coords = pd.DataFrame(coords1, columns=[f"PC{i}" for i in range(1, n_components+1)])

    fig_pca(coords1, model1, f"PCA {contig} {dataset}", f"results/variantAnalysis/pca/PCA-{contig}-{dataset}", samples, pop_colours, sample_population=populations)
    return coords, model1






### AIMs plotting ###

def plot_aims(df, n_aims, species1="coluzzii", species2="gambiae", figtitle="AIM_fraction_overall", total=True):
    
    # if we are plotting the total genome wide AIM fraction, sum the number of obs for each contig
    if total:
        n_aims = n_aims.sum(axis=0)
    else:
        n_aims = n_aims['n_AIMs']
    totalaims = ["n=" + str(t) for t in n_aims]

    #### Seaborn stacked barplots, overall AIM fraction ####
    sns.set_style("white")
    sns.set_context({"figure.figsize":(16,10)})

    total = df[f'AIM_fraction_{species1}'] + df[f'AIM_fraction_{species2}']

    sns.barplot(x = df.index, y=total, color="#e84c3d")
    bottom_plot = sns.barplot(x = df.index, y = df[f'AIM_fraction_{species2}'], color = "#3598db")

    box = bottom_plot.get_position()
    bottom_plot.set_position([box.x0, box.y0, box.width * 0.95, box.height])

    # Legend
    topbar = plt.Rectangle((0,0),1,1,fc="#e84c3d", edgecolor = 'none')
    bottombar = plt.Rectangle((0,0),1,1,fc='#3598db',  edgecolor = 'none')
    l = plt.legend([bottombar, topbar], 
                   [f'An. {species2}', f'An. {species1}'],
                   loc='best',# bbox_to_anchor=(1, 0.95),
              ncol=1, fancybox=True, shadow=True, prop={'size':20}, framealpha=0.8)
    l.draw_frame(True)

    # label the bars with n_obs
    pos = range(len(totalaims))
    for tick,label in zip(pos, bottom_plot.get_xticklabels()):
        bottom_plot.text(pos[tick], 0.75, totalaims[tick], 
                horizontalalignment='center', size=15, color="k")

    # Label axes
    bottom_plot.set_ylabel("AIM fraction")
    bottom_plot.set_xlabel("Population", labelpad=10)

    #Set fonts to consistent 16pt size
    for item in ([bottom_plot.xaxis.label, bottom_plot.yaxis.label] +
             bottom_plot.get_xticklabels() + bottom_plot.get_yticklabels()):
        item.set_fontsize(22)
    
    # add title and save figure
    plt.title(f"{figtitle}", fontsize=22, pad=20)
    plt.savefig(f"results/variantAnalysis/ancestry/{figtitle}.svg", dpi=300)
    plt.savefig(f"results/variantAnalysis/ancestry/{figtitle}.pdf", dpi=300)
    plt.close()    

def _merge_intervals(starts, ends):
    """Merge 1-based inclusive [start, end] intervals into sorted disjoint pairs."""
    if len(starts) == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    s = np.asarray(starts, dtype=np.int64)
    e = np.asarray(ends, dtype=np.int64)
    order = np.argsort(s, kind="mergesort")
    s = s[order]
    e = e[order]
    # Keep only valid intervals where start <= end
    valid = s <= e
    s = s[valid]
    e = e[valid]
    if s.size == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    merged_s = [int(s[0])]
    merged_e = [int(e[0])]
    for start, end in zip(s[1:].tolist(), e[1:].tolist()):
        if start <= merged_e[-1] + 1:
            if end > merged_e[-1]:
                merged_e[-1] = end
        else:
            merged_s.append(start)
            merged_e.append(end)
    return np.asarray(merged_s, dtype=np.int64), np.asarray(merged_e, dtype=np.int64)


def _interval_length(starts, ends):
    ms, me = _merge_intervals(starts, ends)
    if ms.size == 0:
        return 0
    return int((me - ms + 1).sum())


def _interval_intersection_length(s1, e1, s2, e2):
    ms1, me1 = _merge_intervals(s1, e1)
    ms2, me2 = _merge_intervals(s2, e2)
    i = j = total = 0
    n1, n2 = ms1.size, ms2.size
    while i < n1 and j < n2:
        lo = ms1[i] if ms1[i] > ms2[j] else ms2[j]
        hi = me1[i] if me1[i] < me2[j] else me2[j]
        if lo <= hi:
            total += int(hi - lo + 1)
        if me1[i] < me2[j]:
            i += 1
        else:
            j += 1
    return total


def get_snp_gff_stats(gff, pos):
    """
    Calculates number of sites found that intersect with a GFF feature and the proportion % 
    """
    ref_len = int(gff['end'].max())
    n_pos = pos.shape[0]

    type_groups = {feat: df for feat, df in gff.groupby('type', sort=False)}
    exons = type_groups.get('exon', gff.iloc[0:0])
    genes = type_groups.get('gene', gff.iloc[0:0])

    ## Get intergenic and intronic SNP numbers
    snpsInGenesBool = pos.locate_intersection_ranges(genes['start'], genes['end'])[0]
    intergenic_count = int((~snpsInGenesBool).sum())
    genicSNPs = pos[snpsInGenesBool]
    snpsInExonsBool = genicSNPs.locate_intersection_ranges(exons['start'], exons['end'])[0]
    intronic_count = int((~snpsInExonsBool).sum())

    ## Compute exact reference-genome coverage lengths from merged intervals
    gene_starts = genes['start'].to_numpy(dtype=np.int64)
    gene_ends = genes['end'].to_numpy(dtype=np.int64)
    exon_starts = exons['start'].to_numpy(dtype=np.int64)
    exon_ends = exons['end'].to_numpy(dtype=np.int64)

    ref_genic_len = _interval_length(gene_starts, gene_ends)
    ref_intergenic_len = ref_len - ref_genic_len
    ref_genic_exon_len = _interval_intersection_length(gene_starts, gene_ends, exon_starts, exon_ends)
    ref_intronic_len = ref_genic_len - ref_genic_exon_len

    RefDict = {}
    SamplesDict = {}
    for feature in ['chromosome', 'gene', 'exon', 'three_prime_UTR', 'five_prime_UTR']:
        gf = type_groups.get(feature)
        if gf is None or gf.empty:
            ref_called = 0
            samp_called = 0
        else:
            ref_called = _interval_length(
                gf['start'].to_numpy(dtype=np.int64),
                gf['end'].to_numpy(dtype=np.int64),
            )
            samp_called = pos.intersect_ranges(gf['start'], gf['end']).shape[0]
        RefDict[feature] = (ref_called, ref_len, ref_called / ref_len)
        SamplesDict[feature] = (samp_called, n_pos, samp_called / n_pos)

    RefDict['intergenic'] = [ref_intergenic_len, ref_len, ref_intergenic_len / ref_len]
    SamplesDict['intergenic'] = [intergenic_count, n_pos, intergenic_count / n_pos]
    RefDict['intron'] = [ref_intronic_len, ref_len, ref_intronic_len / ref_len]
    SamplesDict['intron'] = [intronic_count, n_pos, intronic_count / n_pos]

    feature_order = ['chromosome', 'gene', 'exon', 'intron', 'three_prime_UTR', 'five_prime_UTR', 'intergenic']
    ref = pd.DataFrame.from_dict(RefDict).T.loc[feature_order].rename(columns={2: 'ReferenceGenomeProportion'})[['ReferenceGenomeProportion']]
    res = pd.DataFrame.from_dict(SamplesDict).T.loc[feature_order].rename(columns={0: 'called', 1: 'total', 2: 'proportion'})
    res[['total', 'called']] = res[['total', 'called']].astype(int)
    ref = ref.merge(res, left_index=True, right_index=True)
    return(ref)



def get_snps_in_type(gff, pos, feature, verbose=False):
    gf = gff.query("type == @feature")

    snps = pos.intersect_ranges(gf['start'], gf['end'])
    total = pos.shape[0]
    called = snps.shape[0]
    prop = called/total
    return(called, total, prop)
