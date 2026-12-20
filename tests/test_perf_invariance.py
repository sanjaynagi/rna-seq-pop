import ast
import importlib.util
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import allel
import matplotlib.pyplot as plt
import nbformat
import numpy as np
import pandas as pd
import pytest
from scipy.stats import hypergeom
from statsmodels.stats.multitest import fdrcorrection

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import rnaseqpoptools as rnaseqpop  # noqa: E402


def _load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


base_parser = _load_module("base_parser", SCRIPTS_DIR / "base-parser.py")


# ---------------------------------------------------------------------------
# Baseline reference implementations (verbatim logic from master @ 073b98f)
# ---------------------------------------------------------------------------

def _baseline_get_snp_gff_stats(gff, pos):
    refBases = allel.SortedIndex(np.arange(1, gff["end"].max() + 1))
    exons = gff.query("type == 'exon'")
    genes = gff.query("type == 'gene'")

    snpsInGenesBool = pos.locate_intersection_ranges(genes["start"], genes["end"])[0]
    intergenicSNPs = pos[~snpsInGenesBool]
    genicSNPs = pos[snpsInGenesBool]
    snpsInExonsBool = genicSNPs.locate_intersection_ranges(exons["start"], exons["end"])[0]
    intronicSNPs = genicSNPs[~snpsInExonsBool]

    snpsInGenesBool = refBases.locate_intersection_ranges(genes["start"], genes["end"])[0]
    RefIntergenicSNPs = refBases[~snpsInGenesBool]
    RefGenicSNPs = refBases[snpsInGenesBool]
    snpsInExonsBool = RefGenicSNPs.locate_intersection_ranges(exons["start"], exons["end"])[0]
    RefIntronicSNPs = RefGenicSNPs[~snpsInExonsBool]

    RefDict = {}
    SamplesDict = {}
    for feature in ["chromosome", "gene", "exon", "intron", "three_prime_UTR", "five_prime_UTR"]:
        RefDict[feature] = rnaseqpop.get_snps_in_type(gff, refBases, feature, verbose=False)
        SamplesDict[feature] = rnaseqpop.get_snps_in_type(gff, pos, feature, verbose=False)

    RefDict["intergenic"] = [RefIntergenicSNPs.shape[0], refBases.shape[0], RefIntergenicSNPs.shape[0] / refBases.shape[0]]
    SamplesDict["intergenic"] = [intergenicSNPs.shape[0], pos.shape[0], intergenicSNPs.shape[0] / pos.shape[0]]
    RefDict["intron"] = [RefIntronicSNPs.shape[0], refBases.shape[0], RefIntronicSNPs.shape[0] / refBases.shape[0]]
    SamplesDict["intron"] = [intronicSNPs.shape[0], pos.shape[0], intronicSNPs.shape[0] / pos.shape[0]]

    ref = pd.DataFrame.from_dict(RefDict).T.rename(columns={2: "ReferenceGenomeProportion"})[["ReferenceGenomeProportion"]]
    res = pd.DataFrame.from_dict(SamplesDict).T.rename(columns={0: "called", 1: "total", 2: "proportion"})
    res[["total", "called"]] = res[["total", "called"]].astype(int)
    return ref.merge(res, left_index=True, right_index=True)


def _baseline_parse_string(ref, string):
    ref = ref.upper()
    string = string.upper().replace("$", "")
    types = {"A": 0, "G": 0, "C": 0, "T": 0, "-": [], "*": 0, "+": [], "X": []}
    while string != "":
        if string[0] == "^":
            string = string[2:]
        elif string[0] == "*":
            types["*"] += 1
            string = string[1:]
        elif string[0] in [".", ","]:
            if len(string) == 1 or string[1] not in ["+", "-"]:
                types[ref] += 1
                string = string[1:]
            elif string[1] == "+":
                l = int(string[2])
                types["+"].append(string[3 : 3 + l])
                string = string[3 + l :]
            elif string[1] == "-":
                l = int(string[2])
                types["-"].append(string[3 : 3 + l])
                string = string[3 + l :]
        elif string[0] in types and (len(string) == 1 or string[1] not in ["-", "+"]):
            types[string[0]] += 1
            string = string[1:]
        else:
            types["X"].append(string[0])
            string = string[1:]
    return "\t".join(
        list(map(str, [types["A"], types["C"], types["G"], types["T"], types["*"]]))
        + list(map(",".join, [types["-"], types["+"], types["X"]]))
    )


# ---------------------------------------------------------------------------
# Invariance tests
# ---------------------------------------------------------------------------

def test_get_snp_gff_stats_matches_baseline_synthetic():
    # Covers overlapping genes, adjacent exons, UTRs, introns, and intergenic space
    gff = pd.DataFrame(
        [
            {"type": "chromosome", "start": 1, "end": 500},
            {"type": "gene", "start": 10, "end": 100},
            {"type": "gene", "start": 80, "end": 150},
            {"type": "gene", "start": 200, "end": 300},
            {"type": "exon", "start": 10, "end": 30},
            {"type": "exon", "start": 31, "end": 40},  # adjacent to previous exon
            {"type": "exon", "start": 90, "end": 120},
            {"type": "exon", "start": 250, "end": 310},  # extends past gene end
            {"type": "three_prime_UTR", "start": 140, "end": 150},
            {"type": "five_prime_UTR", "start": 10, "end": 15},
            {"type": "intron", "start": 41, "end": 89},
        ]
    )
    pos = allel.SortedIndex([1, 10, 12, 35, 50, 85, 95, 145, 199, 260, 305, 499])

    expected = _baseline_get_snp_gff_stats(gff, pos)
    actual = rnaseqpop.get_snp_gff_stats(gff, pos)

    pd.testing.assert_frame_equal(actual, expected)


def test_get_snp_gff_stats_matches_baseline_real_gff_subset():
    gff_path = REPO_ROOT / ".test" / "resources" / "reference" / "Anopheles-gambiae-PEST_BASEFEATURES_AgamP4.12-X.gff3"
    gff = allel.gff3_to_dataframe(str(gff_path))
    # Restrict to first 250 kb so the baseline refBases array stays small for CI
    gff_sub = gff[(gff["seqid"] == "X") & (gff["end"] <= 250_000)].copy()
    # Ensure at least one feature of each type queried by baseline is present
    present = set(gff_sub["type"].unique())
    required = {"chromosome", "gene", "exon", "three_prime_UTR", "five_prime_UTR"}
    if not required.issubset(present):
        extra_rows = [
            {"seqid": "X", "type": feat, "start": 1, "end": 100}
            for feat in sorted(required - present)
        ]
        gff_sub = pd.concat([gff_sub, pd.DataFrame(extra_rows)], ignore_index=True)

    rng = np.random.default_rng(42)
    pos = allel.SortedIndex(np.sort(rng.choice(np.arange(1, int(gff_sub["end"].max())), size=500, replace=False)))

    expected = _baseline_get_snp_gff_stats(gff_sub, pos)
    actual = rnaseqpop.get_snp_gff_stats(gff_sub, pos)
    pd.testing.assert_frame_equal(actual, expected)


def test_base_parser_matches_baseline():
    cases = [
        ("a", ".,.,AAggCCtt**"),
        ("G", "^~.$,+3ATG.,-2CC^!G"),
        ("C", ".,c,t,a,g,N,*,.$"),
        ("T", "^~,.+2AA.-1G^F.*.,A"),
        ("A", ""),
    ]
    for ref, pileup in cases:
        assert repr(base_parser.parseString(ref, pileup)) == _baseline_parse_string(ref, pileup)

    # Ensure literal '+', '-', 'X' characters do not crash with TypeError
    assert repr(base_parser.parseString("G", "a+1t")) == "0\t0\t0\t1\t0\t\t\tA,+,1"

    # High-depth string should parse identically and fast in O(D)
    deep = "^~." + ".,AgCt*" * 500 + ".+2AT,-1G$"
    assert repr(base_parser.parseString("a", deep)) == _baseline_parse_string("a", deep)


def test_diversity_ci_table_matches_baseline():
    div_dict = {
        "X": pd.DataFrame({"treatment": ["A", "A", "A", "B", "B"], "pi": [0.01, 0.02, 0.03, 0.05, 0.07]}),
        "2L": pd.DataFrame({"treatment": ["A", "B", "B"], "pi": [0.025, 0.04, 0.06]}),
    }

    div_stat = pd.concat(div_dict)
    expected = div_stat.groupby(["treatment"])["pi"].agg(["mean", "count", "std"])
    hi, lo = [], []
    for i in expected.index:
        m, c, s = expected.loc[i]
        hi.append(m + 1.96 * s / math.sqrt(c))
        lo.append(m - 1.96 * s / math.sqrt(c))
    expected["ci95_hi"] = hi
    expected["ci95_lo"] = lo

    actual = rnaseqpop.diversity_ci_table(div_dict, statistic="pi")
    pd.testing.assert_frame_equal(actual, expected)


def test_get_allele_freq_table_matches_baseline(tmp_path):
    muts = pd.DataFrame(
        [
            {"mutID": "m1", "Name": "L1014F", "Gene": "VGSC"},
            {"mutID": "m2", "Name": "G119S", "Gene": "Ace1"},
            {"mutID": "missing", "Name": "NoFile", "Gene": "NA"},
        ]
    )
    for mut_id, freq1, cov1, freq2, cov2 in [
        ("m1", 0.0, 5, 1.0, 20),
        ("m2", 0.256, 12, 0.5, 8),
    ]:
        pd.DataFrame(
            [
                {"chrom": "2L", "pos": 100, "gene": "G1", "mutation": mut_id, "sample": "S1", "cov": cov1, "proportionT": freq1},
                {"chrom": "2L", "pos": 100, "gene": "G1", "mutation": mut_id, "sample": "S2", "cov": cov2, "proportionT": freq2},
            ]
        ).to_csv(tmp_path / f"{mut_id}_alleleBalance.csv", index=False)
        pd.DataFrame(
            [
                {"chrom": "2L", "pos": 100, "mutation": mut_id, "treatment": "T1", "cov_mean": cov1, "proportionT": freq1},
                {"chrom": "2L", "pos": 100, "mutation": mut_id, "treatment": "T2", "cov_mean": cov2, "proportionT": freq2},
            ]
        ).to_csv(tmp_path / f"mean_{mut_id}_alleleBalance.csv", index=False)

    def _baseline(mean_, var):
        cov_var = "cov" if not mean_ else "cov_mean"
        freqs, covs = [], []
        for _, row in muts.iterrows():
            p = str(tmp_path / (f"mean_{row['mutID']}_alleleBalance.csv" if mean_ else f"{row['mutID']}_alleleBalance.csv"))
            if not Path(p).exists():
                continue
            df = pd.read_csv(p)
            if mean_:
                df["gene"] = row["Gene"]
            df["name"] = df["chrom"].astype(str) + ":" + df["pos"].astype(str) + "  " + df["gene"].astype(str) + " | " + df["mutation"].astype(str)
            df["frequency"] = df.filter(like="proportion").sum(axis=1)
            freqs.append(df[["name", var, "frequency"]])
            covs.append(df[["name", var, cov_var]])
        ft = pd.concat(freqs, ignore_index=True).pivot_table(index="name", columns=var, values="frequency", aggfunc="first").round(2)
        ct = pd.concat(covs, ignore_index=True).pivot_table(index="name", columns=var, values=cov_var, aggfunc="first").round(2)
        at = ft.apply(lambda col: col.map(rnaseqpop._format_annot_value)) + ct.apply(
            lambda col: col.map(lambda x: "*" if pd.notna(x) and x < 10 else "")
        )
        return ft, at

    for mean_, var, pat in [
        (False, "sample", str(tmp_path / "{mut_id}_alleleBalance.csv")),
        (True, "treatment", str(tmp_path / "mean_{mut_id}_alleleBalance.csv")),
    ]:
        exp_f, exp_a = _baseline(mean_, var)
        act_f, act_a = rnaseqpop.get_allele_freq_table(muts, pat, var=var, mean_=mean_, id_col="mutID")
        pd.testing.assert_frame_equal(act_f, exp_f)
        pd.testing.assert_frame_equal(act_a, exp_a)


def test_snpcounts_and_searchsorted_match_allel():
    rng = np.random.default_rng(7)
    gt = rng.integers(-1, 3, size=(200, 6, 4), dtype=np.int8)
    expected_counts = allel.GenotypeArray(gt).count_alleles().sum(axis=1)
    actual_counts = (gt >= 0).sum(axis=(1, 2))
    np.testing.assert_array_equal(actual_counts, expected_counts)

    pos = allel.SortedIndex(np.sort(rng.choice(np.arange(1, 5000), size=200, replace=False)))
    genes = pd.DataFrame(
        {
            "ID": [f"G{i}" for i in range(6)],
            "start": [1, 100, 500, 1200, 2500, 4900],
            "end": [50, 400, 900, 1800, 2600, 6000],
        }
    )
    sample_ids = [f"S{i}" for i in range(6)]
    present_matrix = (gt != -1).all(axis=2)
    cs = np.zeros((present_matrix.shape[0] + 1, present_matrix.shape[1]), dtype=np.int64)
    np.cumsum(present_matrix, axis=0, out=cs[1:])

    pos_arr = np.asarray(pos)
    los = np.searchsorted(pos_arr, genes["start"].to_numpy(), side="left")
    his = np.searchsorted(pos_arr, genes["end"].to_numpy(), side="right")
    actual_df = pd.DataFrame(cs[his] - cs[los], index=genes["ID"].to_numpy(), columns=sample_ids)

    expected_dict = defaultdict(dict)
    for _, gene in genes.iterrows():
        gene_bool = pos.locate_ranges([gene["start"]], [gene["end"]], strict=False)
        np.testing.assert_array_equal(np.arange(len(pos))[gene_bool], np.arange(los[_], his[_]))
        for s_idx, sid in enumerate(sample_ids):
            expected_dict[sid][gene["ID"]] = int(present_matrix[:, s_idx].compress(gene_bool, axis=0).sum())
    expected_df = pd.DataFrame.from_dict(expected_dict)
    pd.testing.assert_frame_equal(actual_df, expected_df)


def test_gsea_vectorized_matches_query_loop():
    nb = nbformat.read(REPO_ROOT / "workflow" / "notebooks" / "gene-set-enrichment-analysis.ipynb", as_version=4)
    ns = {"pd": pd, "np": np}
    # Execute just the GSEA function definitions from cell 2
    src = nb.cells[2].source
    code = src[src.index("def _prepare_go_cache"):src.index("# load gene annotation files")]
    exec(code, ns)

    gaf_df = pd.DataFrame(
        {
            "GeneID": ["G1", "G1", "G2", "G3", "G4", "G5", "G6", "G2", "G7", "G8"],
            "go_term": ["GO:1", "GO:2", "GO:1", "GO:1", "GO:2", "GO:3", "GO:3", "GO:3", "GO:4", "GO:1"],
            "descriptions": ["d1", "d2", "d1", "d1", "d2", "d3", "d3", "d3", "d4", "d1"],
        }
    )
    targets = ["G1", "G2", "G5", "G999"]  # includes an unannotated gene

    # Baseline
    go_annotations = gaf_df[["go_term", "descriptions"]].rename(columns={"go_term": "annotation"}).drop_duplicates()
    pairs = gaf_df[["GeneID", "go_term"]].drop_duplicates()
    N = pairs.GeneID.unique().shape[0]
    k = np.isin(pairs.loc[:, "GeneID"].unique(), targets).sum()
    sigs, pvals = [], []
    for annot in pairs["go_term"].unique():
        annot_genes = pairs.query("go_term == @annot")["GeneID"]
        m = len(annot_genes)
        x = annot_genes.isin(targets).sum()
        sigs.append(annot)
        pvals.append(hypergeom(M=N, n=m, N=k).sf(x - 1))
    expected = pd.DataFrame({"annotation": sigs, "pval": pvals})
    _, expected["padj"] = fdrcorrection(expected["pval"])
    expected = expected.sort_values(by="padj").merge(go_annotations, how="left")

    actual = ns["go_hypergeometric"](targets, gaf_df)
    pd.testing.assert_frame_equal(actual.reset_index(drop=True), expected.reset_index(drop=True))


def test_plot_functions_multi_export_and_close(tmp_path):
    plt.close("all")
    df = pd.DataFrame({"S1": [0.0, 0.5], "S2": [1.0, 0.2]}, index=["V1", "V2"])
    annot = pd.DataFrame({"S1": ["0*", "0.5"], "S2": ["1", "0.2"]}, index=["V1", "V2"])

    svg = tmp_path / "one.svg"
    pdf = tmp_path / "one.pdf"
    rnaseqpop.plot_rectangular(df, path=[svg, pdf], annot=annot)
    assert svg.exists() and svg.stat().st_size > 0
    assert pdf.exists() and pdf.stat().st_size > 0
    assert plt.get_fignums() == []

    svg2 = tmp_path / "two.svg"
    pdf2 = tmp_path / "two.pdf"
    rnaseqpop.plot_two_rectangular(df, annot, df, annot, path=[svg2, pdf2])
    assert svg2.exists() and svg2.stat().st_size > 0
    assert pdf2.exists() and pdf2.stat().st_size > 0
    assert plt.get_fignums() == []


def test_scripts_and_notebooks_parse_cleanly():
    for py_file in [
        SCRIPTS_DIR / "rnaseqpoptools.py",
        SCRIPTS_DIR / "per-gene-fst-pbs.py",
        SCRIPTS_DIR / "snp-statistics.py",
        SCRIPTS_DIR / "base-parser.py",
        SCRIPTS_DIR / "check-inputs.py",
    ]:
        ast.parse(py_file.read_text(), filename=str(py_file))

    for nb_name in [
        "gene-set-enrichment-analysis.ipynb",
        "windowed-selection.ipynb",
        "variants-of-interest.ipynb",
    ]:
        nb = nbformat.read(REPO_ROOT / "workflow" / "notebooks" / nb_name, as_version=4)
        nbformat.validate(nb)
        for i, cell in enumerate(nb.cells):
            if cell.cell_type == "code":
                ast.parse(cell.source, filename=f"{nb_name}:cell_{i}")
