import ast
import importlib.util
import sys
from pathlib import Path

import nbformat
import numpy as np
import pandas as pd
import pytest
import yaml
import zarr

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))


def _load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


aims_mod = _load_module("aims_mod", SCRIPTS_DIR / "ancestry-informative-markers.py")
base_parser = _load_module("base_parser", SCRIPTS_DIR / "base-parser.py")


def test_score_aims_contig_matches_nucleotide_logic():
    # 4 sites, 3 samples, ploidy 4
    geno = np.array(
        [
            [[0, 0, 1, 1], [0, 0, 0, 0], [-1, -1, -1, -1]],  # site 0: ref=A, alt=G
            [[0, 1, 2, -1], [1, 1, 1, 1], [2, 2, 0, 0]],     # site 1: multiallelic ref=C, alt=T,G
            [[0, 0, 0, 0], [1, 1, 1, 1], [0, 1, 0, 1]],      # site 2: target allele absent
            [[0, 0, 1, -1], [1, 1, -1, -1], [0, 0, 0, 0]],   # site 3: bytes inputs
        ],
        dtype=np.int8,
    )
    ref = np.array(["A", "C", "G", "T"])
    alt = np.array(
        [
            ["G", "", ""],
            ["T", "G", ""],
            ["A", "", ""],
            ["C", "", ""],
        ]
    )
    pos = np.array([10, 20, 30, 40])
    target_1 = np.array(["A", "C", "T", "T"])  # gamb
    target_2 = np.array(["G", "G", "C", "C"])  # colu
    subpops = {"pop1": [0, 1], "pop2": [2]}

    s1, s2 = aims_mod._score_aims_contig(
        geno, ref, alt, pos, target_1, target_2, subpops, ["pop1", "pop2"]
    )
    # pop1 = samples 0 and 1
    np.testing.assert_allclose(s1["pop1"], [6 / 8, 1 / 7, 0.0, 2 / 5])
    np.testing.assert_allclose(s2["pop1"], [2 / 8, 1 / 7, 0.0, 3 / 5])
    # pop2 = sample 2
    assert np.isnan(s1["pop2"][0]) and np.isnan(s2["pop2"][0])
    np.testing.assert_allclose(s1["pop2"][1:], [2 / 4, 0.0, 4 / 4])
    np.testing.assert_allclose(s2["pop2"][1:], [2 / 4, 0.0, 0.0])

    # Bytes inputs behave identically
    s1b, s2b = aims_mod._score_aims_contig(
        geno, ref.astype("S"), alt.astype("S"), pos, target_1.astype("S"), target_2.astype("S"), subpops, ["pop1", "pop2"]
    )
    np.testing.assert_allclose(s1b["pop1"], s1["pop1"])
    np.testing.assert_allclose(s2b["pop2"], s2["pop2"], equal_nan=True)


def test_aims_zarr_v2_opens_cleanly():
    for zpath in [
        REPO_ROOT / ".test" / "resources" / "gamb_vs_colu.zarr",
        REPO_ROOT / ".test" / "resources" / "gambcolu_vs_arab.zarr",
    ]:
        z = zarr.open(str(zpath), mode="r")
        assert "X" in z and "POS" in z["X"]
        assert len(z["X"]["POS"][:]) > 0


def test_karyotype_tags_vectorized_handles_unmatched_site_zero():
    nb = nbformat.read(REPO_ROOT / "workflow" / "notebooks" / "karyotype.ipynb", as_version=4)
    ns = {"np": np}
    exec(nb.cells[4].source, ns)
    fn = ns["_karyotype_tags_n_alt"]

    gt = np.array(
        [
            [[0, 1, 1], [1, 1, 1]],  # site 0: tag allele 'C' absent from ALT
            [[0, 1, 2], [2, 2, -1]], # site 1: tag allele 'G' is ALT index 2
            [[1, 1, 0], [0, 0, 1]],  # site 2: tag allele 'T' is ALT index 1
        ],
        dtype=np.int8,
    )
    alts = np.array([["A", "", ""], ["A", "G", ""], ["T", "", ""]])
    inv_alts = np.array(["C", "G", "T"])

    actual = fn(gt, alts, inv_alts)
    expected = np.array([[0, 0], [1, 2], [2, 1]], dtype=np.int8)
    np.testing.assert_array_equal(actual, expected)

    # Ensure config inversion selection is no longer hardcoded
    assert "selected_invs = ['2La', '2Rb']" not in nb.cells[3].source


def test_base_parser_multidigit_indels():
    ins_seq = "ACGTACGTACGT"  # 12 bp
    del_seq = "TTTTTTTTTT"    # 10 bp
    res = base_parser.parseString("a", f".,+{len(ins_seq)}{ins_seq}.-{len(del_seq)}{del_seq}g+1t")
    assert repr(res) == f"1\t0\t0\t1\t0\t{del_seq}\t{ins_seq}\tG,+,1"


def test_gene_families_domain_helper():
    nb = nbformat.read(REPO_ROOT / "workflow" / "notebooks" / "gene-families-heatmap.ipynb", as_version=4)
    src = nb.cells[3].source
    fn_code = src[src.index("def gene_ids_from_domain"):src.index("### MAIN")]
    ns = {"np": np}
    exec(fn_code, ns)
    df = pd.DataFrame(
        {
            "domain": ["GST_N", "GST_C", "p450", "GST_N"],
            "gene_id": ["G1", "G2", "G3", "G1"],
        }
    )
    assert set(ns["gene_ids_from_domain"](df, ["GST_N", "GST_C"])) == {"G1", "G2"}
    assert list(ns["gene_ids_from_domain"](df, "p450")) == ["G3"]
    assert "applymap(" not in src


def test_pins_and_notebooks_valid():
    env = yaml.safe_load((REPO_ROOT / "workflow" / "envs" / "pythonGenomics.yaml").read_text())
    deps = [str(d) for d in env["dependencies"]]
    assert "python>=3.10" in deps
    assert any("zarr" in d and "<3" in d for d in deps)

    jb_env = yaml.safe_load((REPO_ROOT / "workflow" / "envs" / "jupyterbook.yaml").read_text())
    jb_deps = [str(d) for d in jb_env["dependencies"]]
    assert "python>=3.10" in jb_deps
    assert any("jupyter-book" in d and "<2" in d for d in jb_deps)

    qc = (REPO_ROOT / "workflow" / "rules" / "qc.smk").read_text()
    assert "config['QualityControl']['coverage']['activate']" in qc

    for nb_name in [
        "genetic-diversity.ipynb",
        "karyotype.ipynb",
        "principal-components-analysis.ipynb",
        "gene-families-heatmap.ipynb",
        "variants-of-interest.ipynb",
    ]:
        nb = nbformat.read(REPO_ROOT / "workflow" / "notebooks" / nb_name, as_version=4)
        nbformat.validate(nb)
        for i, cell in enumerate(nb.cells):
            if cell.cell_type == "code":
                ast.parse(cell.source, filename=f"{nb_name}:cell_{i}")
