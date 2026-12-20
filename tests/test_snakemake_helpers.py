import importlib.util
import io
import json
from pathlib import Path

import pandas as pd
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "workflow" / "scripts"


def _load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


split_voi = _load_module("split_voi_mpileup", SCRIPTS_DIR / "split-voi-mpileup.py")
process_nbs = _load_module("process_notebooks", SCRIPTS_DIR / "process-notebooks.py")


def test_split_voi_mutid_matches_snakefile_logic(tmp_path):
    tsv = tmp_path / "muts.tsv"
    tsv.write_text(
        "Name\tLocation\tGene\tALT\n"
        "L1014F\t2L:2422652-2422652\tVGSC\tT\n"
        "L1014F\t2L:2422652-2422652\tVGSC\tA\n"
        "Kdr West\tX:100\tG1\tG\n"
    )
    df = pd.read_csv(tsv, sep="\t")
    df["mutID"] = (
        df["Name"].astype(str).str.strip().str.replace(r"\s+", "_", regex=True)
        + "__"
        + df["Location"].astype(str).str.strip().str.replace(r"[^A-Za-z0-9._-]", "_", regex=True)
    )
    dupe = df.groupby("mutID").cumcount()
    df.loc[dupe > 0, "mutID"] = df.loc[dupe > 0, "mutID"] + "__dup" + (dupe[dupe > 0] + 1).astype(str)

    loaded = split_voi.load_mutations(tsv)
    assert [row[0] for row in loaded] == df["mutID"].tolist()


def test_split_voi_bed_and_routing(tmp_path):
    tsv = tmp_path / "muts.tsv"
    tsv.write_text(
        "Name\tLocation\tGene\tALT\n"
        "M1\t2L:100-102\tG1\tA\n"
        "M2\t2L:102\tG1\tG\n"
        "M3\tX:50\tG2\tC\n"
    )
    mutations = split_voi.load_mutations(tsv)
    bed = tmp_path / "voi.bed"
    split_voi.write_bed(mutations, bed)
    assert bed.read_text() == "2L\t99\t102\n2L\t101\t102\nX\t49\t50\n"

    stream = io.StringIO(
        split_voi.HEADER
        + "2L\t100\tA\t5\t5\t0\t0\t0\t0\t\t\t\n"
        + "2L\t102\tC\t8\t0\t6\t2\t0\t0\t\t\t\n"
        + "3R\t500\tG\t1\t0\t0\t1\t0\t0\t\t\t\n"
    )
    outdir = tmp_path / "counts"
    split_voi.split_stream(mutations, "S1", outdir, stream)

    m1 = (outdir / "M1__2L_100-102" / "S1_allele_counts.tsv").read_text().splitlines()
    m2 = (outdir / "M2__2L_102" / "S1_allele_counts.tsv").read_text().splitlines()
    m3 = (outdir / "M3__X_50" / "S1_allele_counts.tsv").read_text().splitlines()

    assert len(m1) == 3  # header + pos 100 + pos 102
    assert len(m2) == 2  # header + pos 102
    assert len(m3) == 1  # header only for zero-coverage site
    assert m3[0] == split_voi.HEADER.strip()


def test_process_notebooks_adds_remove_input_tag(tmp_path):
    nb_path = tmp_path / "example.ipynb"
    nb_path.write_text(
        json.dumps(
            {
                "cells": [
                    {"cell_type": "code", "metadata": {}, "source": []},
                    {"cell_type": "code", "metadata": {}, "source": []},
                    {"cell_type": "code", "metadata": {}, "source": []},
                ]
            }
        )
    )
    process_nbs.add_remove_input_tag(nb_path, nb_path)
    updated = json.loads(nb_path.read_text())
    assert updated["cells"][2]["metadata"]["tags"] == ["remove-input"]


def test_snpeff_env_uses_htslib_and_rules_valid():
    env = yaml.safe_load((REPO_ROOT / "workflow" / "envs" / "snpeff.yaml").read_text())
    deps = [str(d) for d in env["dependencies"]]
    assert any(d.startswith("htslib") for d in deps)
    assert not any(d.startswith("tabix=") for d in deps)

    # Confirm index_bams rule was removed and no rule still references it
    utilities = (REPO_ROOT / "workflow" / "rules" / "utilities.smk").read_text()
    assert "rule index_bams:" not in utilities
    hisat = (REPO_ROOT / "workflow" / "rules" / "hisat2-freebayes.smk").read_text()
    assert "--write-index" in hisat
    assert "bai=" in hisat
    snpeff = (REPO_ROOT / "workflow" / "rules" / "snp-eff.smk").read_text()
    assert "bgzip -@ {threads} -c" in snpeff
    diffexp = (REPO_ROOT / "workflow" / "rules" / "diffexp.smk").read_text()
    assert '"-b 0"' in diffexp
    assert "vcf=expand(" not in diffexp
    # Check real test VOI file parses cleanly
    real_muts = split_voi.load_mutations(REPO_ROOT / ".test" / "resources" / "test-IRmutations.tsv")
    assert len(real_muts) > 0
