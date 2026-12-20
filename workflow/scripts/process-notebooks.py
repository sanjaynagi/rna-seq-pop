#!/usr/bin/env python3
"""Add the 'remove-input' tag to the parameter cell of rendered results notebooks."""

import glob
import json
import sys


def add_remove_input_tag(input_nb, output_nb, cell_idx_to_change=2):
    with open(input_nb, mode="r", encoding="utf-8") as f:
        nb = json.load(f)

    nb["cells"][cell_idx_to_change].setdefault("metadata", {})["tags"] = ["remove-input"]

    with open(output_nb, mode="w", encoding="utf-8") as f:
        json.dump(nb, f)


def main():
    wkdir = snakemake.params["wkdir"]
    for nb_path in glob.glob(f"{wkdir}/docs/rna-seq-pop-results/notebooks/*ipynb"):
        add_remove_input_tag(nb_path, nb_path)


if __name__ == "__main__":
    if "snakemake" in globals():
        sys.stderr = open(snakemake.log[0], "w")
        main()
