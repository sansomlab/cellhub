"""Make a small cellhub folder, with empty files, on which the workflows can be
dry-run."""

import os
import subprocess
import sys
from importlib.resources import files
from pathlib import Path

import pytest
import yaml

LIBRARIES = ["lib_A", "lib_B"]
MTX_FILES = ["matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"]


def touch(*paths):
    for path in paths:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()


def load_template(workflow):
    path = files("cellhub").joinpath("configfiles", f"config_{workflow}.yaml")
    return yaml.safe_load(path.read_text())


@pytest.fixture
def cellhub_dir(tmp_path, monkeypatch):
    """A cellhub folder with cellranger, cellbender and annotation results"""
    root = tmp_path / "cellhub"
    root.mkdir()
    monkeypatch.chdir(root)

    with open("samples.tsv", "w") as out:
        out.write("sample_id\tlibrary_id\n")
        for x in LIBRARIES:
            out.write(f"sample_{x}\t{x}\n")

    with open("libraries.tsv", "w") as out:
        out.write("library_id\tfeature_type\tsample\tfastq_path\tchemistry\texpect_cells\n")
        for x in LIBRARIES:
            for feature_type in ["Gene Expression", "VDJ-T", "VDJ-B"]:
                out.write(f"{x}\t{feature_type}\t{x}\t/fastq/{x}\tauto\t5000\n")

    for x in LIBRARIES:
        for source in ["cellranger", "cellbender"]:
            for subset in ["filtered", "unfiltered"]:
                folder = f"api/{source}/counts/{subset}/{x}"
                touch(f"{folder}/h5/data.h5", *[f"{folder}/mtx/{f}" for f in MTX_FILES])
        for subset in ["filtered", "unfiltered"]:
            for modality in ["ADT", "GEX"]:
                touch(f"api/cellranger.multi/{modality}/{subset}/{x}/mtx/matrix.mtx.gz")
        touch(
            f"api/cellranger/vdj_t/unfiltered/{x}/all_contig_annotations.csv",
            f"cellranger.vdj.t.dir/{x}/outs/all_contig.fasta",
            f"cellranger.vdj.t.dir/{x}/outs/all_contig_annotations.csv",
        )

    os.symlink("cellranger/counts", "api/counts")

    touch(
        "api/cell.qc/qcmetrics/filtered/lib_A.tsv.gz",
        "api/cell.qc/scrublet/filtered/lib_A.tsv.gz",
        "api/singleR/summary/summary.tsv.gz",
        "api/singleR/Reference/labels.tsv.gz",
        "api/singleR/Reference/scores.tsv.gz",
        "api/annotation/ensembl/ensembl.to.entrez.tsv.gz",
        "api/annotation/kegg/kegg.pathways.rds",
        "celldb.dir/csvdb",
        "fetch.cells.dir/GEX.mtx.full.dir/barcodes.tsv.gz",
        "inputs/genes.gtf",
        "inputs/genes/genes.gtf",
        "inputs/genome.fa",
        "inputs/imgt.fasta",
        "inputs/integrated.h5ad",
        "inputs/known.vcf",
        "inputs/barcodes.tsv",
        "inputs/possorted_genome_bam.bam",
        "inputs/Reference.rds",
        "inputs/sets.gmt",
    )

    return root


@pytest.fixture
def dry_run():
    """Write the config of a workflow and dry-run it. Returns the text output."""

    def run(workflow, config, task="full", extra=()):
        with open(f"{workflow}.yaml", "w") as out:
            yaml.safe_dump(config, out)

        result = subprocess.run(
            [sys.executable, "-m", "cellhub.cli", workflow, task, "--local", "--dry", *extra],
            capture_output=True,
            text=True,
        )
        output = result.stdout + result.stderr
        assert result.returncode == 0, output
        return output

    return run
