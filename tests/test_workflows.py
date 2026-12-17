"""Dry-run each of the workflows with the settings of its config template."""

import subprocess
import sys

import pytest
import yaml
from conftest import LIBRARIES, load_template

from cellhub.cli import WORKFLOWS


def configure(workflow):
    """Set the values that have to be provided by the user"""
    config = load_template(workflow)

    if workflow == "cellranger":
        config["vdj_t"]["reference"] = config["vdj_b"]["reference"] = "/reference"
    elif workflow == "reference":
        config["gex"].update(gtf_file="inputs/genes.gtf", fasta_file="inputs/genome.fa")
        config["vdj"].update(fasta_file="inputs/imgt.fasta")
    elif workflow in ("cellbender", "filter_cells", "fetch_cells"):
        config["cellhub"]["location"] = "."
        if workflow == "cellbender":
            config["samples"] = {
                x: {"expected_cells": 5000, "total_droplets_included": 15000}
                for x in LIBRARIES
            }
    elif workflow == "singleR":
        config["reference"].update(stash_dir="inputs", data="Reference")
    elif workflow == "velocyto":
        config["velocyto"]["cellranger_anno"] = "inputs"
        with open("input_samples.tsv", "w") as out:
            out.write("sample_id\tpath\tbarcodes\ns1\tinputs\tinputs/barcodes.tsv\n")
    elif workflow == "souporcell":
        config["genome-reference"] = "inputs/genome.fa"
        with open("demultiplex.tsv", "w") as out:
            out.write(
                "library_id\tbam_file\tbarcode_file\tcluster_num\tvcf_file\tsample_names\n"
                "lib_A\tinputs/possorted_genome_bam.bam\tinputs/barcodes.tsv\t2\t"
                "inputs/known.vcf\tdonor_1 donor_2\n"
            )
    elif workflow == "cluster":
        config["source"].update(cellhub=".", anndata="inputs/integrated.h5ad")
        config["gmt_pathway_files"] = {"sets": "inputs/sets.gmt"}

    return config


# The rules that are expected to be part of the dry-run
EXPECTED = {
    "reference": ["gex_make_gtf", "gex_make_ref", "vdj_make_ref"],
    "cellranger": ["count", "mtxAPI", "h5API", "vdj", "vdjAPI", "mergeVDJ"],
    "emptydrops": ["emptyDrops", "meanReads"],
    "ambient_rna": ["ambient_rna_per_input", "ambient_rna_compare"],
    "cellbender": ["cellbender", "mtx", "h5API", "mtxAPI"],
    "filter_cells": ["filterCells", "mtx", "h5adAPI", "mtxAPI"],
    "velocyto": ["sortBam", "runVelocyto"],
    "cell_qc": ["qcmetrics", "scrublet", "qcmetricsAPI", "scrubletAPI"],
    "singleR": ["singleR", "concatenate", "summary", "singleRAPI", "summaryAPI"],
    "dehash": ["gmmDemux", "parseGmmDemux", "gmmAPI"],
    "souporcell": ["souporcell", "postsouporcell", "souporcellAPI"],
    "tcr": ["scirpyTCR", "dandelion_preprocessing", "dandelionTCR"],
    "annotation": ["fetchEnsembl", "fetchKegg", "ensemblAPI", "keggAPI"],
    "celldb": ["celldb"],
    "fetch_cells": ["fetchCells", "fetchCounts"],
    "adt_norm": ["depth", "depthAPI", "adt_plot_norm", "dsb_norm", "median_clr_norm"],
    "cluster": ["preflight", "neighbourGraph", "cluster", "UMAP", "summaryReport"],
}


def job_names(output):
    table = output.split("Job stats:")[1].split("\ntotal")[0]
    return {line.split()[0] for line in table.splitlines() if line.strip()}


def test_every_workflow_is_tested():
    assert set(EXPECTED) == set(WORKFLOWS)


@pytest.mark.parametrize("workflow", WORKFLOWS)
def test_dry_run(workflow, cellhub_dir, dry_run):
    if workflow == "celldb":
        (cellhub_dir / "celldb.dir" / "csvdb").unlink()
    output = dry_run(workflow, configure(workflow))
    assert set(EXPECTED[workflow]) <= job_names(output)


@pytest.mark.parametrize(
    "workflow,task",
    [(workflow, task) for workflow, (_, tasks) in WORKFLOWS.items() for task in tasks],
)
def test_additional_targets(workflow, task, cellhub_dir, dry_run):
    assert task in job_names(dry_run(workflow, configure(workflow), task))


def test_cluster_optional_tasks(cellhub_dir, dry_run):
    config = configure("cluster")
    config["run"] = {key: False for key in config["run"]}
    jobs = job_names(dry_run("cluster", config))
    assert not jobs & {"paga", "compareClusters", "plotSingleR", "dePlotsTex"}

    config["run"] = {key: True for key in config["run"]}
    config["markers"].update(conserved=True, conserved_factor="condition")
    jobs = job_names(dry_run("cluster", config))
    assert {"paga", "compareClusters", "plotSingleR", "dePlotsTex"} <= jobs


def test_adding_a_library_does_not_rerun_the_others(cellhub_dir, dry_run):
    """The other libraries must not be mapped again"""
    config = configure("cellranger")
    for x in LIBRARIES:
        (cellhub_dir / f"cellranger.vdj.b.dir/{x}.sentinel").parent.mkdir(exist_ok=True)
        (cellhub_dir / f"cellranger.vdj.b.dir/{x}.sentinel").touch()
        (cellhub_dir / f"cellranger.vdj.t.dir/{x}.sentinel").touch()
        (cellhub_dir / "cellranger.count.dir").mkdir(exist_ok=True)
        (cellhub_dir / f"cellranger.count.dir/{x}.csv").touch()
        (cellhub_dir / f"cellranger.count.dir/{x}.sentinel").touch()

    with open("libraries.tsv", "a") as out:
        out.write("lib_C\tGene Expression\tlib_C\t/fastq/lib_C\tauto\t5000\n")

    output = dry_run("cellranger", config)
    assert "cellranger.count.dir/lib_C.log" in output
    assert "log: cellranger.count.dir/lib_A.log" not in output
    assert "rule vdj:" not in output


def test_no_counts(tmp_path, monkeypatch):
    """There is an informative error if no counts have been registered"""
    monkeypatch.chdir(tmp_path)
    with open("cell_qc.yaml", "w") as out:
        yaml.safe_dump(load_template("cell_qc"), out)
    result = subprocess.run(
        [sys.executable, "-m", "cellhub.cli", "cell_qc", "full", "--local", "--dry"],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert "useCounts" in result.stdout + result.stderr
