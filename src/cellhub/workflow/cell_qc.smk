"""
================
Workflow cell_qc
================

Overview
--------

This workflow computes per-cell QC statistics for the filtered count matrices on
the cellhub API:

* per-cell QC metrics (R/scripts/qc_metrics.R)
* doublet scores, using Scrublet (scripts/qc_scrublet.py)


Configuration
-------------

The workflow requires a configured :file:`cell_qc.yaml` file, see
``cellhub cell_qc config``.


Inputs
------

The market matrix files registered at ``api/counts/filtered``. These are set by
the ``useCounts`` target of the cellranger, cellbender or filter_cells workflow.


Outputs
-------

Per-library tables that are registered on the API at ``api/cell.qc/qcmetrics``
and ``api/cell.qc/scrublet``.

"""

import os

import pandas as pd

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import PYTHON, RSCRIPTS, SCRIPTS

RES = T.job_resources(config)

MTX = "api/counts/filtered/{library_id}/mtx/matrix.mtx.gz"
LIBRARIES = T.find_ids(MTX.format(library_id="*"))

if not LIBRARIES:
    raise WorkflowError(
        "No input files found on api/counts. Counts from the upstream workflow "
        "are registered with 'cellhub <upstream workflow> useCounts'."
    )

QC = config["calculate_qc_metrics"]
SCRUBLET = config["scrublet"]


def optional_file(value):
    """Optional input files are set to 'none' when they are not used"""
    return [value] if T.is_set(value) else []


def whitelist(wildcards):
    """The barcodes to which the Scrublet run is restricted (optional)"""
    if not SCRUBLET.get("subset"):
        return []
    libraries = pd.read_csv(config["input"]["libraries"], sep="\t")
    if "whitelist" not in libraries.columns:
        raise WorkflowError(
            "scrublet: subset requires a 'whitelist' column in "
            + config["input"]["libraries"]
        )
    hits = libraries.loc[
        libraries["library_id"] == wildcards.library_id, "whitelist"
    ].unique()
    if len(hits) != 1:
        raise WorkflowError(f"No unique whitelist for {wildcards.library_id}")
    return hits[0]


wildcard_constraints:
    library_id=r"[^/]+",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        "api/cell.qc/qcmetrics/filtered/manifest.yml",
        "api/cell.qc/scrublet/filtered/manifest.yml",
    localrule: True


# -------------------------------- QC metrics ------------------------------- #


rule qcmetrics:
    input:
        mtx=MTX,
        genesets=optional_file(QC.get("geneset_file")),
        barcodes=optional_file(QC.get("barcodes_to_label_as_True")),
    output:
        "cell.qc.dir/qcmetric.dir/{library_id}.tsv.gz",
    log:
        "cell.qc.dir/qcmetric.dir/{library_id}.log",
    params:
        mtx_dir=lambda wildcards, input: os.path.dirname(input.mtx),
        genesets=lambda wildcards, input: (
            f"--genesets_file={input.genesets}" if input.genesets else ""
        ),
        barcodes=lambda wildcards, input: (
            f"--barcodes_to_label_as_True={input.barcodes}" if input.barcodes else ""
        ),
    threads: RES.threads("qcmetrics")
    resources:
        **RES.get("qcmetrics"),
    shell:
        """
        Rscript {RSCRIPTS}/qc_metrics.R \
            --cellranger_dir={params.mtx_dir} \
            --library_id={wildcards.library_id} \
            --numcores={threads} \
            --log_filename={log} \
            --outfile={output} \
            {params.genesets} \
            {params.barcodes} \
            >> {log} 2>&1
        """


rule qcmetricsAPI:
    """Add the QC metrics to the API"""
    input:
        expand(rules.qcmetrics.output, library_id=LIBRARIES),
    output:
        "api/cell.qc/qcmetrics/filtered/manifest.yml",
        expand(
            "api/cell.qc/qcmetrics/filtered/{library_id}.tsv.gz",
            library_id=LIBRARIES,
        ),
    localrule: True
    run:
        x = T.api("cell.qc")
        x.define_dataset(
            analysis_name="qcmetrics",
            data_subset="filtered",
            file_set={
                os.path.basename(path): {
                    "path": path,
                    "description": "qcmetric table for library "
                    + os.path.basename(path),
                    "format": "tsv",
                }
                for path in input
            },
            analysis_description="per library tables of cell GEX qc statistics",
        )
        x.register_dataset()


# --------------------------------- Scrublet -------------------------------- #


rule scrublet:
    input:
        mtx=MTX,
        whitelist=whitelist,
    output:
        tsv="cell.qc.dir/scrublet.dir/{library_id}.tsv.gz",
        histogram="cell.qc.dir/scrublet.dir/{library_id}_doublet_score_histogram.png",
        umap="cell.qc.dir/scrublet.dir/{library_id}_doublet_score_umap.png",
    log:
        "cell.qc.dir/scrublet.dir/{library_id}.log",
    params:
        mtx_dir=lambda wildcards, input: os.path.dirname(input.mtx),
        outdir="cell.qc.dir/scrublet.dir",
        subset=lambda wildcards, input: (
            f"--keep_barcodes_file={input.whitelist}" if input.whitelist else ""
        ),
        expected_doublet_rate=SCRUBLET["expected_doublet_rate"],
        min_counts=SCRUBLET["min_counts"],
        min_cells=SCRUBLET["min_cells"],
        min_gene_variability_pctl=SCRUBLET["min_gene_variability_pctl"],
        n_prin_comps=SCRUBLET["n_prin_comps"],
    threads: RES.threads("scrublet")
    resources:
        **RES.get("scrublet"),
    shell:
        """
        {PYTHON} {SCRIPTS}/qc_scrublet.py \
            --cellranger_dir={params.mtx_dir} \
            {params.subset} \
            --library_id={wildcards.library_id} \
            --expected_doublet_rate={params.expected_doublet_rate} \
            --min_counts={params.min_counts} \
            --min_cells={params.min_cells} \
            --min_gene_variability_pctl={params.min_gene_variability_pctl} \
            --n_prin_comps={params.n_prin_comps} \
            --outdir={params.outdir} \
            &> {log}
        """


rule scrubletAPI:
    """Add the Scrublet results to the API"""
    input:
        expand(rules.scrublet.output.tsv, library_id=LIBRARIES),
    output:
        "api/cell.qc/scrublet/filtered/manifest.yml",
        expand(
            "api/cell.qc/scrublet/filtered/{library_id}.tsv.gz",
            library_id=LIBRARIES,
        ),
    localrule: True
    run:
        x = T.api("cell.qc")
        x.define_dataset(
            analysis_name="scrublet",
            data_subset="filtered",
            file_set={
                os.path.basename(path): {
                    "path": path,
                    "description": "scrublet table for library "
                    + os.path.basename(path),
                    "format": "tsv",
                }
                for path in input
            },
            analysis_description="per library tables of cell scrublet scores",
        )
        x.register_dataset()
