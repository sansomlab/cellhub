"""
============
Workflow tcr
============

Overview
--------

This workflow performs a series of tasks aimed at the TCR analysis of single cell RNA
sequencing data. It identifies the TCR chains and contigs of each cell with scirpy
and with dandelion.

The following will either be performed downstream or implemented in the future:

* chain QC, in order to highlight multichain cells and to annotate cell types with
  specific, distinctive chain configurations
* clonotype analysis, i.e. the calculation of diversity indices and the listing of
  enriched clonotypes
* clustering of CDR3 sequences, to identify clonal neighbours
* identification of whether, for each TCR, a known antigenic specificity can be
  predicted


Configuration
-------------

The workflow requires a configured :file:`tcr.yaml` file, see ``cellhub tcr config``.
It is run in the cellhub directory.


Inputs
------

* ``api/cellranger/vdj_t``: the TCR contig annotations
* ``cellranger.vdj.t.dir``: the output of cellranger vdj. This is needed because the
  fasta files that are used by dandelion are not available on the API


Dependencies
------------

* apptainer: https://github.com/apptainer/apptainer
* the dandelion container, e.g. by loading the dandelion module


Outputs
-------

* ``scirpy.dir``: for each library, a table with the barcode metadata and the AIRR
  formatted contigs
* ``dandelion.dir``: for each library, tables with the barcode metadata and dandelion
  objects for downstream processing

"""

import os
import shutil

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import PYTHON, SCRIPTS

RES = T.job_resources(config)

CONTIGS = "api/cellranger/vdj_t/unfiltered/{library_id}/all_contig_annotations.csv"
LIBRARIES = T.find_ids(CONTIGS.format(library_id="*"))

if not LIBRARIES:
    raise WorkflowError("No input files found at " + CONTIGS.format(library_id="*"))

DANDELION = config["dandelion"]


wildcard_constraints:
    library_id=r"[^/]+",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        expand("scirpy.dir/{library_id}.scirpy.tsv.gz", library_id=LIBRARIES),
        expand("dandelion.dir/{library_id}.dandelion_meta.tsv", library_id=LIBRARIES),
    localrule: True


# ---------------------------------- scirpy --------------------------------- #


rule scirpyTCR:
    """Create the TCR chain table"""
    input:
        CONTIGS,
    output:
        "scirpy.dir/{library_id}.scirpy.tsv.gz",
        "scirpy.dir/{library_id}.scirpy_AIRR.tsv",
    log:
        "scirpy.dir/{library_id}.scirpy.log",
    params:
        prefix="scirpy.dir/{library_id}.scirpy",
    threads: RES.threads("scirpyTCR")
    resources:
        **RES.get("scirpyTCR"),
    shell:
        """
        {PYTHON} {SCRIPTS}/tcr_scirpy.py \
            --contig_path {input} \
            --outfile_prefix {params.prefix} \
            &> {log}
        """


# -------------------------------- dandelion -------------------------------- #


rule dandelion_setup:
    """Set up the folder of a library for dandelion.
    The files are copied because dandelion does not handle links correctly."""
    input:
        "cellranger.vdj.t.dir/{library_id}/outs/all_contig.fasta",
        "cellranger.vdj.t.dir/{library_id}/outs/all_contig_annotations.csv",
    output:
        "dandelion.dir/{library_id}/all_contig.fasta",
        "dandelion.dir/{library_id}/all_contig_annotations.csv",
    localrule: True
    run:
        for source, target in zip(input, output):
            shutil.copy(source, target)


rule dandelion_meta:
    """Make the table that dandelion can use to label the barcodes per sample.

    The prefix is the name of the sample. In the future this should be changed to the
    name of the individual from which the sample was obtained."""
    output:
        "dandelion.dir/meta.csv",
    params:
        libraries=LIBRARIES,
    localrule: True
    run:
        with open(output[0], "w") as meta:
            meta.write("sample,prefix\n")
            for library_id in params.libraries:
                meta.write(f"{library_id},{library_id}\n")


rule dandelion_preprocessing:
    """Run the dandelion pre-processing for all the libraries, using the container.

    Apptainer passes the $HOME environment variable to the container. However it
    seems that $HOME must be readable by "others" to work. Setting the home directory
    to the dandelion folder avoids errors related to this."""
    input:
        expand(
            "dandelion.dir/{library_id}/{file}",
            library_id=LIBRARIES,
            file=["all_contig.fasta", "all_contig_annotations.csv"],
        ),
        "dandelion.dir/meta.csv",
    output:
        expand(
            "dandelion.dir/{library_id}/dandelion/all_contig_dandelion.tsv",
            library_id=LIBRARIES,
        ),
    log:
        "dandelion.dir/dandelion_preprocessing.log",
    params:
        container=DANDELION.get("container") or "$DNDLN",
        options=" ".join(
            [
                (
                    "--filter_to_high_confidence"
                    if DANDELION.get("high_confidence", True)
                    else ""
                ),
                "--meta meta.csv" if DANDELION.get("meta", True) else "",
            ]
        ),
    threads: RES.threads("dandelion_preprocessing")
    resources:
        **RES.get("dandelion_preprocessing"),
    shell:
        """
        cd dandelion.dir
        apptainer run \
            --writable-tmpfs \
            -B $PWD \
            -H $PWD \
            {params.container} \
            dandelion-preprocess \
            --chain TR \
            {params.options} \
            &> dandelion_preprocessing.log
        """


rule dandelionTCR:
    """Create the TCR chain metadata tables and dandelion objects"""
    input:
        "dandelion.dir/{library_id}/dandelion/all_contig_dandelion.tsv",
    output:
        "dandelion.dir/{library_id}.dandelion_meta.tsv",
        "dandelion.dir/{library_id}.dandelion_meta_filtered.tsv",
        "dandelion.dir/{library_id}.dandelion.h5ddl",
        "dandelion.dir/{library_id}.dandelion_filtered.h5ddl",
    log:
        "dandelion.dir/{library_id}.dandelion.log",
    params:
        prefix="dandelion.dir/{library_id}.dandelion",
    threads: RES.threads("dandelionTCR")
    resources:
        **RES.get("dandelionTCR"),
    shell:
        """
        {PYTHON} {SCRIPTS}/tcr_dandelion.py \
            --contig_path {input} \
            --outfile_prefix {params.prefix} \
            &> {log}
        """
