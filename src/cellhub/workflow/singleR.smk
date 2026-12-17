"""
================
Workflow singleR
================

Overview
--------

This workflow runs `SingleR <https://bioconductor.org/packages/SingleR>`_ for cell
identity prediction. SingleR:

#. runs at cell level (cells are scored independently)
#. uses a non-parametric correlation test (i.e. monotonic transformations of the
   test data have no effect).

Given these facts, cellhub runs SingleR on the raw counts, upstream, to (a) help
with cell QC and (b) save time in the interpretation phase. The workflow operates
on the Ensembl ids.


Configuration
-------------

The workflow requires a configured :file:`singleR.yaml` file, see
``cellhub singleR config``. It is run in the cellhub directory.


Inputs
------

#. The filtered market matrix files on the cellhub API (``api/counts/filtered``).
#. The references, obtained with the Bioconductor celldex package. As these are
   slow to download they need to be stashed as rds files beforehand, with
   R/scripts/singleR_stash_references.R. The location is given in the config.


Outputs
-------

The scores and predictions for each of the references, and a summary table, are
registered on the API at ``api/singleR``.

"""

import os

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import PYTHON, RSCRIPTS, SCRIPTS

RES = T.job_resources(config)

MTX = "api/counts/filtered/{library_id}/mtx/matrix.mtx.gz"
LIBRARIES = T.find_ids(MTX.format(library_id="*"))

if not LIBRARIES:
    raise WorkflowError("No input files found on api/counts")

STASH_DIR = config["reference"]["stash_dir"]
REFERENCES = T.split_list(config["reference"].get("data"))

if not REFERENCES:
    raise WorkflowError("No references set under 'reference: data' in singleR.yaml")


wildcard_constraints:
    library_id=r"[^/]+",
    reference="|".join(REFERENCES),
    table="labels|scores",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        "api/singleR/summary/manifest.yml",
        expand("api/singleR/{reference}/manifest.yml", reference=REFERENCES),
    localrule: True


# --------------------------------- SingleR --------------------------------- #


rule singleR:
    input:
        mtx=MTX,
        reference=os.path.join(STASH_DIR, "{reference}.rds"),
    output:
        labels="singleR.dir/{reference}/{library_id}.labels.tsv.gz",
        scores="singleR.dir/{reference}/{library_id}.scores.tsv.gz",
    log:
        "singleR.dir/{reference}/{library_id}.log",
    params:
        mtx_dir=lambda wildcards, input: os.path.dirname(input.mtx),
        stash_dir=STASH_DIR,
        outdir="singleR.dir/{reference}",
    threads: RES.threads("singleR")
    resources:
        **RES.get("singleR"),
    shell:
        """
        Rscript {RSCRIPTS}/singleR_run.R \
            --mtxdir={params.mtx_dir} \
            --sample={wildcards.library_id} \
            --reference={wildcards.reference} \
            --refstashdir={params.stash_dir} \
            --workers={threads} \
            --outdir={params.outdir} \
            &> {log}
        """


rule concatenate:
    """Concatenate the label or score tables of all the libraries"""
    input:
        expand(
            "singleR.dir/{{reference}}/{library_id}.{{table}}.tsv.gz",
            library_id=LIBRARIES,
        ),
    output:
        "singleR.dir/out.dir/{reference}/{table}.tsv.gz",
    threads: RES.threads("concatenate")
    resources:
        **RES.get("concatenate"),
    shell:
        """
        zcat {input} \
            | awk 'NR!=1 {{ while (/^barcode/) getline; }} 1 {{print}}' \
            | gzip -c > {output}
        """


rule summary:
    """Make a summary table that can be included in the cell metadata"""
    input:
        expand("singleR.dir/out.dir/{reference}/labels.tsv.gz", reference=REFERENCES),
    output:
        "singleR.dir/out.dir/summary.tsv.gz",
    log:
        "singleR.dir/out.dir/summary.log",
    params:
        label_tables=lambda wildcards, input: ",".join(input),
    threads: RES.threads("summary")
    resources:
        **RES.get("summary"),
    shell:
        """
        {PYTHON} {SCRIPTS}/singleR_summary.py \
            --label_tables={params.label_tables} \
            --outfile={output} \
            &> {log}
        """


# ----------------------------------- API ----------------------------------- #


rule singleRAPI:
    """Add the results for a reference to the API"""
    input:
        labels="singleR.dir/out.dir/{reference}/labels.tsv.gz",
        scores="singleR.dir/out.dir/{reference}/scores.tsv.gz",
    output:
        "api/singleR/{reference}/manifest.yml",
        "api/singleR/{reference}/labels.tsv.gz",
        "api/singleR/{reference}/scores.tsv.gz",
    localrule: True
    run:
        x = T.api("singleR")
        x.define_dataset(
            analysis_name=wildcards.reference,
            file_set={
                "labels": {
                    "path": input.labels,
                    "description": "single R label predictions",
                    "format": "tsv",
                },
                "scores": {
                    "path": input.scores,
                    "description": "single R prediction scores",
                    "format": "tsv",
                },
            },
            analysis_description="Aggregated SingleR prediction results",
        )
        x.register_dataset()


rule summaryAPI:
    """Add the summary table to the API"""
    input:
        rules.summary.output,
    output:
        "api/singleR/summary/manifest.yml",
        "api/singleR/summary/summary.tsv.gz",
    localrule: True
    run:
        x = T.api("singleR")
        x.define_dataset(
            analysis_name="summary",
            file_set={
                "summary": {
                    "path": input[0],
                    "description": "cross-reference summary of pruned.labels",
                    "format": "tsv",
                }
            },
            analysis_description="Summary of SingleR prediction results",
        )
        x.register_dataset()
