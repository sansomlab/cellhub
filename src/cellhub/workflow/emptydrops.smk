"""
===================
Workflow emptydrops
===================

Overview
--------

This workflow runs emptyDrops on the unfiltered output of cellranger.


Configuration
-------------

The workflow requires a configured :file:`emptydrops.yaml` file, see
``cellhub emptydrops config``.


Inputs
------

The unfiltered cellranger count matrices that are registered on the cellhub API
at ``api/cellranger/counts/unfiltered``.


Outputs
-------

For each library, in ``emptydrops.dir``:

* a list of the barcodes that pass the emptyDrops cell identification
* a table with the barcode ranks of all barcodes (this can be used for knee plots)
* the mean number of UMI per cell

"""

import os

import yaml

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import RSCRIPTS

RES = T.job_resources(config)

MTX = "api/cellranger/counts/unfiltered/{library_id}/mtx/matrix.mtx.gz"
LIBRARIES = T.find_ids(MTX.format(library_id="*"))

if not LIBRARIES:
    raise WorkflowError("No input files found on api/cellranger/counts/unfiltered")


wildcard_constraints:
    library_id=r"[^/]+",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        expand(
            "emptydrops.dir/emptydrops.dir/{library_id}/emptyDrops_barcodes.tsv.gz",
            library_id=LIBRARIES,
        ),
        expand(
            "emptydrops.dir/meanreads.dir/{library_id}/meanUmiPerCell.tsv.gz",
            library_id=LIBRARIES,
        ),
    localrule: True


# -------------------------------- emptyDrops ------------------------------- #


rule emptyDrops:
    input:
        MTX,
    output:
        expand(
            "emptydrops.dir/emptydrops.dir/{{library_id}}/{table}.tsv.gz",
            table=[
                "barcode_ranks",
                "barcode_ranks_metadata",
                "emptyDrops",
                "emptyDrops_barcodes",
            ],
        ),
        options="emptydrops.dir/emptydrops.dir/{library_id}/emptydrops.yml",
    log:
        "emptydrops.dir/emptydrops.dir/{library_id}/emptydrops.log",
    params:
        options=lambda wildcards, input, output: {
            "FDR": float(config["emptydrops"]["FDR"]),
            "outdir": os.path.dirname(output.options),
            "cellrangerDir": os.path.dirname(input[0]),
        },
    threads: RES.threads("emptyDrops")
    resources:
        **RES.get("emptyDrops"),
    run:
        with open(output.options, "w") as handle:
            yaml.dump(params.options, handle)

        shell(
            "Rscript {RSCRIPTS}/emptydrops_run.R"
            " --task_yml={output.options} --log_filename={log} >> {log} 2>&1"
        )


rule meanReads:
    """Calculate the mean number of UMI per cell"""
    input:
        MTX,
    output:
        "emptydrops.dir/meanreads.dir/{library_id}/meanUmiPerCell.tsv.gz",
        options="emptydrops.dir/meanreads.dir/{library_id}/calculate_mean_reads.yml",
    log:
        "emptydrops.dir/meanreads.dir/{library_id}/meanreads.log",
    params:
        options=lambda wildcards, input, output: {
            "outdir": os.path.dirname(output.options),
            "cellrangerDir": os.path.dirname(input[0]),
        },
    threads: RES.threads("meanReads")
    resources:
        **RES.get("meanReads"),
    run:
        with open(output.options, "w") as handle:
            yaml.dump(params.options, handle)

        shell(
            "Rscript {RSCRIPTS}/emptydrops_calculate_mean_reads.R"
            " --task_yml={output.options} --log_filename={log} >> {log} 2>&1"
        )
