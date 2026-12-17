"""
===================
Workflow cellbender
===================

Overview
--------

This workflow uses CellBender to remove ambient UMI counts.


Configuration
-------------

The workflow is normally run in a separate directory, e.g. "cellhub_cellbender", so
that the downstream results can be compared with those from cellranger.

The workflow requires a configured :file:`cellbender.yaml` file, see
``cellhub cellbender config``.


Inputs
------

The location of the cellhub folder with the cellranger results, that are the input
for CellBender, is specified in the config. Typically the user will have two
parallel "cellhub" instances, e.g.:

#. "cellhub" <- containing a first cellhub run based on the Cellranger counts
   (counts registered with "cellhub cellranger useCounts").

#. "cellhub_cellbender" <- containing a second cellhub run using CellBender to
   correct the Cellranger counts from the first run (counts registered with
   "cellhub cellbender useCounts").


Use of GPUs
-----------

To run CellBender on a GPU set "cuda: True" in the config, and give the GPU
partition and resource of the cluster under "resources: steps: cellbender".


Outputs
-------

The cleaned CellBender h5 and mtx files are registered on the local cellhub API, at
``api/cellbender``. The h5 format is not fully compatible with the 10x h5 format. To
work around this a custom loader is used, see :mod:`cellhub.tasks.h5`.

The counts are made available to the downstream workflows, at ``api/counts``, with
``cellhub cellbender useCounts``.

"""

import os

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import PYTHON, SCRIPTS

RES = T.job_resources(config)

H5 = os.path.join(
    config["cellhub"]["location"],
    "api/cellranger/counts/unfiltered/{library_id}/h5/data.h5",
)
LIBRARIES = T.find_ids(H5.format(library_id="*"))

if not LIBRARIES:
    raise WorkflowError("No input files found at " + H5.format(library_id="*"))

CELLBENDER = config["cellbender"]
SAMPLES = config.get("samples") or {}

H5_FILES = {"filtered": "cellbender_filtered.h5", "unfiltered": "cellbender.h5"}


def sample_parameter(key):
    """Look up a parameter that has to be set for each of the libraries"""

    def lookup(wildcards):
        value = (SAMPLES.get(wildcards.library_id) or {}).get(key)
        if value is None:
            raise WorkflowError(
                f"'{key}' is not set for '{wildcards.library_id}' under"
                " 'samples' in cellbender.yaml"
            )
        return value

    return lookup


wildcard_constraints:
    library_id=r"[^/]+",
    subset="filtered|unfiltered",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        expand(
            "api/cellbender/counts/{subset}/{library_id}/{data_format}/manifest.yml",
            subset=H5_FILES,
            library_id=LIBRARIES,
            data_format=["h5", "mtx"],
        ),
    localrule: True


rule useCounts:
    """Set the cellbender counts as the source for the downstream analysis.
    This is not run by default. There is no output, so that it runs whenever it is
    requested."""
    input:
        rules.full.input,
    localrule: True
    run:
        T.use_counts("cellbender")


# -------------------------------- CellBender ------------------------------- #


rule cellbender:
    """Run CellBender, see cellbender.readthedocs.io for further details.

    The command is run in the folder of the library to avoid clashes between the
    checkpoint files of different libraries. By reducing the number of checkpoints
    and using multiple cpus a large speed up of the runtime is achieved without
    the use of GPUs."""
    input:
        H5,
    output:
        "cellbender.dir/{library_id}/cellbender.h5",
        "cellbender.dir/{library_id}/cellbender_filtered.h5",
    log:
        "cellbender.dir/{library_id}/cellbender.log",
    params:
        h5=lambda wildcards, input: os.path.abspath(input[0]),
        outdir="cellbender.dir/{library_id}",
        model=CELLBENDER["model"],
        cuda="--cuda" if CELLBENDER.get("cuda") else "",
        expected_cells=sample_parameter("expected_cells"),
        total_droplets=sample_parameter("total_droplets_included"),
        fpr=CELLBENDER["fpr"],
        epochs=CELLBENDER["epochs"],
        learning_rate=CELLBENDER["learning_rate"],
        low_count_threshold=CELLBENDER["low_count_threshold"],
    threads: RES.threads("cellbender")
    resources:
        **RES.get("cellbender"),
    shell:
        """
        cd {params.outdir}
        cellbender remove-background \
            --input={params.h5} \
            --output=cellbender.h5 \
            --model={params.model} \
            {params.cuda} \
            --expected-cells={params.expected_cells} \
            --total-droplets-included={params.total_droplets} \
            --fpr={params.fpr} \
            --epochs={params.epochs} \
            --checkpoint-mins=720 \
            --cpu-threads={threads} \
            --estimator-multiple-cpu \
            --learning-rate={params.learning_rate} \
            --low-count-threshold={params.low_count_threshold} \
            &> cellbender.log
        """


rule mtx:
    """Convert the cellbender h5 files to mtx format"""
    input:
        lambda wildcards: "cellbender.dir/{library_id}/" + H5_FILES[wildcards.subset],
    output:
        expand(
            "cellbender.dir/{{library_id}}/{{subset}}/{file}", file=T.MTX_FILES
        ),
    log:
        "cellbender.dir/{library_id}/mtx.{subset}.log",
    params:
        mtx_dir="cellbender.dir/{library_id}/{subset}",
    threads: RES.threads("mtx")
    resources:
        **RES.get("mtx"),
    shell:
        """
        {PYTHON} {SCRIPTS}/export_mtx_from_h5.py \
            --h5={input} \
            --mtx_dir={params.mtx_dir} \
            &> {log}
        """


# ----------------------------------- API ----------------------------------- #


rule h5API:
    """Register the h5 files on the API"""
    input:
        lambda wildcards: "cellbender.dir/{library_id}/" + H5_FILES[wildcards.subset],
    output:
        "api/cellbender/counts/{subset}/{library_id}/h5/manifest.yml",
        "api/cellbender/counts/{subset}/{library_id}/h5/data.h5",
    localrule: True
    run:
        T.register_file(
            "cellbender",
            wildcards.library_id,
            "h5",
            input[0],
            file_format="h5",
            link_name="data.h5",
            data_subset=wildcards.subset,
            data_format="h5",
            file_description="Cellbender h5 count file",
        )


rule mtxAPI:
    """Register the mtx files on the API"""
    input:
        rules.mtx.output,
    output:
        "api/cellbender/counts/{subset}/{library_id}/mtx/manifest.yml",
        expand(
            "api/cellbender/counts/{{subset}}/{{library_id}}/mtx/{file}",
            file=T.MTX_FILES,
        ),
    localrule: True
    run:
        T.register_mtx(
            "cellbender",
            wildcards.library_id,
            os.path.dirname(input[0]),
            data_subset=wildcards.subset,
            description="Cellbender count GEX output",
        )
