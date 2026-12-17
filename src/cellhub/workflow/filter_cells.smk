"""
=====================
Workflow filter_cells
=====================

Overview
--------

This workflow extracts a given set of cells from the cellranger or cellbender h5
files.

This is useful e.g. when the cell identification has been performed with cellranger
but the cellbender corrected counts are to be used for the downstream analysis.


Configuration
-------------

The workflow requires a configured :file:`filter_cells.yaml` file, see
``cellhub filter_cells config``.


Inputs
------

The location of the cellhub instance is specified in the config: ::

   cellhub:
       location: /path/to/cellhub/instance

The source of the cell identification calls (cellranger or cellbender) and of the
counts (cellranger or cellbender) are also specified in the config.


Outputs
-------

For each library the cells are extracted and saved in h5ad and mtx format. These are
registered on the API at ``api/filter.cells``.

The counts are made available to the downstream workflows, at ``api/counts``, with
``cellhub filter_cells useCounts``.

"""

import os

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import PYTHON, SCRIPTS

RES = T.job_resources(config)

API = os.path.join(config["cellhub"]["location"], "api")

BARCODES = os.path.join(
    API,
    config["cell_id_source"],
    "counts/filtered/{library_id}/mtx/barcodes.tsv.gz",
)
H5 = os.path.join(
    API, config["cell_count_source"], "counts/unfiltered/{library_id}/h5/data.h5"
)
LIBRARIES = T.find_ids(BARCODES.format(library_id="*"))

if not LIBRARIES:
    raise WorkflowError("No input files found at " + BARCODES.format(library_id="*"))


wildcard_constraints:
    library_id=r"[^/]+",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        expand(
            "api/filter.cells/counts/filtered/{library_id}/{data_format}/manifest.yml",
            library_id=LIBRARIES,
            data_format=["h5", "mtx"],
        ),
    localrule: True


rule useCounts:
    """Set the filtered counts as the source for the downstream analysis.
    This is not run by default. There is no output, so that it runs whenever it is
    requested."""
    input:
        rules.full.input,
    localrule: True
    run:
        T.use_counts("filter.cells")


# ------------------------------- Filter cells ------------------------------ #


rule filterCells:
    """Extract the given set of cells from the unfiltered h5 file, e.g. the cells
    identified by cellranger from the cellbender results"""
    input:
        barcodes=BARCODES,
        h5=H5,
    output:
        "filter.cells.dir/{library_id}/filter.cells.h5ad",
    log:
        "filter.cells.dir/{library_id}/filter.cells.log",
    threads: RES.threads("filterCells")
    resources:
        **RES.get("filterCells"),
    shell:
        """
        {PYTHON} {SCRIPTS}/filter_h5.py \
            --barcodes={input.barcodes} \
            --h5={input.h5} \
            --outfile={output} \
            &> {log}
        """


rule mtx:
    """Save the h5ad data in mtx format for use in the downstream workflows"""
    input:
        rules.filterCells.output,
    output:
        expand("filter.cells.dir/{{library_id}}/{file}", file=T.MTX_FILES),
    log:
        "filter.cells.dir/{library_id}/mtx.log",
    params:
        mtx_dir="filter.cells.dir/{library_id}",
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


rule h5adAPI:
    """Register the h5ad files on the API (unfiltered data is not registered)"""
    input:
        rules.filterCells.output,
    output:
        "api/filter.cells/counts/filtered/{library_id}/h5/manifest.yml",
        "api/filter.cells/counts/filtered/{library_id}/h5/data.h5ad",
    localrule: True
    run:
        T.register_file(
            "filter.cells",
            wildcards.library_id,
            "h5",
            input[0],
            file_format="h5ad",
            link_name="data.h5ad",
            data_format="h5",
            file_description="filtered anndata count file",
        )


rule mtxAPI:
    """Register the mtx files on the API"""
    input:
        rules.mtx.output,
    output:
        "api/filter.cells/counts/filtered/{library_id}/mtx/manifest.yml",
        expand(
            "api/filter.cells/counts/filtered/{{library_id}}/mtx/{file}",
            file=T.MTX_FILES,
        ),
    localrule: True
    run:
        T.register_mtx(
            "filter.cells",
            wildcards.library_id,
            os.path.dirname(input[0]),
            description="filter cells count output",
        )
