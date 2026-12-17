"""
====================
Workflow fetch_cells
====================

Overview
--------

This workflow fetches a given set of cells from a cellhub instance into a single
anndata object.


Configuration
-------------

It is recommended to fetch the cells into a new directory. Fetching of multiple
datasets per directory is (deliberately) not supported.

The workflow requires a configured :file:`fetch_cells.yaml` file, see
``cellhub fetch_cells config``.


Inputs
------

The location of the cellhub instance is specified in the config: ::

   cellhub:
       location: /path/to/cellhub/instance

The cells to retrieve are specified as an SQL statement (query) that is executed
against the "final" view of the cellhub database: ::

    cellhub:
        sql_query: >-
            select * from final
            where pct_mitochondrial < 10
            and ngenes > 200;

The counts of the cells are then retrieved from the API.


Outputs
-------

* ``fetch.cells.dir/cell.table.tsv.gz``: the metadata of the selected cells
* ``anndata.dir/counts.h5ad``: an anndata object with the counts and metadata

"""

import os

import cellhub.tasks as T
import cellhub.tasks.celldb as celldb
from cellhub.tasks import PYTHON, SCRIPTS

RES = T.job_resources(config)

CELLHUB = config["cellhub"]["location"]
SAMPLE = config.get("sample", "all")


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        "anndata.dir/counts.h5ad",
    localrule: True


# --------------------------------- The cells -------------------------------- #


rule fetchCells:
    """Fetch the table of the selected cells from the database"""
    input:
        os.path.join(CELLHUB, "celldb.dir", "csvdb"),
    output:
        "fetch.cells.dir/cell.table.tsv.gz",
    params:
        query=config["cellhub"]["sql_query"],
        sample=None if str(SAMPLE).lower() == "all" else int(SAMPLE),
        seed=int(config.get("sample_seed") or 0),
    threads: RES.threads("fetchCells")
    resources:
        **RES.get("fetchCells"),
    run:
        ncells = celldb.fetch(
            input[0], params.query, output[0], params.sample, params.seed
        )
        print(f"fetched {ncells} cells")


rule fetchCounts:
    """Extract the target cells into a single anndata object.
    Note that this contains all the modalities by default."""
    input:
        "fetch.cells.dir/cell.table.tsv.gz",
    output:
        "anndata.dir/counts.h5ad",
    log:
        "anndata.dir/gex.log",
    params:
        feature_type=config["feature_type"],
        api=os.path.join(CELLHUB, "api"),
        outdir="anndata.dir",
    threads: RES.threads("fetchCounts")
    resources:
        **RES.get("fetchCounts"),
    shell:
        """
        {PYTHON} {SCRIPTS}/fetch_cells_from_h5.py \
            --cells={input} \
            --feature_type={params.feature_type} \
            --api={params.api} \
            --outname=counts.h5ad \
            --outdir={params.outdir} \
            &> {log}
        """
