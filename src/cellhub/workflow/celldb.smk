"""
===============
Workflow celldb
===============

Overview
--------

This workflow loads the per-cell tables on the cellhub API, and the sample
metadata, into a sqlite database. A view named "final" is made, from which the
cells are selected with the fetch_cells workflow.


Configuration
-------------

The workflow requires a configured :file:`celldb.yaml` file, see
``cellhub celldb config``. The tables to load are listed in the config. Additional
tables can be loaded by adding them to the config, and used by adding them to the
query that makes the "final" view.


Inputs
------

* the sample table
* the tables on the cellhub API, as listed in the config


Outputs
-------

* ``celldb.dir/csvdb``: the sqlite database

The whole database is built again whenever one of the tables changes.

"""

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
import cellhub.tasks.celldb as celldb

RES = T.job_resources(config)

VIEW_QUERY = config["table"]["final"]["sql_query"]

# Tables are loaded unless they are switched off with "active: False"
TABLES = {
    key: table
    for key, table in config["table"].items()
    if key != "final" and table.get("active", True)
}


def table_inputs(wildcards):
    return [x for table in TABLES.values() for x in celldb.table_files(table)]


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        "celldb.dir/csvdb",
    localrule: True


# ------------------------------- The database ------------------------------ #


rule celldb:
    input:
        table_inputs,
    output:
        "celldb.dir/csvdb",
    log:
        "celldb.dir/csvdb.log",
    params:
        tables=list(TABLES.values()),
        view_query=VIEW_QUERY,
    threads: RES.threads("celldb")
    resources:
        **RES.get("celldb"),
    run:
        import contextlib

        with open(log[0], "w") as handle, contextlib.redirect_stdout(handle):
            celldb.build(params.tables, params.view_query, output[0])
