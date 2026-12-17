"""
====================
Workflow ambient_rna
====================

Overview
--------

This workflow performs the following steps:

* analyses the ambient RNA profile of each library
* compares the ambient RNA profiles across the libraries


Configuration
-------------

The workflow requires a configured :file:`ambient_rna.yaml` file, see
``cellhub ambient_rna config``.


Inputs
------

The unfiltered cellranger count matrices that are registered on the cellhub API
at ``api/cellranger/counts/unfiltered``.


Outputs
-------

* per-library plots and tables, in ``ambient.rna.dir/profile_per_input.dir``
* the comparison across libraries, in ``ambient.rna.dir/profile_compare.dir``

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

# Path to a file with barcodes to exclude (optional)
EXCLUDELIST = config.get("excludelist")


wildcard_constraints:
    library_id=r"[^/]+",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        "ambient.rna.dir/profile_compare.dir/ambient_rna_profile.tsv",
    localrule: True


# ---------------------------- Ambient RNA analysis -------------------------- #


rule ambient_rna_per_input:
    """Explore the count and gene expression profiles of the ambient droplets of a
    library. See R/scripts/ambient_rna_per_library.R for details of the output."""
    input:
        mtx=MTX,
        excludelist=[EXCLUDELIST] if T.is_set(EXCLUDELIST) else [],
    output:
        genes="ambient.rna.dir/profile_per_input.dir/{library_id}/ambient_genes.txt.gz",
        options="ambient.rna.dir/profile_per_input.dir/{library_id}/ambient_rna.yml",
    log:
        "ambient.rna.dir/profile_per_input.dir/{library_id}/ambient_rna.log",
    threads: RES.threads("ambient_rna_per_input")
    resources:
        **RES.get("ambient_rna_per_input"),
    run:
        options = {
            "umi": int(config["ambientRNA"]["umi"]),
            "cellranger_dir": os.path.dirname(input.mtx),
            "outdir": os.path.dirname(output.genes),
            "library_name": wildcards.library_id,
        }
        if input.excludelist:
            options["excludelist"] = str(input.excludelist)

        with open(output.options, "w") as handle:
            yaml.dump(options, handle)

        shell(
            "Rscript {RSCRIPTS}/ambient_rna_per_library.R"
            " --task_yml={output.options} --log_filename={log} >> {log} 2>&1"
        )


rule ambient_rna_compare:
    """Compare the expression of the top ambient RNA genes across the libraries"""
    input:
        expand(rules.ambient_rna_per_input.output.genes, library_id=LIBRARIES),
    output:
        profile="ambient.rna.dir/profile_compare.dir/ambient_rna_profile.tsv",
        options="ambient.rna.dir/profile_compare.dir/ambient_rna_compare.yml",
    log:
        "ambient.rna.dir/profile_compare.dir/ambient_rna_compare.log",
    threads: RES.threads("ambient_rna_compare")
    resources:
        **RES.get("ambient_rna_compare"),
    run:
        options = {
            "library_indir": ",".join(os.path.dirname(x) for x in input),
            "library_id": ",".join(LIBRARIES),
            "outdir": os.path.dirname(output.profile),
        }

        with open(output.options, "w") as handle:
            yaml.dump(options, handle)

        shell(
            "Rscript {RSCRIPTS}/ambient_rna_compare.R"
            " --task_yml={output.options} --log_filename={log} >> {log} 2>&1"
        )
