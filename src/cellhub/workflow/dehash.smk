"""
===============
Workflow dehash
===============

Overview
--------

This workflow dehashes cells which have been multiplexed using hash tag oligos
(HTOs). Two methods are available:

* GMM-Demux, which is run by default
* demuxEM, which is run with ``cellhub dehash demuxemAPI``


Configuration
-------------

The workflow requires a configured :file:`dehash.yaml` file, see
``cellhub dehash config``.


Inputs
------

The filtered (and for demuxEM, the unfiltered) counts on the cellhub API, at
``api/counts``.


Outputs
-------

Per-library tables of the dehashing results that are registered on the API at
``api/dehash``.

"""

import os

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
import cellhub.tasks.dehash as dehash
from cellhub.tasks import PYTHON, SCRIPTS

RES = T.job_resources(config)

MTX = "api/counts/filtered/{library_id}/mtx/matrix.mtx.gz"
LIBRARIES = T.find_ids(MTX.format(library_id="*"))

if not LIBRARIES:
    raise WorkflowError("No input files found on api/counts")


def library_setting(section, key):
    """Look up a setting that may be given separately for each of the libraries"""

    def lookup(wildcards):
        settings = config[section]
        if not settings.get("per_library"):
            return settings[key]
        if wildcards.library_id not in settings:
            raise WorkflowError(
                f"'{section}: per_library' is True but there is no entry for"
                f" '{wildcards.library_id}'"
            )
        return settings[wildcards.library_id]

    return lookup


def hto_names(wildcards):
    return ",".join(T.split_list(library_setting("hto", "names")(wildcards)))


wildcard_constraints:
    library_id=r"[^/]+",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        "api/dehash/gmm.demux/filtered/manifest.yml",
    localrule: True


# -------------------------------- GMM-Demux -------------------------------- #


rule gmmDemux:
    """Run GMM-Demux"""
    input:
        mtx=MTX,
    output:
        "dehash.dir/gmm.demux.dir/{library_id}/simple/GMM_simplified.csv",
        "dehash.dir/gmm.demux.dir/{library_id}/simple/GMM_simplified.config",
    log:
        "dehash.dir/gmm.demux.dir/{library_id}.gmm.demux.log",
    params:
        mtx_dir=lambda wildcards, input: os.path.dirname(input.mtx),
        outdir="dehash.dir/gmm.demux.dir/{library_id}",
        htos=hto_names,
        threshold=library_setting("gmm_demux", "threshold"),
        ncells=config["gmm_demux"]["ncells"],
    threads: RES.threads("gmmDemux")
    resources:
        **RES.get("gmmDemux"),
    shell:
        """
        GMM-demux {params.mtx_dir} \
            {params.htos:q} \
            --threshold {params.threshold} \
            --full {params.outdir}/full \
            --simplified {params.outdir}/simple \
            --output {params.outdir}/SSD \
            --summary {params.ncells} \
            --report {params.outdir}/report \
            &> {log}
        """


rule parseGmmDemux:
    """Parse the GMM-Demux results. The output has the columns gmm_cluster_id,
    gmm_confidence, gmm_call, barcode, library_id and gmm_singlet."""
    input:
        rules.gmmDemux.output,
    output:
        "dehash.dir/gmm.demux.dir/results.dir/{library_id}.tsv.gz",
    params:
        indir="dehash.dir/gmm.demux.dir/{library_id}",
        htos=hto_names,
    localrule: True
    run:
        dehash.parse_gmmdemux(
            params.indir,
            os.path.dirname(output[0]),
            wildcards.library_id,
            params.htos.split(","),
        )


rule gmmAPI:
    """Register the GMM-Demux results on the API"""
    input:
        expand(rules.parseGmmDemux.output, library_id=LIBRARIES),
    output:
        "api/dehash/gmm.demux/filtered/manifest.yml",
        expand(
            "api/dehash/gmm.demux/filtered/{library_id}.tsv.gz", library_id=LIBRARIES
        ),
    localrule: True
    run:
        x = T.api("dehash")
        x.define_dataset(
            analysis_name="gmm.demux",
            data_subset="filtered",
            file_set={
                library_id: {
                    "path": path,
                    "description": "Parsed GMM-demux results for " + library_id,
                    "format": "tsv",
                }
                for library_id, path in zip(LIBRARIES, input)
            },
            analysis_description="per library tables of GMM-demux results",
        )
        x.register_dataset()


# --------------------------------- demuxEM --------------------------------- #


rule hashCountCSV:
    """Make the hash count csv table for demuxEM"""
    input:
        mtx=MTX,
    output:
        "dehash.dir/demuxEM.dir/{library_id}.demuxEM.hash.count.csv.gz",
    log:
        "dehash.dir/demuxEM.dir/{library_id}.demuxEM.hash.count.log",
    params:
        mtx_dir=lambda wildcards, input: os.path.dirname(input.mtx),
        htos=hto_names,
    threads: RES.threads("hashCountCSV")
    resources:
        **RES.get("hashCountCSV"),
    shell:
        """
        {PYTHON} {SCRIPTS}/dehash_hash_counts.py \
            --mtx_dir={params.mtx_dir} \
            --htos={params.htos:q} \
            --outfile={output} \
            &> {log}
        """


rule demuxEM:
    """Run demuxEM"""
    input:
        h5="api/counts/unfiltered/{library_id}/h5/data.h5",
        hash_counts=rules.hashCountCSV.output,
    output:
        "dehash.dir/demuxEM.dir/{library_id}.out.demuxEM.zarr.zip",
    log:
        "dehash.dir/demuxEM.dir/{library_id}.demuxEM.log",
    params:
        prefix="dehash.dir/demuxEM.dir/{library_id}",
    threads: RES.threads("demuxEM")
    resources:
        **RES.get("demuxEM"),
    shell:
        """
        demuxEM \
            --generate-diagnostic-plots \
            --min-num-genes=100 \
            --min-num-umis=100 \
            --min-signal-hashtag=10 \
            {input.h5} \
            {input.hash_counts} \
            {params.prefix} \
            &> {log}
        """


rule parseDemuxEM:
    """Parse the output format of demuxEM"""
    input:
        rules.demuxEM.output,
    output:
        "dehash.dir/demuxEM.dir/{library_id}.tsv.gz",
    log:
        "dehash.dir/demuxEM.dir/{library_id}.parse.demuxEM.log",
    threads: RES.threads("parseDemuxEM")
    resources:
        **RES.get("parseDemuxEM"),
    shell:
        """
        {PYTHON} {SCRIPTS}/dehash_parse_demuxem.py \
            --zarr={input} \
            --library_id={wildcards.library_id} \
            --outfile={output} \
            &> {log}
        """


rule demuxemAPI:
    """Register the demuxEM results on the API. This is not run by default."""
    input:
        expand(rules.parseDemuxEM.output, library_id=LIBRARIES),
    output:
        "api/dehash/demuxEM/filtered/manifest.yml",
        expand("api/dehash/demuxEM/filtered/{library_id}.tsv.gz", library_id=LIBRARIES),
    localrule: True
    run:
        x = T.api("dehash")
        x.define_dataset(
            analysis_name="demuxEM",
            data_subset="filtered",
            file_set={
                library_id: {
                    "path": path,
                    "description": "Parsed demuxEM results for " + library_id,
                    "format": "tsv",
                }
                for library_id, path in zip(LIBRARIES, input)
            },
            analysis_description="per library tables of demuxEM results",
        )
        x.register_dataset()
