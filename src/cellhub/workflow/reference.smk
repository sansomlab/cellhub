"""
==================
Workflow reference
==================

Overview
--------

This workflow builds custom references for cellranger:

* for 10x GEX data, using cellranger mkref
* for V(D)J analysis, using cellranger mkvdjref


Configuration
-------------

The workflow requires a configured :file:`reference.yaml` file, see
``cellhub reference config``.


Inputs
------

For the 10x GEX reference:

* the reference genome sequence (FASTA file)
* the gene annotations (GTF file)

For the V(D)J reference:

* a FASTA file suitable for use by mkvdjref, as made by the cellranger fetch-imgt
  script


Dependencies
------------

* cellranger. For the V(D)J reference, source the environment of cellranger before
  the workflow is started: ``source path/to/cellranger-x.y.z/sourceme.bash``


Outputs
-------

* ``gex.ref.dir/<genome_name>``: the GEX reference
* ``vdj.ref.dir/<genome_name>``: the V(D)J reference

"""

import os

import cellhub.tasks as T

RES = T.job_resources(config)

GEX = config["gex"]
VDJ = config["vdj"]

# The outputs of mkref and mkvdjref are represented by sentinel files because
# cellranger does not accept an output folder that exists already.
GEX_SENTINEL = f"gex.ref.dir/{GEX['genome_name']}.mkref.sentinel"
VDJ_SENTINEL = f"vdj.ref.dir/{VDJ['genome_name']}.mkvdjref.sentinel"


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        GEX_SENTINEL if GEX["build"] else [],
        VDJ_SENTINEL if VDJ["build"] else [],
    localrule: True


# ------------------------------ GEX reference ------------------------------ #


rule gex_make_gtf:
    """Filter the gtf file"""
    input:
        GEX["gtf_file"] or [],
    output:
        "gex.ref.dir/filtered.gtf",
    log:
        "gex.ref.dir/mkgtf.log",
    params:
        options=GEX.get("biotype_options") or "",
    threads: RES.threads("reference")
    resources:
        **RES.get("reference"),
    shell:
        """
        cellranger mkgtf {input} {output} {params.options} &> {log}
        """


rule gex_make_ref:
    """Make the GEX reference"""
    input:
        gtf=rules.gex_make_gtf.output,
        fasta=GEX["fasta_file"] or [],
    output:
        touch(GEX_SENTINEL),
    log:
        "gex.ref.dir/mkref.log",
    params:
        genome=GEX["genome_name"],
        fasta=lambda wildcards, input: os.path.abspath(input.fasta),
    threads: RES.threads("reference")
    resources:
        **RES.get("reference"),
    shell:
        """
        cd gex.ref.dir
        cellranger mkref \
            --genome={params.genome} \
            --fasta={params.fasta} \
            --genes=filtered.gtf \
            --nthreads={threads} \
            --memgb=$(( {resources.mem_mb} / 1024 )) \
            &> mkref.log
        """


# ------------------------------ VDJ reference ------------------------------ #


rule vdj_make_ref:
    """Make the V(D)J reference"""
    input:
        VDJ["fasta_file"] or [],
    output:
        touch(VDJ_SENTINEL),
    log:
        "vdj.ref.dir/mkvdjref.log",
    params:
        genome=VDJ["genome_name"],
        fasta=lambda wildcards, input: os.path.abspath(input[0]),
    threads: RES.threads("reference")
    resources:
        **RES.get("reference"),
    shell:
        """
        cd vdj.ref.dir
        cellranger mkvdjref \
            --genome={params.genome} \
            --seqs={params.fasta} \
            &> mkvdjref.log
        """
