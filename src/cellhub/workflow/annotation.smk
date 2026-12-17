"""
===================
Workflow annotation
===================

Overview
--------

This workflow retrieves the Ensembl and KEGG annotations used for the geneset
analysis. It is run in the cellhub directory.

Some clusters do not allow internet access from the compute nodes, so the two
download steps run on the machine where the workflow is started.


Configuration
-------------

The workflow requires a configured :file:`annotation.yaml` file, see
``cellhub annotation config``. The Ensembl version should match the version that
was used to build the reference transcriptome (e.g. for Cell Ranger).


Outputs
-------

#. api/annotation/ensembl/ensembl.to.entrez.tsv.gz

   A mapping of ensembl_id to gene_name and entrez_id. Used by gsfisher for the
   pathway analysis.

#. api/annotation/ensembl/ensembl.gene_name.map.tsv.gz

   A unique mapping of ensembl_id to gene_name. Missing gene names are replaced
   with ensembl_ids. The gene names have been made unique.

#. api/annotation/kegg/kegg.pathways.rds

   KEGG pathways in rds format for gsfisher.

"""

import cellhub.tasks as T
from cellhub.tasks import RSCRIPTS

ANNOTATION = config["annotation"]
ENSEMBL_HOST = ANNOTATION.get("ensembl_host")


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        "api/annotation/ensembl/manifest.yml",
        "api/annotation/kegg/manifest.yml",
    localrule: True


# --------------------------------- Ensembl --------------------------------- #


rule fetchEnsembl:
    """Fetch the Ensembl annotations from BioMart. Requires internet access."""
    output:
        "annotation.dir/ensembl.to.entrez.tsv.gz",
        "annotation.dir/ensembl.gene_name.map.tsv.gz",
    log:
        "annotation.dir/ensembl.to.entrez.log",
    params:
        ensembl_release=ANNOTATION["ensembl_release"],
        ensembl_host=(
            ""
            if not T.is_set(ENSEMBL_HOST) or ENSEMBL_HOST == "default"
            else f"--ensemblhost={ENSEMBL_HOST}"
        ),
        species=ANNOTATION["species"],
        outdir="annotation.dir",
    localrule: True
    shell:
        """
        Rscript {RSCRIPTS}/annotation_fetch_ensembl.R \
            --ensemblversion={params.ensembl_release} \
            {params.ensembl_host} \
            --species={params.species} \
            --outdir={params.outdir} \
            &> {log}
        """


rule ensemblAPI:
    """Add the Ensembl gene annotation to the API"""
    input:
        rules.fetchEnsembl.output,
    output:
        "api/annotation/ensembl/manifest.yml",
        "api/annotation/ensembl/ensembl.to.entrez.tsv.gz",
        "api/annotation/ensembl/ensembl.gene_name.map.tsv.gz",
    localrule: True
    run:
        x = T.api("annotation")
        x.define_dataset(
            analysis_name="ensembl",
            file_set={
                "anno": {
                    "path": input[0],
                    "description": "mapping of ensembl to entrez ids",
                    "format": "tsv",
                },
                "emap": {
                    "path": input[1],
                    "description": "mapping of ensembl ids to gene_name",
                    "format": "tsv",
                },
            },
            analysis_description="Ensembl gene annotations",
        )
        x.register_dataset()


# ---------------------------------- KEGG ----------------------------------- #


rule fetchKegg:
    """Fetch the KEGG pathway annotations. Requires internet access."""
    output:
        "annotation.dir/kegg.pathways.rds",
    log:
        "annotation.dir/kegg.pathways.log",
    params:
        species=ANNOTATION["species"],
    localrule: True
    shell:
        """
        Rscript {RSCRIPTS}/annotation_fetch_kegg.R \
            --species={params.species} \
            --outfile={output} \
            &> {log}
        """


rule keggAPI:
    """Add the KEGG pathways to the API"""
    input:
        rules.fetchKegg.output,
    output:
        "api/annotation/kegg/manifest.yml",
        "api/annotation/kegg/kegg.pathways.rds",
    localrule: True
    run:
        x = T.api("annotation")
        x.define_dataset(
            analysis_name="kegg",
            file_set={
                "annotations": {
                    "path": input[0],
                    "description": "kegg pathway annotations",
                    "format": "tsv",
                }
            },
            analysis_description="kegg pathway annotations",
        )
        x.register_dataset()
