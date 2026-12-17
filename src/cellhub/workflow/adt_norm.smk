"""
=================
Workflow adt_norm
=================

Overview
--------

This workflow implements three normalization methods for ADT data:

* DSB (https://www.biorxiv.org/content/10.1101/2020.02.24.963603v3)
* Median-based (https://bioconductor.org/books/release/OSCA/integrating-with-protein-abundance.html)
* CLR (https://satijalab.org/seurat/archive/v3.0/multimodal_vignette.html)


Configuration
-------------

The workflow requires a configured :file:`adt_norm.yaml` file, see
``cellhub adt_norm config``.


Inputs
------

This workflow requires the unfiltered and filtered gene expression (GEX) and ADT
count matrices, and a list of high quality barcodes most likely representing single
cells. This means that ideally it is run after high quality cells are selected with
the fetch_cells workflow.

The matrices need to be separated by modality. The location is set with "source" in
the config, and has the layout: ::

  <source>/ADT/{unfiltered,filtered}/<library_id>/mtx/
  <source>/GEX/{unfiltered,filtered}/<library_id>/mtx/

.. note:: The cellranger workflow does not make matrices that are separated by
   modality. These were made by the previous "cellranger_multi" pipeline.


Outputs
-------

An adt_norm.dir folder with one folder per method (adt_dsb.dir, adt_median.dir and
adt_clr.dir), with per-library folders that contain market matrices [features,
qc-barcodes] of the normalized values. These are registered on the API at
``api/adt.norm``.

"""

import os

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import RSCRIPTS

RES = T.job_resources(config)

SOURCE = config.get("source") or "api/cellranger.multi"
MTX = SOURCE + "/{modality}/{subset}/{library_id}/mtx/matrix.mtx.gz"

LIBRARIES = T.find_ids(
    MTX.format(modality="ADT", subset="unfiltered", library_id="*")
)

if not LIBRARIES:
    raise WorkflowError(f"No input files found at {SOURCE}/ADT/unfiltered")

# High quality cell barcodes, and features to remove before the normalization
QC_BARCODE = config.get("qc_barcode")
COMMON = " ".join(
    [
        "--rm_feat=" + (",".join(T.split_list(config.get("rm_feat"))) or "None"),
        "--qc_bar=" + (QC_BARCODE if T.is_set(QC_BARCODE) else "None"),
    ]
)


def dsb_thresholds():
    """The background and cell count/feature thresholds. The thresholds that are
    not set are passed to the scripts as "None"."""
    options = []
    for group, g in [("background", "b"), ("cell", "c")]:
        for measure, m in [("counts", "c"), ("feats", "f")]:
            for limit in ["min", "max"]:
                value = config["dsb"][group][measure][limit]
                options.append(f"--{g}{m}{limit}={value}")
    return " ".join(options)


def mtx_dir(wildcards, input):
    return os.path.dirname(input.mtx)


def filtered_dir(wildcards, input):
    return os.path.dirname(input.filtered)


wildcard_constraints:
    library_id=r"[^/]+",
    modality="adt|gex",
    method="dsb|median|clr",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        expand("api/adt.norm/depth_metrics/{m}/manifest.yml", m=["adt", "gex"]),
        expand(
            "adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_plot.pdf",
            library_id=LIBRARIES,
        ),
        expand(
            "api/adt.norm/{method}_norm/mtx/{library_id}/mtx/manifest.yml",
            method=["dsb", "median", "clr"],
            library_id=LIBRARIES,
        ),
    localrule: True


# --------------------------- Sequencing depth ------------------------------- #


rule depth:
    """Describe the UMI distribution of the background and the cell-containing
    barcodes. This helps to assess the quality of the ADT data and informs the
    definition of the background barcodes."""
    input:
        mtx=lambda wildcards: MTX.format(
            modality=wildcards.modality.upper(),
            subset="unfiltered",
            library_id=wildcards.library_id,
        ),
        filtered=lambda wildcards: MTX.format(
            modality=wildcards.modality.upper(),
            subset="filtered",
            library_id=wildcards.library_id,
        ),
        qc_barcode=[QC_BARCODE] if T.is_set(QC_BARCODE) else [],
    output:
        "adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_{modality}.tsv.gz",
    log:
        "adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_{modality}.log",
    params:
        unfiltered_dir=mtx_dir,
        filtered_dir=filtered_dir,
        # features are only removed from the ADT matrix
        options=lambda wildcards: (
            COMMON
            if wildcards.modality == "adt"
            else " ".join(x for x in COMMON.split(" ") if x.startswith("--qc_bar"))
        ),
    threads: RES.threads("depth")
    resources:
        **RES.get("depth"),
    shell:
        """
        Rscript {RSCRIPTS}/adt_calculate_depth_dist.R \
            --unfiltered_dir={params.unfiltered_dir} \
            --filtered_dir={params.filtered_dir} \
            {params.options} \
            --library_id={wildcards.library_id} \
            --numcores={threads} \
            --log_filename={log} \
            --outfile={output} \
            >> {log} 2>&1
        """


rule depthAPI:
    """Add the UMI depth metrics to the API"""
    input:
        lambda wildcards: expand(
            "adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_{modality}.tsv.gz",
            library_id=LIBRARIES,
            modality=wildcards.modality,
        ),
    output:
        "api/adt.norm/depth_metrics/{modality}/manifest.yml",
    localrule: True
    run:
        x = T.api("adt_norm")
        x.define_dataset(
            analysis_name="depth_metrics",
            data_subset=wildcards.modality,
            file_set={
                library_id: {
                    "path": path,
                    "description": f"all barcodes {wildcards.modality} umi depth"
                    f" table for library {library_id}",
                    "format": "tsv",
                }
                for library_id, path in zip(LIBRARIES, input)
            },
            analysis_description="per library tables of cell"
            f" {wildcards.modality.upper()} depth",
        )
        x.register_dataset()


rule adt_plot_norm:
    """Create a visual report on the cell vs background split. If thresholds are
    given for the GEX and ADT UMI these are included."""
    input:
        mtx=lambda wildcards: MTX.format(
            modality="ADT", subset="unfiltered", library_id=wildcards.library_id
        ),
        gex="adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_gex.tsv.gz",
        adt="adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_adt.tsv.gz",
    output:
        "adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_plot.pdf",
    log:
        "adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_plot.log",
    params:
        unfiltered_dir=mtx_dir,
        options=COMMON,
        thresholds=dsb_thresholds(),
    threads: RES.threads("adt_plot_norm")
    resources:
        **RES.get("adt_plot_norm"),
    shell:
        """
        Rscript {RSCRIPTS}/adt_plot_norm.R \
            --unfiltered_dir={params.unfiltered_dir} \
            --library_id={wildcards.library_id} \
            --gex_depth={input.gex} \
            --adt_depth={input.adt} \
            {params.options} \
            {params.thresholds} \
            --numcores={threads} \
            --log_filename={log} \
            --outfile={output} \
            >> {log} 2>&1
        """


# ------------------------------- Normalization ------------------------------ #


rule dsb_norm:
    """DSB normalization: reads the unfiltered ADT count matrix"""
    input:
        mtx=lambda wildcards: MTX.format(
            modality="ADT", subset="unfiltered", library_id=wildcards.library_id
        ),
        filtered=lambda wildcards: MTX.format(
            modality="ADT", subset="filtered", library_id=wildcards.library_id
        ),
        gex="adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_gex.tsv.gz",
        adt="adt_norm.dir/adt_dsb.dir/{library_id}/{library_id}_adt.tsv.gz",
    output:
        expand(
            "adt_norm.dir/adt_dsb.dir/{{library_id}}/mtx/{file}", file=T.MTX_FILES
        ),
    log:
        "adt_norm.dir/adt_dsb.dir/{library_id}/mtx/{library_id}.log",
    params:
        unfiltered_dir=mtx_dir,
        filtered_dir=filtered_dir,
        outfile="adt_norm.dir/adt_dsb.dir/{library_id}/mtx/matrix.mtx",
        options=COMMON,
        thresholds=dsb_thresholds(),
    threads: RES.threads("dsb_norm")
    resources:
        **RES.get("dsb_norm"),
    shell:
        """
        Rscript {RSCRIPTS}/adt_normalize.R \
            --unfiltered_dir={params.unfiltered_dir} \
            --filtered_dir={params.filtered_dir} \
            --library_id={wildcards.library_id} \
            --gex_depth={input.gex} \
            --adt_depth={input.adt} \
            {params.options} \
            {params.thresholds} \
            --numcores={threads} \
            --log_filename={log} \
            --outfile={params.outfile} \
            >> {log} 2>&1
        """


rule median_clr_norm:
    """Median-based or CLR normalization: reads the filtered ADT count matrix"""
    input:
        mtx=lambda wildcards: MTX.format(
            modality="ADT", subset="filtered", library_id=wildcards.library_id
        ),
        qc_barcode=[QC_BARCODE] if T.is_set(QC_BARCODE) else [],
    output:
        expand(
            "adt_norm.dir/adt_{{method}}.dir/{{library_id}}/mtx/{file}",
            file=T.MTX_FILES,
        ),
    log:
        "adt_norm.dir/adt_{method}.dir/{library_id}/mtx/{library_id}.log",
    wildcard_constraints:
        method="median|clr",
    params:
        filtered_dir=mtx_dir,
        outfile="adt_norm.dir/adt_{method}.dir/{library_id}/mtx/matrix.mtx",
        options=COMMON,
    threads: RES.threads("median_clr_norm")
    resources:
        **RES.get("median_clr_norm"),
    shell:
        """
        Rscript {RSCRIPTS}/adt_get_{wildcards.method}_normalization.R \
            --adt={params.filtered_dir} \
            --nfeat=all \
            {params.options} \
            --numcores={threads} \
            --log_filename={log} \
            --outfile={params.outfile} \
            >> {log} 2>&1
        """


rule normAPI:
    """Register the normalized mtx files on the API"""
    input:
        expand(
            "adt_norm.dir/adt_{{method}}.dir/{{library_id}}/mtx/{file}",
            file=T.MTX_FILES,
        ),
    output:
        "api/adt.norm/{method}_norm/mtx/{library_id}/mtx/manifest.yml",
        expand(
            "api/adt.norm/{{method}}_norm/mtx/{{library_id}}/mtx/{file}",
            file=T.MTX_FILES,
        ),
    localrule: True
    run:
        T.register_mtx(
            "adt_norm",
            wildcards.library_id,
            os.path.dirname(input[0]),
            analysis_name=f"{wildcards.method}_norm",
            data_subset="mtx",
            description=f"ADT {wildcards.method} normalized mtx matrices.",
        )
