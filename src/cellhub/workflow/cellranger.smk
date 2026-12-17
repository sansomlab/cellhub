"""
===================
Workflow cellranger
===================

Overview
--------

This workflow performs the alignment and quantitation of 10x GEX, CITE-seq and
VDJ sequencing data.


Configuration
-------------

The workflow requires a configured :file:`cellranger.yaml` file, see
``cellhub cellranger config``.


Inputs
------

In addition to the config, the workflow requires two inputs:

#. a "samples.tsv" file describing the samples
#. a "libraries.tsv" table containing the sample prefixes, feature type and fastq paths.

(i) samples.tsv
^^^^^^^^^^^^^^^

A table describing the samples and libraries to be analysed. 

It must have the following columns:

* "sample_id" a unique identifier for the biological sample being analysed
* "library_id" is a unique identifier for the sequencing libraries generated from a single channel on a single 10x chip. Use the same "library ID" for Gene Expression, Antibody Capture, VDJ-T and VDJ-B libraries that are generated from the same channel.

Additional arbitrary columns describing the sample metadata should be included
to aid the downstream analysis, for example

* "condition"
* "replicate"
* "timepoint"
* "genotype"
* "age"
* "sex"

For HTO hashing experiments include a column containing details of the hash tag, e.g.

* "hto_id"


(ii) libraries.tsv
^^^^^^^^^^^^^^^^^^

A table that links individual sequencing libraries, library types and
FASTQ file locations.

It must have the following columns:

* "library_id": Must match the library_ids provided in the "samples.tsv" file, for details see above.
* "feature_type": One of "Gene Expression", "Antibody Capture", "VDJ-T" or "VDJ-B". Case sensitive.
* "fastq_path": the location of the folder containing the fastq files
* "sample": this will be passed to the "--sample" parameter of the cellranger pipelines (see: https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/using/fastq-input). It is only used to match the relevant FASTQ files: it does not have to match the "sample_id" provided in the "samples.tsv" table, and is not used in downstream analysis.
* "chemistry": The 10x reaction chemistry, the options are: 

  * 'auto' for autodetection, 
  * 'threeprime' for Single Cell 3', 
  * 'fiveprime' for  Single Cell 5', 
  * 'SC3Pv1',
  * 'SC3Pv2',
  * 'SC3Pv3', 
  * 'SC5P-PE',
  * 'SC5P-R2' for Single Cell 5', paired-end/R2-only,
  * 'SC-FB' for Single Cell Antibody-only 3' v2 or 5'.
  
  * "expect_cells": An integer specifying the expected number of cells

It is recommended to include the following columns

* "chip": a unique ID for the 10x Chip
* "channel_id": an integer denoting the channel on the chip
* "date": the date the 10x run was performed


Note: Use of the cellranger "--lanes" parameter is not supported. This means that data from all the lanes present in the given location for the given "sample" prefix will be run. This applies for both Gene Expression and VDJ analysis. If you need to analyse data from a single lane, link the data from that lane into a different location. 

Note: To combine sequencing data from different flow cells, add additional rows to the table. Rows with identical "library_id" and "feature_type" are automatically combined by the workflow. If you are doing this for VDJ data, the data from the different flows cells must be in different folders as explained in the note below.

Note: For V(D)J analysis, if you need to combine FASTQ files that have a different "sample" prefix (i.e. from different flow cells) the FASTQ files with different "sample" prefixes must be presented in separate folders. This is because despite the docs indicating otherwise (https://support.10xgenomics.com/single-cell-vdj/software/pipelines/latest/using/vdj), "cellranger vdj" does not support this:
  --sample prefix1,prefix2 --fastqs all_data/,all_data/
but it does support:
  --sample prefix1,prefix2 --fastqs flow_cell_1/,flow_cell_2/.


Dependencies
------------

* cellranger: https://support.10xgenomics.com/single-cell-gene-expression/


Workflow logic
--------------

The workflow is designed to:

* map libraries in parallel to speed up analysis
* submit standalone cellranger jobs rather than to use the cellranger cluster 
  mode which can cause problems on HPC clusters that are difficult to debug
* map ADT data with GEX data: so that the ADT analysis takes advantage of GEX cell calls
* map VDJ-T and VDJ-B libraries using the "cellranger vjd" command.

Note: 10x recommends use of "cellranger multi" for mapping libraries from samples with GEX 
and VDJ. This is so that barcodes present in the VDJ results but not the GEX cell calls
can be removed from the VDJ results. Here for simplicity and to maximise parallelisation we use 
"cellranger vdj": it is trivial to remove VDJ barcodes without a GEX overlap downstream.


Outputs
-------

The output of cellranger, which is registered on the API at ``api/cellranger``.

The counts are made available to the downstream workflows, at ``api/counts``, with
``cellhub cellranger useCounts``.

"""

import os

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
import cellhub.tasks.samples as samples

RES = T.job_resources(config)

S = samples.samples(
    sample_tsv=config["sample_table"], library_tsv=config["library_table"]
)

CELLRANGER = config["cellranger"]

COUNT_LIBRARIES = sorted(S.feature_barcode_libraries())

# The V(D)J analysis is the same for the TCR (t) and BCR (b) libraries.
VDJ_LIBRARIES = {
    "t": sorted(S.vdj_t_libraries()),
    "b": sorted(S.vdj_b_libraries()),
}
VDJ_FEATURE_TYPE = {"t": "VDJ-T", "b": "VDJ-B"}
VDJ_CHAIN = {"t": "TR", "b": "IG"}
VDJ_SUBSETS = {"unfiltered": "all", "filtered": "filtered"}


def option(name, value):
    """Format an optional argument, which is omitted when it is not set"""
    return f"--{name}={value}" if T.is_set(value) else ""


def require(section, key):
    """Return a config value that is needed for the libraries present"""
    value = config[section].get(key)
    if not T.is_set(value):
        raise WorkflowError(f"'{section}: {key}' must be set in cellranger.yaml")
    return value


def count_references(library_id):
    """The references needed for the feature types of a library"""
    options = []
    feature_types = S.lib_types(library_id)
    if "Gene Expression" in feature_types:
        options.append(option("transcriptome", require("gex", "reference")))
    if feature_types & {"Antibody Capture", "CRISPR Guide Capture", "Custom"}:
        options.append(option("feature-ref", require("feature", "reference")))
    return " ".join(options)


wildcard_constraints:
    library_id=r"[^/]+",
    cell="t|b",
    subset="filtered|unfiltered",


# -------------------------------- Targets ---------------------------------- #


rule full:
    input:
        expand(
            "api/cellranger/counts/{subset}/{library_id}/{data_format}/manifest.yml",
            subset=["filtered", "unfiltered"],
            library_id=COUNT_LIBRARIES,
            data_format=["mtx", "h5"],
        ),
        [
            f"api/cellranger/vdj_{cell}/{subset}/{library_id}/manifest.yml"
            for cell, library_ids in VDJ_LIBRARIES.items()
            for subset in VDJ_SUBSETS
            for library_id in library_ids
        ],
        [
            f"api/cellranger/vdj_{cell}_merged/{subset}/manifest.yml"
            for cell, library_ids in VDJ_LIBRARIES.items()
            for subset in VDJ_SUBSETS
            if library_ids
        ],
    localrule: True


rule useCounts:
    """Set the cellranger counts as the source for the downstream analysis.
    This is not run by default. There is no output, so that it runs whenever it is
    requested."""
    input:
        expand(
            "api/cellranger/counts/{subset}/{library_id}/{data_format}/manifest.yml",
            subset=["filtered", "unfiltered"],
            library_id=COUNT_LIBRARIES,
            data_format=["mtx", "h5"],
        ),
    localrule: True
    run:
        T.use_counts("cellranger")


# ----------------------------- Count analysis ------------------------------- #

# In this section the workflow processes the gene expression (GEX) and antibody
# capture, i.e. antibody derived tag (ADT), information.


rule librariesCSV:
    """Write the libraries csv for cellranger count.

    The content is given as a parameter, rather than having the table as an
    input, so that adding libraries to the table does not cause the existing
    libraries to be mapped again."""
    output:
        "cellranger.count.dir/{library_id}.csv",
    params:
        csv=lambda wildcards: S.libraries_csv(wildcards.library_id),
    localrule: True
    run:
        with open(output[0], "w") as csv:
            csv.write(params.csv)


# The outputs of cellranger are represented by a sentinel file. They can not be
# listed as outputs because Snakemake makes the folders of the outputs before it
# starts the job, and cellranger does not accept an existing folder that it did
# not make itself.


rule count:
    """Run cellranger count"""
    input:
        "cellranger.count.dir/{library_id}.csv",
    output:
        touch("cellranger.count.dir/{library_id}.sentinel"),
    log:
        "cellranger.count.dir/{library_id}.log",
    params:
        references=lambda wildcards: count_references(wildcards.library_id),
        expect_cells=lambda wildcards: S.library_parameters[wildcards.library_id][
            "expect_cells"
        ],
        chemistry=lambda wildcards: S.library_parameters[wildcards.library_id][
            "chemistry"
        ],
        options=" ".join(
            [
                "--nosecondary" if CELLRANGER.get("nosecondary") else "",
                "--include-introns="
                + str(bool(config["gex"].get("include-introns", True))).lower(),
                option("r1-length", config["count"].get("r1-length")),
                option("r2-length", config["count"].get("r2-length")),
            ]
        ),
        no_bam=str(bool(CELLRANGER.get("no-bam"))).lower(),
    threads: RES.threads("cellranger")
    resources:
        **RES.get("cellranger"),
    shell:
        """
        # The option for the bam file was changed, and made mandatory, in version 8
        version=$(cellranger --version | grep -oE '[0-9]+' | head -n 1)
        bam=""
        if [ "$version" -ge 8 ]; then
            if [ {params.no_bam} = true ]; then
                bam="--create-bam=false"
            else
                bam="--create-bam=true"
            fi
        elif [ {params.no_bam} = true ]; then
            bam="--no-bam"
        fi

        cd cellranger.count.dir
        cellranger count \
            --id={wildcards.library_id} \
            {params.references} \
            --libraries=../{input} \
            --nopreflight \
            --disable-ui \
            --expect-cells={params.expect_cells} \
            --chemistry={params.chemistry} \
            $bam \
            --localcores={threads} \
            --localmem=$(( {resources.mem_mb} / 1024 )) \
            {params.options} \
            &> ../{log}
        """


rule mtxAPI:
    """Register the count market matrix (mtx) files on the API"""
    input:
        "cellranger.count.dir/{library_id}.sentinel",
    output:
        "api/cellranger/counts/{subset}/{library_id}/mtx/manifest.yml",
        expand(
            "api/cellranger/counts/{{subset}}/{{library_id}}/mtx/{file}",
            file=T.MTX_FILES,
        ),
    localrule: True
    run:
        folder = {
            "unfiltered": "raw_feature_bc_matrix",
            "filtered": "filtered_feature_bc_matrix",
        }[wildcards.subset]
        T.register_mtx(
            "cellranger",
            wildcards.library_id,
            os.path.join(
                "cellranger.count.dir", wildcards.library_id, "outs", folder
            ),
            data_subset=wildcards.subset,
            description="Cellranger count GEX output",
        )


rule h5API:
    """Register the count h5 files on the API"""
    input:
        "cellranger.count.dir/{library_id}.sentinel",
    output:
        "api/cellranger/counts/{subset}/{library_id}/h5/manifest.yml",
        "api/cellranger/counts/{subset}/{library_id}/h5/data.h5",
    localrule: True
    run:
        filename = {
            "unfiltered": "raw_feature_bc_matrix.h5",
            "filtered": "filtered_feature_bc_matrix.h5",
        }[wildcards.subset]
        T.register_file(
            "cellranger",
            wildcards.library_id,
            "h5",
            os.path.join(
                "cellranger.count.dir", wildcards.library_id, "outs", filename
            ),
            file_format="h5",
            link_name="data.h5",
            data_subset=wildcards.subset,
            data_format="h5",
            file_description="10X h5 count file",
            description="Cellranger h5 file",
        )


# ------------------------------ V(D)J analysis ------------------------------ #


rule vdj:
    """Run cellranger vdj for the TCR or BCR libraries"""
    output:
        touch("cellranger.vdj.{cell}.dir/{library_id}.sentinel"),
    log:
        "cellranger.vdj.{cell}.dir/{library_id}.log",
    params:
        chain=lambda wildcards: VDJ_CHAIN[wildcards.cell],
        reference=lambda wildcards: require(f"vdj_{wildcards.cell}", "reference"),
        fastqs=lambda wildcards: S.get_samples_and_fastqs(
            wildcards.library_id, VDJ_FEATURE_TYPE[wildcards.cell]
        ),
        options=lambda wildcards: " ".join(
            option(key, config[f"vdj_{wildcards.cell}"].get(key))
            for key in ["inner-enrichment-primers", "r1-length", "r2-length"]
        ),
    threads: RES.threads("cellranger")
    resources:
        **RES.get("cellranger"),
    shell:
        """
        cd cellranger.vdj.{wildcards.cell}.dir
        cellranger vdj \
            --chain={params.chain} \
            --id={wildcards.library_id} \
            --fastqs={params.fastqs[fastq_path]} \
            --sample={params.fastqs[sample]} \
            --reference={params.reference} \
            --nopreflight \
            --disable-ui \
            --localcores={threads} \
            --localmem=$(( {resources.mem_mb} / 1024 )) \
            {params.options} \
            &> ../{log}
        """


rule vdjAPI:
    """Register the contig annotations of a library on the API"""
    input:
        "cellranger.vdj.{cell}.dir/{library_id}.sentinel",
    output:
        "api/cellranger/vdj_{cell}/unfiltered/{library_id}/manifest.yml",
        "api/cellranger/vdj_{cell}/unfiltered/{library_id}/all_contig_annotations.csv",
        "api/cellranger/vdj_{cell}/filtered/{library_id}/manifest.yml",
        "api/cellranger/vdj_{cell}/filtered/{library_id}/filtered_contig_annotations.csv",
    localrule: True
    run:
        for subset, prefix in VDJ_SUBSETS.items():
            filename = f"{prefix}_contig_annotations.csv"
            T.register_file(
                "cellranger",
                wildcards.library_id,
                "contig_annotations",
                os.path.join(
                    f"cellranger.vdj.{wildcards.cell}.dir",
                    wildcards.library_id,
                    "outs",
                    filename,
                ),
                file_format="csv",
                analysis_name=f"vdj_{wildcards.cell}",
                data_subset=subset,
                file_description="per-cell contig annotations",
            )


rule mergeVDJ:
    """Merge the contig annotations of all the libraries"""
    input:
        lambda wildcards: expand(
            "cellranger.vdj.{cell}.dir/{library_id}.sentinel",
            cell=wildcards.cell,
            library_id=VDJ_LIBRARIES[wildcards.cell],
        ),
    output:
        "cellranger.vdj.{cell}.dir/out.dir/filtered_contig_annotations.tsv.gz",
        "cellranger.vdj.{cell}.dir/out.dir/all_contig_annotations.tsv.gz",
    threads: RES.threads("mergeVDJ")
    resources:
        **RES.get("mergeVDJ"),
    run:
        library_ids = VDJ_LIBRARIES[wildcards.cell]
        for outfile in output:
            filename = os.path.basename(outfile).replace(".tsv.gz", ".csv")
            T.concatenate_tables(
                [
                    os.path.join(
                        f"cellranger.vdj.{wildcards.cell}.dir", x, "outs", filename
                    )
                    for x in library_ids
                ],
                library_ids,
                outfile,
                sep=",",
            )


rule mergedVdjAPI:
    """Register the merged contig annotations on the API"""
    input:
        rules.mergeVDJ.output,
    output:
        "api/cellranger/vdj_{cell}_merged/unfiltered/manifest.yml",
        "api/cellranger/vdj_{cell}_merged/unfiltered/all_contig_annotations.tsv.gz",
        "api/cellranger/vdj_{cell}_merged/filtered/manifest.yml",
        "api/cellranger/vdj_{cell}_merged/filtered/filtered_contig_annotations.tsv.gz",
    localrule: True
    run:
        for subset, prefix in VDJ_SUBSETS.items():
            filename = f"{prefix}_contig_annotations.tsv.gz"
            T.register_file(
                "cellranger",
                None,
                "contig_annotations",
                f"cellranger.vdj.{wildcards.cell}.dir/out.dir/{filename}",
                file_format="tsv",
                analysis_name=f"vdj_{wildcards.cell}_merged",
                data_subset=subset,
                file_description="per-cell contig annotations",
            )
