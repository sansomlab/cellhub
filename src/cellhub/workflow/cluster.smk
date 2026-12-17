"""
================
Workflow cluster
================

Overview
--------

This workflow performs clustering of integrated single cell datasets. Starting from an anndata
object with integrated coordinates (e.g. from Harmony or scVI) the workflow:

* Computes the neighbour graph using the HNSW algorithm
* Performs UMAP computation and Leiden clustering (with ScanPy)
* Visualises QC statistics on the UMAPs and by cluster
* Visualises singleR results
* Finds cluster marker genes (using the ScanPy 'rank_genes_groups' function)
* Performs pathway analysis of the cluster phenotypes (with gsfisher)
* Prepares marker gene and summary reports
* Export an anndata for viewing with cellxgene

For plotting of data in R, the workflow saves the input anndata in loom format and
reads data in R with the loomR library.


Configuration
-------------

It is recommended to perform the clustering in a new directory.

The workflow requires a configured :file:`cluster.yaml` file, see
``cellhub cluster config``.


Inputs
------

The workflow starts from an anndata object with the following structure.

* anndata.var.index -> gene names - these will be displayed in the plots
* anndata.var.gene_ids -> ensembl gene ids, optional but required for pathway analysis
* anndata.X -> scaled data (a dense matrix)
* anndata.layers["counts"] -> raw counts (a sparse matrix)
* anndata.layers["log1p"] -> total count normalised, 1og1p transformed data (a sparse matrix)
* anndata.obs -> metadata (typically passed through from original cellhub object)
* anndata.obsm["X_rdim_name"] -> containing the integrated coordinates (where "rdim_name" matches 
  the "source: rdim_name" parameter).



It is strongly recommended to retain the information for all of the genes in all of the matrices 
(i.e. do not subset to HVGs!). This is important for marker gene discovery and pathway analysis.


Outputs
-------

The workflow produces the following outputs:

1. Summary report

- Containing the overview UMAP plots, visualisation of QC and SingleR information 
- The result of the per-cluster pathway analysis

2. Marker report

- Containing heatmaps, violin plots, expression dotplots, MA and volcano plots for 
  each cluster.

3. xlsx spreadsheets for the marker gene and pathway results

4. Anndata objects ready to be viewed with cellxgene

All of the results for a number of components are found in
``out.<n_components>.comp.dir``, and those for a clustering resolution in the
``cluster.<resolution>.dir`` sub-folder. The reports and spreadsheets are linked to
``reports.dir``.


Targets
-------

In addition to "full" the following targets can be run: "markers", "genesets",
"plots" and "report".

"""

import os
import shlex
import textwrap

import pandas as pd

from snakemake.exceptions import WorkflowError

import cellhub.tasks as T
from cellhub.tasks import PYTHON, RSCRIPTS, SCRIPTS
from cellhub.tasks.report import template

# The rules share the "low", "standard" and "high" memory settings of the config.
# Settings given for the name of a rule take precedence.
RES = T.job_resources(config)

CONFIG = "cluster.yaml"

SOURCE = config["source"]
ANNDATA = SOURCE["anndata"]
RDIM_NAME = SOURCE["rdim_name"]
SPECIES = SOURCE["species"]
API = os.path.join(SOURCE["cellhub"], "api")

RUN = {key: bool(value) for key, value in config["run"].items()}
PLOT = config["plot"]
PDF = str(bool(PLOT["pdf"]))
MARKERS = config["markers"]
GENESETS = config["genesets"]


# ------------------------------ Run specifications -------------------------- #

COMPONENTS = T.split_list(config["runspecs"]["n_components"])
RESOLUTIONS = T.split_list(config["runspecs"]["cluster_resolutions"])
CLUSTREE = len(RESOLUTIONS) > 1

PREDEFINED = config["runspecs"].get("predefined_clusters")
if T.is_set(PREDEFINED):
    RESOLUTIONS = RESOLUTIONS + ["predefined"]

if not COMPONENTS or not RESOLUTIONS:
    raise WorkflowError(
        "'n_components', and either 'cluster_resolutions' or"
        " 'predefined_clusters', must be set under 'runspecs' in " + CONFIG
    )

MINDISTS = T.split_list(config["umap"]["mindists"])
MINDIST = str(config["umap"]["mindist"])

if MINDIST not in MINDISTS:
    raise WorkflowError(
        f"umap: the selected mindist ({MINDIST}) is not one of the mindists"
        f" ({', '.join(MINDISTS)})"
    )

# Conserved markers are found within each level of a factor
CONSERVED = bool(MARKERS.get("conserved"))
CONSERVED_FACTOR = MARKERS.get("conserved_factor")
CONSERVED_OPTIONS = " ".join(
    ["--conserved" if CONSERVED else "", f"--conserved_factor={CONSERVED_FACTOR}"]
)
LEVELS_FILE = f"metadata.dir/{CONSERVED_FACTOR}.levels"
SUBSET_OPTION = f"--subset_factor={CONSERVED_FACTOR}" if CONSERVED else ""

HEATMAP_MATRIX = SOURCE["heatmap_matrix"]
if HEATMAP_MATRIX not in ("X", "log1p"):
    raise WorkflowError('source: heatmap_matrix must be "X" or "log1p"')

SINGLER_REFERENCES = []
if RUN["singleR"]:
    SINGLER_REFERENCES = [
        x
        for x in T.find_ids(os.path.join(API, "singleR", "*", "labels.tsv.gz"))
        if x != "summary"
    ]
    if not SINGLER_REFERENCES:
        raise WorkflowError(
            "run: singleR is True but no singleR results were found at "
            + os.path.join(API, "singleR")
        )

GMTS = {
    name: path
    for section in ["gmt_celltype_files", "gmt_pathway_files"]
    for name, path in (config.get(section) or {}).items()
}

SUMMARIES = config["summaries"]
for _key, _summary in SUMMARIES.items():
    if "_" in _summary["title"]:
        raise WorkflowError(
            "Underscores are not allowed in the plot titles (due to issues with"
            f" latex): {_key}"
        )


# ----------------------------------- Paths ---------------------------------- #

COMP_DIR = "out.{components}.comp.dir"
CLUSTER_DIR = COMP_DIR + "/cluster.{resolution}.dir"

CLUSTER_IDS = CLUSTER_DIR + "/cluster_ids.tsv.gz"
MARKER_TABLE = CLUSTER_DIR + "/markers.dir/markers.summary.table.tsv.gz"
UMAP = COMP_DIR + f"/umap.dir/umap.{MINDIST}.tsv.gz"
METADATA = "metadata.dir/metadata.tsv.gz"


def all_runs(*paths):
    """Expand the paths for all of the combinations of the run specifications"""
    return expand(
        [x for path in paths for x in path],
        components=COMPONENTS,
        resolution=RESOLUTIONS,
    )


def if_run(task, *paths):
    """The paths if the optional task is to be run, otherwise an empty list"""
    return list(paths) if RUN[task] else []


# ------------------ Values that are only known at run time ------------------ #


def get_clusters(wildcards):
    """The list of clusters. Cells from clusters that are too small are assigned
    to cluster "911", which is not analysed."""
    table = checkpoints.cluster.get(
        components=wildcards.components, resolution=wildcards.resolution
    ).output.table
    with open(table) as handle:
        clusters = [x.strip() for x in handle if x.strip()]
    return sorted((x for x in clusters if x != "911"), key=int)


def get_levels(wildcards):
    """The levels of the conserved factor"""
    if not CONSERVED:
        return ["all"]
    checkpoints.metadata.get()
    with open(LEVELS_FILE) as handle:
        return [x.strip() for x in handle if x.strip()]


def get_clusters_with_markers(wildcards):
    """Not all of the clusters may have markers"""
    table = checkpoints.summariseMarkers.get(
        components=wildcards.components, resolution=wildcards.resolution
    ).output.table
    clusters = pd.read_csv(table, sep="\t", usecols=["cluster"])["cluster"].unique()
    return [str(x) for x in clusters if str(x) != "911"]


def get_clusters_with_universe(wildcards):
    """The gene universe is only made for clusters with expressed genes"""
    table = checkpoints.summariseMarkers.get(
        components=wildcards.components, resolution=wildcards.resolution
    ).output.table
    return [
        x
        for x in get_clusters(wildcards)
        if os.path.exists(os.path.join(os.path.dirname(table), x + ".universe.tsv.gz"))
    ]


def per_cluster(path, get_ids):
    """Input function: the path for each of the clusters"""
    return lambda wildcards: expand(
        path,
        components=wildcards.components,
        resolution=wildcards.resolution,
        cluster=get_ids(wildcards),
    )


wildcard_constraints:
    components=r"\d+",
    resolution=r"[^/]+",
    cluster=r"\d+",
    level=r"[^/]+",
    mindist=r"[\d.]+",
    reference=r"[^/]+",
    summary=r"[^/]+",
    layer="X|log1p",


# --------------------------------- Targets --------------------------------- #

MARKER_OUTPUTS = [
    MARKER_TABLE,
    CLUSTER_DIR + "/marker.de.plots.dir/characterise.degenes.tex",
    CLUSTER_DIR + "/marker.plots.dir/marker.plots.sentinel",
    *if_run(
        "top_marker_heatmap", CLUSTER_DIR + "/markers.dir/markers.summary.heatmap.png"
    ),
    *if_run(
        "characterise_markers",
        CLUSTER_DIR + "/de.plots.dir/characteriseClusterMarkers.tex",
    ),
]

GENESET_OUTPUTS = if_run(
    "genesets",
    CLUSTER_DIR + "/genesets.dir/cluster.genesets.xlsx",
    CLUSTER_DIR + "/genesets.dir/cluster.genesets.figure.tex",
    CLUSTER_DIR + "/genesets.dir/cluster.genesets.table.tex",
)

PLOT_OUTPUTS = [
    COMP_DIR + "/rdims.visualisation.dir/plot.rdims.factor.tex",
    CLUSTER_DIR + "/rdims.visualisation.dir/plot.rdims.factor.tex",
    CLUSTER_DIR + "/group.numbers.dir/number.plots.tex",
    *([COMP_DIR + "/clustree.png"] if CLUSTREE else []),
    *if_run("compare_clusters", CLUSTER_DIR + "/cluster.dendrogram.png"),
    *if_run("paga", CLUSTER_DIR + "/paga.dir/paga.png"),
    *if_run("singleR", COMP_DIR + "/singleR.dir/summary.tex"),
]

REPORT_DIR = "reports.dir/{components}.comps.{resolution}.res"

REPORT_OUTPUTS = [
    REPORT_DIR + "/summaryReport.pdf",
    REPORT_DIR + "/clusterMarkerReport.pdf",
    REPORT_DIR + "/markers.summary.table.xlsx",
    *if_run("genesets", REPORT_DIR + "/cluster.genesets.xlsx"),
]


rule full:
    input:
        all_runs(MARKER_OUTPUTS, GENESET_OUTPUTS, PLOT_OUTPUTS, REPORT_OUTPUTS),
        expand(COMP_DIR + "/cellxgene.h5ad", components=COMPONENTS),
    localrule: True


rule markers:
    """Run the marker gene analysis and plots"""
    input:
        all_runs(MARKER_OUTPUTS),
    localrule: True


rule genesets:
    """Run the geneset analysis"""
    input:
        all_runs(GENESET_OUTPUTS),
    localrule: True


rule plots:
    """Run all of the plotting functions"""
    input:
        all_runs(PLOT_OUTPUTS, MARKER_OUTPUTS),
    localrule: True


rule report:
    """Build the reports"""
    input:
        all_runs(REPORT_OUTPUTS),
    localrule: True


# ----------------------------------- Setup ---------------------------------- #


rule taskSummary:
    """Make a summary of the optional tasks that will be run"""
    output:
        "task.summary.table.tex",
    params:
        run=RUN,
    localrule: True
    run:
        table = pd.DataFrame(
            {"task": list(params.run), "run": [str(x) for x in params.run.values()]}
        )
        # Written directly as pandas needs jinja2 to write latex.
        with open(output[0], "w") as tex:
            tex.write("\\begin{tabular}{ll}\n\\toprule\ntask & run \\\\\n\\midrule\n")
            for row in table.itertuples():
                task = row.task.replace("_", "\\_")
                tex.write(f"{task} & {row.run} \\\\\n")
            tex.write("\\bottomrule\n\\end{tabular}\n")


rule preflight:
    """Sanity checks of the input"""
    input:
        ANNDATA,
    output:
        touch("preflight.sentinel"),
    log:
        "preflight.log",
    params:
        rdim_name=RDIM_NAME,
        max_rdims=max(int(x) for x in COMPONENTS),
        conserved=CONSERVED_OPTIONS,
        gene_ids="--gene_ids" if RUN["genesets"] else "",
    threads: RES.threads("standard", "preflight")
    resources:
        **RES.get("standard", "preflight"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_preflight.py \
            --anndata={input} \
            --reduced_dims_name={params.rdim_name} \
            --max_reduced_dims={params.max_rdims} \
            {params.conserved} \
            {params.gene_ids} \
            &> {log}
        """


checkpoint metadata:
    """Export the metadata (obs) from the source anndata for use in the plots"""
    input:
        anndata=ANNDATA,
        preflight=rules.preflight.output,
    output:
        table=METADATA,
        levels=[LEVELS_FILE] if CONSERVED else [],
    log:
        "metadata.dir/metadata.log",
    params:
        conserved=CONSERVED_OPTIONS,
    threads: RES.threads("standard", "metadata")
    resources:
        **RES.get("standard", "metadata"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_metadata.py \
            --source_anndata={input.anndata} \
            {params.conserved} \
            --outfile={output.table} \
            &> {log}
        """


rule loom:
    """Export the data to the loom file format. This is used as an exchange format
    for plotting in R."""
    input:
        anndata=ANNDATA,
        preflight=rules.preflight.output,
    output:
        "loom.dir/{layer}.loom",
    log:
        "loom.dir/{layer}.log",
    params:
        loom_dir="loom.dir",
    threads: RES.threads("standard", "loom")
    resources:
        **RES.get("standard", "loom"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_loom.py \
            --anndata={input.anndata} \
            --layer={wildcards.layer} \
            --loomdir={params.loom_dir} \
            &> {log}
        """


# ------------------------------ Neighbour graph ----------------------------- #


# Only some of the methods make use of more than one thread
NEIGHBORS = config["neighbors"]
PARALLEL_NEIGHBORS = bool(NEIGHBORS["full_speed"]) or NEIGHBORS["method"] == "sklearn"


rule neighbourGraph:
    """Compute the neighbour graph. A minimal anndata is saved for the UMAP
    computation and the clustering."""
    input:
        anndata=ANNDATA,
        preflight=rules.preflight.output,
    output:
        COMP_DIR + "/neighbour.graph.h5ad",
    log:
        COMP_DIR + "/neighbour.graph.log",
    params:
        rdim_name=RDIM_NAME,
        method=NEIGHBORS["method"],
        k=NEIGHBORS["n_neighbors"],
        metric=NEIGHBORS["metric"],
        full_speed="--fullspeed" if NEIGHBORS["full_speed"] else "",
    threads: RES.threads("standard", "neighbourGraph") if PARALLEL_NEIGHBORS else 1
    resources:
        **RES.get("standard", "neighbourGraph"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_neighbor_graph.py \
            --source_anndata={input.anndata} \
            --reduced_dims_name={params.rdim_name} \
            --outfile={output} \
            --ncomps={wildcards.components} \
            --method={params.method} \
            --threads={threads} \
            --k={params.k} \
            --metric={params.metric} \
            {params.full_speed} \
            &> {log}
        """


# -------------------------------- Clustering -------------------------------- #


rule scanpyCluster:
    """Discover clusters using ScanPy"""
    input:
        rules.neighbourGraph.output,
    output:
        CLUSTER_DIR + "/scanpy.clusters.tsv.gz",
    log:
        CLUSTER_DIR + "/scanpy.clusters.log",
    wildcard_constraints:
        resolution=r"[\d.]+",
    params:
        algorithm=config["cluster"]["algorithm"],
        outdir=CLUSTER_DIR,
    threads: RES.threads("standard", "scanpyCluster")
    resources:
        **RES.get("standard", "scanpyCluster"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_cluster.py \
            --anndata={input} \
            --algorithm={params.algorithm} \
            --resolution={wildcards.resolution} \
            --outdir={params.outdir} \
            &> {log}
        """


checkpoint cluster:
    """Post-process the clustering result, or import the predefined clusters"""
    input:
        lambda wildcards: (
            PREDEFINED
            if wildcards.resolution == "predefined"
            else rules.scanpyCluster.output
        ),
    output:
        ids=CLUSTER_IDS,
        table=CLUSTER_DIR + "/cluster_ids.tsv",
        colors=CLUSTER_DIR + "/cluster_colors.tsv",
        counts=CLUSTER_DIR + "/cluster_cell_counts.tsv",
    log:
        CLUSTER_DIR + "/cluster.log",
    params:
        option=lambda wildcards: (
            "--predefined" if wildcards.resolution == "predefined" else "--clusters"
        ),
        outdir=CLUSTER_DIR,
    threads: RES.threads("low", "cluster")
    resources:
        **RES.get("low", "cluster"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_post_process.R \
            {params.option}={input} \
            --mincells=10 \
            --outdir={params.outdir} \
            &> {log}
        """


rule compareClusters:
    """Draw a dendrogram showing the relationship between the clusters"""
    input:
        anndata=ANNDATA,
        ids=CLUSTER_IDS,
    output:
        CLUSTER_DIR + "/cluster.dendrogram.png",
    log:
        CLUSTER_DIR + "/compare.clusters.log",
    params:
        rdim_name=RDIM_NAME,
        outdir=CLUSTER_DIR,
    threads: RES.threads("standard", "compareClusters")
    resources:
        **RES.get("standard", "compareClusters"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_compare.py \
            --source_anndata={input.anndata} \
            --clusterids={input.ids} \
            --ncomps={wildcards.components} \
            --outdir={params.outdir} \
            --reduced_dims_name={params.rdim_name} \
            &> {log}
        """


rule clustree:
    """Compare the clusters across the resolutions"""
    input:
        expand(CLUSTER_IDS, resolution=RESOLUTIONS, allow_missing=True),
    output:
        COMP_DIR + "/clustree.png",
    log:
        COMP_DIR + "/clustree.log",
    params:
        resolutions=",".join(RESOLUTIONS),
        id_files=lambda wildcards, input: ",".join(input),
        outdir=COMP_DIR,
    threads: RES.threads("standard", "clustree")
    resources:
        **RES.get("standard", "clustree"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_clustree.R \
            --resolutions={params.resolutions} \
            --clusteridfiles={params.id_files} \
            --outdir={params.outdir} \
            &> {log}
        """


rule paga:
    """Run partition-based graph abstraction (PAGA), see:
    https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1663-x"""
    input:
        anndata=rules.neighbourGraph.output,
        ids=CLUSTER_IDS,
        colors=CLUSTER_DIR + "/cluster_colors.tsv",
    output:
        expand(
            CLUSTER_DIR + "/paga.dir/{file}",
            file=[
                "paga.png",
                "umap.paga.initialised.png",
                "umap.paga.init.tsv.gz",
                "draw_graph_fa.png",
                "draw_graph_fa.paga.initialised.png",
                "paga_init_fa2.tsv.gz",
            ],
            allow_missing=True,
        ),
    log:
        CLUSTER_DIR + "/paga.dir/paga.log",
    params:
        outdir=CLUSTER_DIR + "/paga.dir",
    threads: RES.threads("high", "paga")
    resources:
        **RES.get("high", "paga"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_paga.py \
            --anndata={input.anndata} \
            --outdir={params.outdir} \
            --cluster_ids={input.ids} \
            --cluster_colors={input.colors} \
            &> {log}
        """


# ----------------------------------- UMAP ----------------------------------- #


rule UMAP:
    """Compute the UMAP layout"""
    input:
        rules.neighbourGraph.output,
    output:
        COMP_DIR + "/umap.dir/umap.{mindist}.tsv.gz",
    log:
        COMP_DIR + "/umap.dir/umap.{mindist}.log",
    params:
        outdir=COMP_DIR + "/umap.dir",
    threads: RES.threads("standard", "UMAP")
    resources:
        **RES.get("standard", "UMAP"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_umap.py \
            --anndata={input} \
            --mindist={wildcards.mindist} \
            --outdir={params.outdir} \
            &> {log}
        """


# The factors to plot, in order and without duplicates
FACTORS = list(
    dict.fromkeys(
        x
        for key in ["qcvars", "groups", "subgroup"]
        for x in T.split_list(PLOT.get(key))
        if x != "cluster"
    )
)

POINT_OPTIONS = " ".join(
    [
        f"--pointsize={PLOT['pointsize']}",
        f"--pointalpha={PLOT['pointalpha']}",
        f"--pointpch={PLOT['pointpch']}",
        f"--pdf={PDF}",
    ]
)

SHAPE_OPTION = (
    f"--shapefactor={PLOT['shape']}" if T.is_set(PLOT.get("shape")) else ""
)


rule plotRdimsFactors:
    """Visualise the factors of interest on the UMAP"""
    input:
        umap=UMAP,
        metadata=METADATA,
    output:
        tex=COMP_DIR + "/rdims.visualisation.dir/plot.rdims.factor.tex",
        umap_tex=COMP_DIR + "/rdims.visualisation.dir/UMAP.tex",
        png=expand(
            COMP_DIR + "/rdims.visualisation.dir/UMAP.{factor}.png",
            factor=FACTORS,
            allow_missing=True,
        ),
    log:
        COMP_DIR + "/rdims.visualisation.dir/plot.rdims.factor.log",
    params:
        factors=",".join(FACTORS),
        shape=SHAPE_OPTION,
        options=POINT_OPTIONS,
        outdir=COMP_DIR + "/rdims.visualisation.dir",
        tex=lambda wildcards, output: "\\input{%s}" % output.umap_tex[: -len(".tex")],
    threads: RES.threads("low", "plotRdimsFactors")
    resources:
        **RES.get("low", "plotRdimsFactors"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_plot_rdims_factor.R \
            --table={input.umap} \
            --metadata={input.metadata} \
            {params.shape} \
            --colorfactors={params.factors} \
            {params.options} \
            --outdir={params.outdir} \
            --plotdirvar=rdimsVisFactorDir \
            &> {log}

        printf '%s\n' {params.tex:q} > {output.tex}
        """


rule plotRdimsClusters:
    """Visualise the clusters on the UMAP"""
    input:
        umap=COMP_DIR + "/umap.dir/umap.{mindist}.tsv.gz",
        ids=CLUSTER_IDS,
    output:
        CLUSTER_DIR + "/rdims.visualisation.dir/umap.mindist_{mindist}.tex",
        CLUSTER_DIR + "/rdims.visualisation.dir/umap.mindist_{mindist}.cluster_id.png",
    log:
        CLUSTER_DIR + "/rdims.visualisation.dir/plot.rdims.cluster.{mindist}.log",
    params:
        shape=SHAPE_OPTION,
        options=POINT_OPTIONS,
        outdir=CLUSTER_DIR + "/rdims.visualisation.dir",
    threads: RES.threads("low", "plotRdimsClusters")
    resources:
        **RES.get("low", "plotRdimsClusters"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_plot_rdims_factor.R \
            --method=umap.mindist_{wildcards.mindist} \
            --table={input.umap} \
            --metadata={input.ids} \
            {params.shape} \
            --colorfactors=cluster_id \
            {params.options} \
            --outdir={params.outdir} \
            --plotdirvar=rdimsVisClusterDir \
            &> {log}
        """


rule plotRdimsClustersTex:
    """Collect the cluster UMAPs for the summary report"""
    input:
        expand(
            CLUSTER_DIR + "/rdims.visualisation.dir/umap.mindist_{mindist}.tex",
            mindist=MINDISTS,
            allow_missing=True,
        ),
    output:
        CLUSTER_DIR + "/rdims.visualisation.dir/plot.rdims.factor.tex",
    localrule: True
    run:
        with open(output[0], "w") as tex:
            for path in input:
                tex.write("\\input{" + path[: -len(".tex")] + "}\n")


# ---------------------------------- SingleR --------------------------------- #


rule plotRdimsSingleR:
    """Plot the SingleR primary identity assignments on a UMAP"""
    input:
        umap=UMAP,
        labels=os.path.join(API, "singleR", "{reference}", "labels.tsv.gz"),
    output:
        COMP_DIR + "/singleR.dir/UMAP.{reference}.pruned.labels.png",
    log:
        COMP_DIR + "/singleR.dir/rdims.plots.{reference}.log",
    params:
        options=POINT_OPTIONS,
        outdir=COMP_DIR + "/singleR.dir",
    threads: RES.threads("standard", "plotRdimsSingleR")
    resources:
        **RES.get("standard", "plotRdimsSingleR"),
    shell:
        """
        # The script also writes a UMAP.tex, which is not used and which would be
        # shared by the references, so each reference is plotted in its own folder.
        tmp={params.outdir}/{wildcards.reference}.tmp
        mkdir -p $tmp

        Rscript {RSCRIPTS}/cluster_plot_rdims_factor.R \
            --table={input.umap} \
            --metadata={input.labels} \
            --colorfactors=pruned.labels \
            --analysisname={wildcards.reference} \
            {params.options} \
            --outdir=$tmp \
            --plotdirvar=rdimsVisSingleRDir \
            &> {log}

        rm $tmp/UMAP.tex
        # the legend is a separate plot when there are more than 20 labels
        if [ -e $tmp/UMAP.pruned.labels.legend.png ]; then
            mv $tmp/UMAP.pruned.labels.legend.png \
               $tmp/UMAP.{wildcards.reference}.pruned.labels.legend.png
        fi
        mv $tmp/* {params.outdir}/
        rmdir $tmp
        """


rule plotSingleR:
    """Make a heatmap of the SingleR scores"""
    input:
        metadata=METADATA,
        scores=os.path.join(API, "singleR", "{reference}", "scores.tsv.gz"),
        labels=os.path.join(API, "singleR", "{reference}", "labels.tsv.gz"),
    output:
        "singleR.dir/{reference}.heatmap.png",
    log:
        "singleR.dir/singleR.plots.{reference}.log",
    params:
        outdir="singleR.dir",
        pdf=PDF,
    threads: RES.threads("standard", "plotSingleR")
    resources:
        **RES.get("standard", "plotSingleR"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_singleR_plots.R \
            --metadata={input.metadata} \
            --scores={input.scores} \
            --labels={input.labels} \
            --reference={wildcards.reference} \
            --outdir={params.outdir} \
            --pdf={params.pdf} \
            &> {log}
        """


rule summariseSingleR:
    """Collect the SingleR plots into a section for the summary report"""
    input:
        heatmaps=expand("singleR.dir/{reference}.heatmap.png", reference=SINGLER_REFERENCES),
        umaps=expand(
            COMP_DIR + "/singleR.dir/UMAP.{reference}.pruned.labels.png",
            reference=SINGLER_REFERENCES,
            allow_missing=True,
        ),
    output:
        COMP_DIR + "/singleR.dir/summary.tex",
    localrule: True
    run:
        with open(output[0], "w") as tex:
            for reference, heatmap, umap in zip(
                SINGLER_REFERENCES, input.heatmaps, input.umaps
            ):
                tex.write(template.subsection % {"title": reference} + "\n")
                for path, caption in [
                    (heatmap, f"singleR predictions ({reference})"),
                    (umap, f"pruned singleR predictions ({reference})"),
                ]:
                    tex.write(
                        textwrap.dedent(
                            template.figure
                            % {
                                "width": "1",
                                "height": "0.9",
                                "path": path[: -len(".png")],
                                "caption": caption,
                            }
                        )
                        + "\n"
                    )


# ------------------------- Per-cluster summary statistics ------------------- #


def summary_options(wildcards):
    """Make the options for cluster_plot_group_numbers.R from the config"""
    options = []
    for key, value in SUMMARIES[wildcards.summary].items():
        if key == "title" or value is None or value is False or value == "None":
            continue
        if value is True:
            options.append("--" + key)
        else:
            # "%" had to be escaped as "%%" in the previous version
            value = str(value).replace("%%", "%")
            options.append(shlex.quote(f"--{key}={value}"))
    return " ".join(options)


rule plotGroupNumbers:
    """Plot statistics on cells by group, e.g. numbers of cells per cluster. The
    plots are defined on a case-by-case basis in the config."""
    input:
        metadata=METADATA,
        ids=CLUSTER_IDS,
    output:
        CLUSTER_DIR + "/group.numbers.dir/{summary}.png",
    log:
        CLUSTER_DIR + "/group.numbers.dir/{summary}.log",
    params:
        options=summary_options,
        outdir=CLUSTER_DIR + "/group.numbers.dir",
    threads: RES.threads("low", "plotGroupNumbers")
    resources:
        **RES.get("low", "plotGroupNumbers"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_plot_group_numbers.R \
            --metadata={input.metadata} \
            --clusters={input.ids} \
            --title={wildcards.summary} \
            {params.options} \
            --outdir={params.outdir} \
            --plotdirvar=groupNumbersDir \
            &> {log}
        """


rule plotGroupNumbersTex:
    """Collect the plots of the group numbers for the summary report"""
    input:
        expand(
            CLUSTER_DIR + "/group.numbers.dir/{summary}.png",
            summary=SUMMARIES,
            allow_missing=True,
        ),
    output:
        CLUSTER_DIR + "/group.numbers.dir/number.plots.tex",
    params:
        titles=[x["title"] for x in SUMMARIES.values()],
    localrule: True
    run:
        with open(output[0], "w") as tex:
            for title, path in zip(params.titles, input):
                tex.write(template.subsection % {"title": title} + "\n")
                tex.write(
                    textwrap.dedent(
                        template.figure
                        % {
                            "width": "1",
                            "height": "0.9",
                            "path": path[: -len(".png")],
                            "caption": title,
                        }
                    )
                    + "\n"
                )


rule clusterStats:
    """Compute per-cluster statistics (e.g. mean expression level)"""
    input:
        anndata=ANNDATA,
        ids=CLUSTER_IDS,
    output:
        stats=CLUSTER_DIR + "/stats.dir/{level}.stats.tsv.gz",
        sizes=CLUSTER_DIR + "/stats.dir/{level}.sizes.tsv.gz",
    log:
        CLUSTER_DIR + "/stats.dir/{level}.stats.log",
    params:
        subset=SUBSET_OPTION,
    threads: RES.threads("standard", "clusterStats")
    resources:
        **RES.get("standard", "clusterStats"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_stats.py \
            --anndata={input.anndata} \
            {params.subset} \
            --subset_level={wildcards.level:q} \
            --clusterids={input.ids} \
            --outfile={output.stats:q} \
            &> {log:q}
        """


# ------------------------------- Cluster markers ---------------------------- #


rule findMarkers:
    """Find the marker genes of a cluster. This just runs the rank_genes_groups
    routine, there is no filtering here."""
    input:
        anndata=ANNDATA,
        ids=CLUSTER_IDS,
        stats=CLUSTER_DIR + "/stats.dir/{level}.stats.tsv.gz",
        sizes=CLUSTER_DIR + "/stats.dir/{level}.sizes.tsv.gz",
    output:
        CLUSTER_DIR + "/markers.dir/{cluster}.{level}.markers.tsv.gz",
    log:
        CLUSTER_DIR + "/markers.dir/{cluster}.{level}.markers.log",
    params:
        subset=SUBSET_OPTION,
        method=MARKERS["test"],
        pseudocount=MARKERS["pseudocount"],
    threads: RES.threads("standard", "findMarkers")
    resources:
        **RES.get("standard", "findMarkers"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_markers.py \
            --anndata={input.anndata} \
            {params.subset} \
            --subset_level={wildcards.level:q} \
            --clusterids={input.ids} \
            --cluster={wildcards.cluster} \
            --group_means={input.stats:q} \
            --group_sizes={input.sizes:q} \
            --method={params.method} \
            --pseudocount={params.pseudocount} \
            --outfile={output:q} \
            &> {log:q}
        """


checkpoint summariseMarkers:
    """Summarise the differentially expressed marker genes. P-values are adjusted
    per-cluster after filtering out genes with low expression levels and fold
    changes. Per-cluster gene universes are prepared for the geneset analysis."""
    input:
        ids=CLUSTER_IDS,
        markers=lambda wildcards: expand(
            CLUSTER_DIR + "/markers.dir/{cluster}.{level}.markers.tsv.gz",
            components=wildcards.components,
            resolution=wildcards.resolution,
            cluster=get_clusters(wildcards),
            level=get_levels(wildcards),
        ),
    output:
        table=MARKER_TABLE,
        xlsx=CLUSTER_DIR + "/markers.dir/markers.summary.table.xlsx",
        stats=CLUSTER_DIR + "/markers.dir/markers.summary.stats.tsv",
    log:
        CLUSTER_DIR + "/markers.dir/markers.summary.log",
    params:
        marker_files=lambda wildcards, input: ",".join(input.markers),
        min_pct=MARKERS["min_pct"],
        min_fc=MARKERS["min_fc"],
        outdir=CLUSTER_DIR + "/markers.dir",
    threads: RES.threads("standard", "summariseMarkers")
    resources:
        **RES.get("standard", "summariseMarkers"),
    shell:
        """
        # remove universes from a previous run
        rm -f {params.outdir}/*.universe.tsv.gz

        Rscript {RSCRIPTS}/cluster_summarise_markers.R \
            --marker_files={params.marker_files:q} \
            --minpct={params.min_pct} \
            --minfc={params.min_fc} \
            --clusterids={input.ids} \
            --outdir={params.outdir} \
            &> {log}
        """


rule topMarkerHeatmap:
    """Make the top marker heatmap"""
    input:
        markers=MARKER_TABLE,
        ids=CLUSTER_IDS,
        metadata=METADATA,
        loom=f"loom.dir/{HEATMAP_MATRIX}.loom",
    output:
        CLUSTER_DIR + "/markers.dir/markers.summary.heatmap.png",
    log:
        CLUSTER_DIR + "/markers.dir/topMarkerHeatmap.log",
    params:
        scale="TRUE" if HEATMAP_MATRIX == "log1p" else "FALSE",
        subgroup=(
            f"--subgroup={PLOT['subgroup']}" if T.is_set(PLOT.get("subgroup")) else ""
        ),
        pdf=PDF,
        outdir=CLUSTER_DIR + "/markers.dir",
    threads: RES.threads("standard", "topMarkerHeatmap")
    resources:
        **RES.get("standard", "topMarkerHeatmap"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_top_marker_heatmap.R \
            --loom={input.loom} \
            --clusterids={input.ids} \
            --metadata={input.metadata} \
            --matrix_loc=matrix \
            --scale={params.scale} \
            --markers={input.markers} \
            --pdf={params.pdf} \
            {params.subgroup} \
            --outdir={params.outdir} \
            &> {log}
        """


rule dePlots:
    """Make the diagnostic differential expression plots (MA and volcano plots) for
    a cluster. Nothing is plotted for clusters without markers, so a sentinel file
    is used."""
    input:
        MARKER_TABLE,
    output:
        touch(CLUSTER_DIR + "/de.plots.dir/{cluster}.sentinel"),
    log:
        CLUSTER_DIR + "/de.plots.dir/characteriseClusterMarkers.{cluster}.log",
    params:
        pdf=PDF,
        outdir=CLUSTER_DIR + "/de.plots.dir",
    threads: RES.threads("low", "dePlots")
    resources:
        **RES.get("low", "dePlots"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_de_plots.R \
            --degenes={input} \
            --cluster={wildcards.cluster} \
            --outdir={params.outdir} \
            --pdf={params.pdf} \
            --plotdirvar=clusterMarkerDEPlotsDir \
            &> {log}
        """


rule dePlotsTex:
    """Collect the differential expression plots of all the clusters"""
    input:
        per_cluster(CLUSTER_DIR + "/de.plots.dir/{cluster}.sentinel", get_clusters),
    output:
        CLUSTER_DIR + "/de.plots.dir/characteriseClusterMarkers.tex",
    localrule: True
    run:
        with open(output[0], "w") as tex:
            for path in input:
                cluster = os.path.basename(path)[: -len(".sentinel")]
                tex.write(
                    "\\input{\\clusterMarkerDEPlotsDir/characterise.degenes."
                    + cluster
                    + ".tex}\n"
                )


rule markerPlots:
    """Make the marker plots for a cluster"""
    input:
        markers=MARKER_TABLE,
        ids=CLUSTER_IDS,
        metadata=METADATA,
        umap=UMAP,
        loom="loom.dir/log1p.loom",
        scaled_loom=["loom.dir/X.loom"] if HEATMAP_MATRIX == "X" else [],
    output:
        expand(
            CLUSTER_DIR + "/marker.plots.dir/cluster.{{cluster}}.{plot}.png",
            plot=["heatmap", "rdims", "violins"],
            allow_missing=True,
        ),
    log:
        CLUSTER_DIR + "/marker.plots.dir/marker.plots.{cluster}.log",
    params:
        scaled_loom=lambda wildcards, input: (
            f"--scaled_loom={input.scaled_loom}" if input.scaled_loom else ""
        ),
        group=(
            f"--group={PLOT['subgroup']}" if T.is_set(PLOT.get("subgroup")) else ""
        ),
        pdf=PDF,
        outdir=CLUSTER_DIR + "/marker.plots.dir",
    threads: RES.threads("low", "markerPlots")
    resources:
        **RES.get("low", "markerPlots"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_marker_plots.R \
            --markers={input.markers} \
            --loom={input.loom} \
            {params.scaled_loom} \
            --metadata={input.metadata} \
            --clusterids={input.ids} \
            --rdimstable={input.umap} \
            --cluster={wildcards.cluster} \
            --outdir={params.outdir} \
            {params.group} \
            --pdf={params.pdf} \
            &> {log}
        """


rule markerPlotsAll:
    """The marker plots of all the clusters"""
    input:
        per_cluster(
            CLUSTER_DIR + "/marker.plots.dir/cluster.{cluster}.heatmap.png",
            get_clusters_with_markers,
        ),
    output:
        touch(CLUSTER_DIR + "/marker.plots.dir/marker.plots.sentinel"),
    localrule: True


rule plotMarkerNumbers:
    """Summarise the numbers of marker genes for each cluster"""
    input:
        markers=MARKER_TABLE,
        ids=CLUSTER_IDS,
    output:
        CLUSTER_DIR + "/marker.de.plots.dir/characterise.degenes.tex",
    log:
        CLUSTER_DIR + "/marker.de.plots.dir/plotMarkerNumbers.log",
    params:
        outdir=CLUSTER_DIR + "/marker.de.plots.dir",
    threads: RES.threads("low", "plotMarkerNumbers")
    resources:
        **RES.get("low", "plotMarkerNumbers"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_plot_marker_numbers.R \
            --degenes={input.markers} \
            --clusterids={input.ids} \
            --outdir={params.outdir} \
            --minfc=2 \
            --minpadj=0.05 \
            --plotdirvar=clusterMarkerDEPlotsDir \
            &> {log}
        """


# ------------------------------ Geneset analysis ---------------------------- #

GMT_NAMES = ",".join(GMTS) or "none"
GMT_FILES = ",".join(GMTS.values()) or "none"


rule genesetAnalysis:
    """Naive geneset over-enrichment analysis of the marker genes of a cluster.

    Testing is performed with the gsfisher package. GO categories and KEGG pathways
    are tested by default. Arbitrary sets of genes can be supplied as GMT files (e.g.
    such as those from MSigDB).

    No tables are written for clusters without significant genes, so a sentinel file
    is used."""
    input:
        markers=MARKER_TABLE,
        annotation=os.path.join(API, "annotation/ensembl/ensembl.to.entrez.tsv.gz"),
        kegg=os.path.join(API, "annotation/kegg/kegg.pathways.rds"),
        gmts=list(GMTS.values()),
    output:
        touch(CLUSTER_DIR + "/genesets.dir/geneset.analysis.{cluster}.sentinel"),
    log:
        CLUSTER_DIR + "/genesets.dir/geneset.analysis.{cluster}.log",
    params:
        universe=CLUSTER_DIR + "/markers.dir/{cluster}.universe.tsv.gz",
        species=SPECIES,
        gmt_names=GMT_NAMES,
        gmt_files=GMT_FILES,
        adjpthreshold=GENESETS["marker_adjpthreshold"],
        outdir=CLUSTER_DIR + "/genesets.dir",
    threads: RES.threads("low", "genesetAnalysis")
    resources:
        **RES.get("low", "genesetAnalysis"),
    shell:
        """
        # remove tables from a previous run
        rm -f {params.outdir}/genesets.{wildcards.cluster}.*.tsv.gz

        Rscript {RSCRIPTS}/cluster_geneset_analysis.R \
            --markers={input.markers} \
            --universe={params.universe} \
            --species={params.species} \
            --annotation={input.annotation} \
            --kegg_pathways={input.kegg} \
            --gmt_names={params.gmt_names} \
            --gmt_files={params.gmt_files} \
            --cluster={wildcards.cluster} \
            --adjpthreshold={params.adjpthreshold} \
            --direction=positive \
            --outdir={params.outdir} \
            &> {log}
        """


rule summariseGenesetAnalysis:
    """Summarise the geneset over-enrichment analyses of the cluster marker genes.
    Enriched pathways are saved as dotplots and exported in excel format."""
    input:
        sentinels=per_cluster(
            CLUSTER_DIR + "/genesets.dir/geneset.analysis.{cluster}.sentinel",
            get_clusters_with_universe,
        ),
        table=CLUSTER_DIR + "/cluster_ids.tsv",
    output:
        CLUSTER_DIR + "/genesets.dir/cluster.genesets.xlsx",
        CLUSTER_DIR + "/genesets.dir/cluster.genesets.figure.tex",
        CLUSTER_DIR + "/genesets.dir/cluster.genesets.table.tex",
    log:
        CLUSTER_DIR + "/genesets.dir/summarise.geneset.analysis.log",
    params:
        gmt_names=GMT_NAMES,
        show_detailed=GENESETS["show_detailed"],
        min_genes=GENESETS["min_fg_genes"],
        pvalue_threshold=GENESETS["pvalue_threshold"],
        padjust_method=GENESETS["padjust_method"],
        use_adjusted=str(bool(GENESETS["use_adjusted_pvalues"])).upper(),
        min_odds_ratio=GENESETS["min_odds_ratio"],
        show_common=str(bool(GENESETS["show_common"])).upper(),
        pdf=PDF,
        outdir=CLUSTER_DIR + "/genesets.dir",
    threads: RES.threads("low", "summariseGenesetAnalysis")
    resources:
        **RES.get("low", "summariseGenesetAnalysis"),
    shell:
        """
        Rscript {RSCRIPTS}/cluster_geneset_summary.R \
            --genesetdir={params.outdir} \
            --gmt_names={params.gmt_names} \
            --show_detailed={params.show_detailed} \
            --clusters={input.table} \
            --mingenes={params.min_genes} \
            --pvaluethreshold={params.pvalue_threshold} \
            --padjustmethod={params.padjust_method} \
            --useadjusted={params.use_adjusted} \
            --minoddsratio={params.min_odds_ratio} \
            --showcommon={params.show_common} \
            --outprefix={params.outdir}/cluster.genesets \
            --prefix=genesets \
            --plotdirvar=clusterGenesetsDir \
            --pdf={params.pdf} \
            &> {log}
        """


# ---------------------------------- Reports --------------------------------- #

# High quality pdf reports are generated (via latex) which can be easily shared.
#
# The reports incorporate raster (png) graphics. PDF versions of each graphic can
# also be generated (see "plot: pdf" in the config).


rule latexVars:
    """Prepare a file containing the latex variable definitions for the reports"""
    input:
        ids=CLUSTER_IDS,
        config=CONFIG,
    output:
        CLUSTER_DIR + "/latex.dir/report.vars.sty",
    log:
        CLUSTER_DIR + "/latex.dir/report.vars.log",
    localrule: True
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_report_vars.py \
            --config={input.config} \
            --components={wildcards.components} \
            --resolution={wildcards.resolution} \
            --outfile={output} \
            &> {log}
        """


rule summaryReportSource:
    """Write the latex source for the summary report"""
    input:
        latex_vars=rules.latexVars.output,
        config=CONFIG,
    output:
        CLUSTER_DIR + "/latex.dir/summary.report.tex",
    log:
        CLUSTER_DIR + "/latex.dir/summary.report.log",
    localrule: True
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_summary_report.py \
            --config={input.config} \
            --latexvars={input.latex_vars} \
            --outfile={output} \
            &> {log}
        """


rule markerReportSource:
    """Write the latex source for the marker report"""
    input:
        latex_vars=rules.latexVars.output,
        markers=MARKER_TABLE,
        config=CONFIG,
        plots=MARKER_OUTPUTS,
    output:
        CLUSTER_DIR + "/latex.dir/marker.report.tex",
    log:
        CLUSTER_DIR + "/latex.dir/marker.report.log",
    params:
        cluster_dir=CLUSTER_DIR,
    localrule: True
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_marker_report.py \
            --config={input.config} \
            --cluster_dir={params.cluster_dir} \
            --resolution={wildcards.resolution} \
            --latexvars={input.latex_vars} \
            --markers={input.markers} \
            --outfile={output} \
            &> {log}
        """


# The latex source is compiled twice, as is needed to get the references and the
# table of contents right.
PDFLATEX = """
        rm -rf {params.build_dir}
        mkdir -p {params.build_dir}

        compile="pdflatex -interaction=nonstopmode -halt-on-error \
            -output-directory={params.build_dir}"

        $compile -draftmode {input.source} &> {log}
        $compile {input.source} &> {log}

        mv {params.build_dir}/$(basename {input.source} .tex).pdf {output}
        """


rule summaryReport:
    """Compile the summary report to PDF format"""
    input:
        source=rules.summaryReportSource.output,
        tasks=rules.taskSummary.output,
        plots=PLOT_OUTPUTS,
        markers=MARKER_OUTPUTS,
        genesets=GENESET_OUTPUTS,
    output:
        CLUSTER_DIR + "/latex.dir/summaryReport.pdf",
    log:
        CLUSTER_DIR + "/latex.dir/summaryReport.log",
    params:
        build_dir=CLUSTER_DIR + "/latex.dir/summary.report.dir",
    threads: RES.threads("standard", "summaryReport")
    resources:
        **RES.get("standard", "summaryReport"),
    shell:
        PDFLATEX


rule markerReport:
    """Compile the marker report, with the plots for each cluster, to PDF format"""
    input:
        source=rules.markerReportSource.output,
        umap=CLUSTER_DIR
        + f"/rdims.visualisation.dir/umap.mindist_{MINDIST}.cluster_id.png",
    output:
        CLUSTER_DIR + "/latex.dir/clusterMarkerReport.pdf",
    log:
        CLUSTER_DIR + "/latex.dir/clusterMarkerReport.log",
    params:
        build_dir=CLUSTER_DIR + "/latex.dir/marker.report.dir",
    threads: RES.threads("standard", "markerReport")
    resources:
        **RES.get("standard", "markerReport"),
    shell:
        PDFLATEX


rule export:
    """Link the reports, and the marker and geneset tables, to a folder for each
    analysis in "reports.dir"."""
    input:
        CLUSTER_DIR + "/latex.dir/summaryReport.pdf",
        CLUSTER_DIR + "/latex.dir/clusterMarkerReport.pdf",
        CLUSTER_DIR + "/markers.dir/markers.summary.table.xlsx",
        if_run("genesets", CLUSTER_DIR + "/genesets.dir/cluster.genesets.xlsx"),
    output:
        REPORT_OUTPUTS,
    localrule: True
    run:
        for target, link in zip(input, output):
            os.symlink(os.path.relpath(target, os.path.dirname(link)), link)


# ----------------------------- Additional outputs --------------------------- #

CXG = config["cellxgene"]
CXG_RESOLUTIONS = (
    RESOLUTIONS if CXG["resolution"] == "all" else T.split_list(CXG["resolution"])
)

for _resolution in CXG_RESOLUTIONS:
    if _resolution not in RESOLUTIONS:
        raise WorkflowError(
            f"cellxgene: the resolution '{_resolution}' is not one of the clustering"
            " resolutions"
        )


rule cellxgene:
    """Export an anndata object for cellxgene"""
    input:
        anndata=ANNDATA,
        umap=UMAP,
        ids=expand(CLUSTER_IDS, resolution=CXG_RESOLUTIONS, allow_missing=True),
    output:
        COMP_DIR + "/cellxgene.h5ad",
    log:
        COMP_DIR + "/cellxgene.log",
    params:
        obs=CXG["obs"],
        facet_x=CXG["facet_umap_x"],
        facet_y=CXG["facet_umap_y"],
        cluster_paths=lambda wildcards, input: ",".join(input.ids),
        cluster_names=",".join(f"cluster_{x}" for x in CXG_RESOLUTIONS),
        cluster_split=CXG["cluster_split"],
    threads: RES.threads("standard", "cellxgene")
    resources:
        **RES.get("standard", "cellxgene"),
    shell:
        """
        {PYTHON} {SCRIPTS}/cluster_cellxgene.py \
            --source_anndata={input.anndata} \
            --obs={params.obs:q} \
            --umap={input.umap} \
            --umap_facet_x={params.facet_x} \
            --umap_facet_y={params.facet_y} \
            --cluster_paths={params.cluster_paths} \
            --cluster_names={params.cluster_names} \
            --cluster_split={params.cluster_split} \
            --adt=None \
            --outfile={output} \
            &> {log}
        """
