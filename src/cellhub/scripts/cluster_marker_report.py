import os
import sys
import yaml
import logging
import argparse
import textwrap
import pandas as pd
from cellhub.tasks import REPORTS
from cellhub.tasks.report import template

# ########################################################################### #
# ###################### Set up the logging ################################# #
# ########################################################################### #

L = logging.getLogger(__name__)
log_handler = logging.StreamHandler(sys.stdout)
log_handler.setFormatter(logging.Formatter('%(asctime)s %(message)s'))
log_handler.setLevel(logging.INFO)
L.addHandler(log_handler)
L.setLevel(logging.INFO)


# ########################################################################### #
# ######################## Parse the arguments ############################## #
# ########################################################################### #


parser = argparse.ArgumentParser()
parser.add_argument("--config", default="cluster.yaml", type=str,
                    help="the config of the cluster workflow")
parser.add_argument("--cluster_dir", default=None, type=str,
                    help="the folder with the results of the clustering")
parser.add_argument("--resolution", default=None, type=str,
                    help="the clustering resolution")
parser.add_argument("--latexvars", default=None, type=str,
                    help="the .sty file with the latex vars")
parser.add_argument("--markers", default=None, type=str,
                    help="the .tsv.gz file summarising the markers")
parser.add_argument("--outfile",default=None, type=str,
                    help="outfile")


args = parser.parse_args()

L.info("Running with arguments:")
print(args)

# ########################################################################### #
# ######################### function definitions ############################ #
# ########################################################################### #

def _add_figure(plot_file=None,
                caption=None,
                width="1",
                height="0.9"):

    heatmap_fig = {"width": "1", "height": "0.9",
                    "path": plot_file,
                    "caption": caption
    }

    fig_tex = textwrap.dedent(template.figure % heatmap_fig)

    return fig_tex
  


# ########################################################################### #
# ############## Create outdir and set results file ######################### #
# ########################################################################### #

# load the options from the config file
with open(args.config) as handle:
    config = yaml.safe_load(handle)

source_dir = os.path.join(REPORTS, "cluster_marker")
latex_dir = os.path.join(REPORTS, "latex")

latexVars = args.latexvars

# not all clusters may have degenes
markers = pd.read_csv(args.markers, sep="\t")
clusters_with_markers = [x for x in markers.cluster.unique()]

tex = []

# <----------------------------- front matter ----------------------------> #

tex.append('''\\input %(latexVars)s''')
tex.append('''\\def\\reportTitle{CellHub cluster: marker report}''')
tex.append('''\\input %(source_dir)s/clusterMarkerReport.tex''')

# <----------------------------- overview plots ----------------------------> #

tex.append(template.subsection % {"title": "overview plots"})

tex.append(_add_figure(os.path.join(args.cluster_dir, "rdims.visualisation.dir",
                            "umap.mindist_" + str(config["umap"]["mindist"]) +\
                            ".cluster_id"),
                        width = "1", height= ".9",
            caption = "UMAP coloured by cluster  (resolution " + args.resolution + ")"))

tex.append('''\\clearpage''')

tmh = os.path.join(args.cluster_dir, "markers.dir",
                    "markers.summary.heatmap")

if(os.path.exists(tmh + ".png")):
    tex.append(_add_figure(tmh,
                width = "1", height= "0.9",
                caption = "Marker summary heatmap (resolution " + args.resolution + ")"))

tex.append('''\\clearpage''')

# <---------------------------- per cluster plots --------------------------> #

for clust in clusters_with_markers:

    if str(clust) == "911":
        continue

    tex.append(template.subsection % {"title": "Markers for cluster: " + str(clust)})

    fig = "heatmap"
    tex.append(_add_figure(os.path.join(args.cluster_dir, "marker.plots.dir",
                                "cluster." + str(clust) + "." + fig),
                width = "1", height= "0.25",
                caption = "cluster " + str(clust) + " " + fig))

    # fig = "dotplot"
    # tex.append(_add_figure(os.path.join(args.cluster_dir, "marker.plots.dir",
    #                             "cluster." + str(clust) + "." + fig),
    #             width = "1", height= "0.3",
    #             caption = "cluster " + str(clust) + " " +fig))

    fig = "rdims"
    tex.append(_add_figure(os.path.join(args.cluster_dir, "marker.plots.dir",
                                "cluster." + str(clust) + "." + fig),
                width = "1", height= "0.5",
                caption = "cluster " + str(clust) + " expression dot plot"))

    # add the scatter plots (optional)
    de_plots = os.path.join(args.cluster_dir, "de.plots.dir",
                            "dePlots." + str(clust))

    if os.path.exists(de_plots + ".png"):
        tex.append(_add_figure(de_plots,
                width = "1", height= "0.9",
                caption = "cluster " + str(clust) + " differential expression plots"))

    # Add the violin plots
    fig = "violins"
    tex.append(_add_figure(os.path.join(args.cluster_dir, "marker.plots.dir",
                                "cluster." + str(clust) + "." + fig),
                width = "1", height= "0.7",
                caption = "cluster " + str(clust) + " " + fig))

tex.append('''\\input %(latex_dir)s/endmatter.tex''')


with open(args.outfile, "w") as out_file:

    out_file.write("\n".join(tex) % locals())

L.info("Complete")
