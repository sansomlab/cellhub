import os
import sys
import yaml
import logging
import argparse
from pathlib import Path
from cellhub.tasks import REPORTS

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
parser.add_argument("--latexvars", default=None, type=str,
                    help="the .sty file with the latex vars")
parser.add_argument("--outfile",default=None, type=str,
                    help="outfile")


args = parser.parse_args()

L.info("Running with arguments:")
print(args)


# ########################################################################### #
# ############## Create outdir and set results file ######################### #
# ########################################################################### #

# load the options from the config file
with open(args.config) as handle:
    config = yaml.safe_load(handle)

source_dir = os.path.join(REPORTS, "cluster_summary")
latex_dir = os.path.join(REPORTS, "latex")

latexVars = args.latexvars


# get the latex variables
s= ['''\\input %(latexVars)s''']
s.append('''\\def\\reportTitle{Cellhub cluster: summary report}''')
                
# get the intro
s.append('''\\input %(source_dir)s/introReport.tex''')
s.append('''\\input %(source_dir)s/introductionSection.tex''')
s.append('''\\input %(source_dir)s/taskSummary.tex''')

# add the section to visualise clusters and factors in reduced dimensions
# (plots made by tsne or umap)
s.append('''\\input %(source_dir)s/rdimsVisSection.tex''')

# singleR section
if(config["run"]["singleR"]):
    s.append('''\\input %(source_dir)s/singleRSection.tex''')

# add the section with plots of cell and gene numbers etc.
s.append('''\\input %(source_dir)s/numbersSection.tex''')

if(config["run"]["compare_clusters"]):
    s.append('''\\input %(source_dir)s/clusteringSection.tex''')

nresolutions = len(str(config["runspecs"]["cluster_resolutions"]).split(","))

if(nresolutions > 1):
    s.append('''\\input %(source_dir)s/clustree.tex''')

if(config["run"]["paga"]):
    s.append('''\\input %(source_dir)s/pagaSection.tex''')


# if(config["run"]["knownmarkers"]):
#    s.append('''\\input %(source_dir)s/knownmarkersSection.tex''')

s.append('''\\input %(source_dir)s/markerGenes.tex''')

if(config["run"]["top_marker_heatmap"]):
    s.append('''\\input %(source_dir)s/topMarkerHeatmap.tex''')

if(config["run"]["characterise_markers"]): # and not ...
    s.append('''\\input %(source_dir)s/markerGenesByCluster.tex''')

if(config["run"]["genesets"]):
    s.append('''\\input %(source_dir)s/genesetSection.tex''')

s.append('''\\input %(latex_dir)s/endmatter.tex''')

with open(args.outfile, "w") as out_file:

    out_file.write("\n".join(s) % locals())

L.info("Complete")
