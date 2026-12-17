import os
import sys
import yaml
import logging
import argparse

from types import SimpleNamespace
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
parser.add_argument("--components", default=None, type=str,
                    help="the number of components")
parser.add_argument("--resolution", default=None, type=str,
                    help="the clustering resolution")
parser.add_argument("--outfile",default=None, type=str,
                    help="outfile")

args = parser.parse_args()

L.info("Running with arguments:")
print(args)

# load the options from the config file
with open(args.config) as handle:
    config = yaml.safe_load(handle)

# initialise the namespace & alias the path function
x = SimpleNamespace()
p = os.path.join

# <---------------------------- base variables -----------------------------> #

x.outdir = os.path.dirname(args.outfile)
x.compDir = "out." + args.components + ".comp.dir"
x.clusterDir = p(x.compDir, "cluster." + args.resolution + ".dir")
x.rdimsVisMethodShort = "umap"
x.clusterDirBaseName = os.path.basename(x.clusterDir)
x.nComponents = args.components
x.resolution = args.resolution
x.sample = x.compDir.split(".")[0]

# <---------------------------- config variables -----------------------------> #

x.projectName = config["projectname"]
x.reportAuthor = config["author"]
x.reportsDir = REPORTS
x.nnK = config["neighbors"]["n_neighbors"]
x.nnMethod = config["neighbors"]["method"]
x.nnMetric = config["neighbors"]["metric"]
x.threshUse = config["markers"]["min_fc"]
x.minPct = config["markers"]["min_pct"]

x.deTest = config["markers"]["test"]
x.clusteringAlgorithm= config["cluster"]["algorithm"]
x.reductionType = config["source"]["rdim_name"].replace("_", "\\_")
x.rdimsVisMethod = "umap.mindist_" + str(config["umap"]["mindist"])

# <------------------------------ path variables ---------------------------> #

x.singleRDir = p(x.compDir, "singleR.dir")
x.clusterGenesetsDir = p(x.clusterDir, "genesets.dir")
x.clusterMarkerDEPlotsDir = p(x.clusterDir, "marker.de.plots.dir")
x.clusterMarkerRdimsPlotsDir = p(x.clusterDir, "cluster.marker.rdims.plots.dir")
x.clusterMarkersDir = p(x.clusterDir, "markers.dir")
x.conditionGenesetsDir = p(x.clusterDir, "condition.genesets.dir")
x.conditionMarkerDEPlotsDir = p(x.clusterDir, "condition.marker.de.plots.dir")
x.conditionMarkersDir = p(x.clusterDir, "condition.markers.dir")
x.genelistsDir = p(x.clusterDir, "genelists.dir")
# x.knownmarkersDir = p(x.clusterDir, "known.markers.dir")
x.diffmapDir = p(x.clusterDir, "dm.visualisation.dir")
x.groupNumbersDir = p(x.clusterDir, "group.numbers.dir")
x.umapDir = p(x.compDir, "umap.dir")
x.rdimsVisClusterDir = p(x.clusterDir, "rdims.visualisation.dir")
x.rdimsVisFactorDir = p(x.compDir, "rdims.visualisation.dir")
x.rdimsVisSingleRDir = p(x.compDir, "singleR.dir", "rdims.visualisation.dir")
x.pagaDir = p(x.clusterDir,  "paga.dir")

# <------------------------------ blob variables ---------------------------> #

x.runName = x.nComponents + "\\_" + x.resolution
x.jobName = x.runName 

x.runDetails = ("no. components: " + str(x.nComponents) +
                ", cluster resolution: " + str(x.resolution) +
                ", cluster algorithm: " + str(x.clusteringAlgorithm) +
                ", de test: " + x.deTest)

# <-------------------------- conditional variables ------------------------> #

if config["markers"]["conserved"]:
    x.conservedFactor = config["markers"]["conserved_factor"]
    x.conservedFactor = x.conservedFactor.replace("_", "\\_")
else:
    x.conservedFactor = "None"

x.conservedBetweenFactor = "None"


# <---------------------------- save the  variables ------------------------> #

with open(args.outfile, "w") as ofh:
    for command, value in x.__dict__.items():

        ofh.write("\\newcommand{\\" + command + "}{" + str(value) + "}\n")


L.info("Complete")
