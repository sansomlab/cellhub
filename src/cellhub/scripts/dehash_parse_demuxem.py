'''
Parse the output of demuxEM to a tsv file.
'''

import argparse
import logging
import sys

import pandas as pd
import pegasusio as pegio

logging.basicConfig(stream=sys.stdout, level=logging.INFO)
L = logging.getLogger("dehash_parse_demuxem.py")

parser = argparse.ArgumentParser()
parser.add_argument("--zarr", required=True, type=str,
                    help="the .out.demuxEM.zarr.zip file from demuxEM")
parser.add_argument("--library_id", required=True, type=str,
                    help="the library id")
parser.add_argument("--outfile", required=True, type=str,
                    help="path of the tsv.gz file to write")
args = parser.parse_args()

L.info(args)

x = pegio.read_input(args.zarr)

raw_probs = pd.DataFrame(x.obsm["raw_probs"], index=x.obs.index)
raw_probs.columns = ["raw_prob_" + str(c) for c in raw_probs.columns]

out = pd.concat([x.obs[["demux_type", "assignment"]], raw_probs], axis=1)

# fix the barcode
out.index = [barcode + "-1" for barcode in out.index]
out.columns = ["demuxEM_" + c for c in out.columns]
out["library_id"] = args.library_id

out.to_csv(args.outfile, index_label="barcode", sep="\t")

L.info("complete")
