'''
Make the hash count csv table for demuxEM from a market matrix folder.
'''

import argparse
import logging
import sys

import pandas as pd
import scanpy as sc

logging.basicConfig(stream=sys.stdout, level=logging.INFO)
L = logging.getLogger("dehash_hash_counts.py")

parser = argparse.ArgumentParser()
parser.add_argument("--mtx_dir", required=True, type=str,
                    help="folder with the market matrix files")
parser.add_argument("--htos", required=True, type=str,
                    help="comma separated list of the names of the HTOs")
parser.add_argument("--outfile", required=True, type=str,
                    help="path of the csv.gz file to write")
args = parser.parse_args()

L.info(args)

htos = [x.strip() for x in args.htos.split(",")]

# HTOs x barcodes
x = sc.read_10x_mtx(args.mtx_dir, gex_only=False).T

missing = [hto for hto in htos if hto not in x.obs.index]
if missing:
    raise ValueError("HTOs not found in the matrix: " + ", ".join(missing))

x = x[htos]

counts = pd.DataFrame(x.X.todense(), index=x.obs.index,
                      columns=[b.split("-")[0] for b in x.var.index])

# Cells with zero hashing counts need to be removed, see:
# https://github.com/klarman-cell-observatory/demuxEM/pull/8
counts = counts.loc[:, counts.sum(axis=0) > 0]

counts.to_csv(args.outfile, index=True, index_label="Antibody")

L.info("complete")
