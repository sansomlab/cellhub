import os
import yaml
import pickle
import pandas as pd
import scanpy as sc

from argparse import ArgumentParser as AP
from nichenetpy.gene_symbol import GeneAliasInfo
from nichenetpy.network import LigandReceptorNetwork, WeightedNetwork
from nichenetpy.prediction import LigandActivityPredictor
from nichenetpy.wrappers import run_nichenet

if __name__ == "__main__":
    p = AP(description="Run the NicheNet pipeline.")

    p.add_argument("h5adpath", type=str, help="Path to the input AnnData object.")
    p.add_argument("outdir", type=str, help="Output directory for NicheNet analyses.")

    p.add_argument("--pklpath", required=True, help="Path to the NicheNet pickle file.")
    p.add_argument("--alspath", required=True, help="Path to the NicheNet alias file.")

    p.add_argument("--annotcol", required=True, help="Cell annotation column name.")
    p.add_argument("--condicol", required=True, help="Condition column name.")
    p.add_argument("--condi-oi", required=True, help="Condition of interest.")
    p.add_argument("--condi-ref", required=True, help="Condition of reference.")

    p.add_argument("--receiver", required=True, help="Receiver cell type.")
    p.add_argument("--senders", required=True, nargs="+", help="Sender cell types.")

    p.add_argument("--minexp", type=float, required=True, help="Min expressed percent.")
    p.add_argument("--minabslfc", type=float, required=True, help="Min absolute LFC.")
    p.add_argument("--nligand", type=int, required=True, help="Top N ligands.")
    p.add_argument("--ntarget", type=int, required=True, help="Top N targets.")
    args = p.parse_args()

    if not os.path.isdir(args.outdir):
        raise FileNotFoundError(f"Output directory does not exist: {args.outdir}")
    respath = os.path.join(args.outdir, "nichenet_results.pkl")
    if os.path.exists(respath):
        raise FileExistsError(f"Output file already exists: {respath}")

    with open(os.path.join(args.outdir, "nichenet_parameters.yaml"), "w") as f:
        yaml.safe_dump(vars(args), f, sort_keys=False)

    adata = sc.read_h5ad(args.h5adpath)
    print(adata)
    print(adata.obs[args.condicol].value_counts())

    # Update gene names in AnnData object using gene alias information
    oldidx = adata.var_names.copy()
    alias_info = GeneAliasInfo(args.alspath)
    alias_info.alias_to_symbol(adata)
    df = pd.DataFrame(zip(oldidx, adata.var_names), columns=["old_names", "new_names"])
    df = df.loc[df.old_names != df.new_names].copy()
    df.to_csv(os.path.join(args.outdir, "updated_genenames.csv"), index=False)

    # Store raw counts and log-normalized data in AnnData layers
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()
    print(adata.layers["counts"][adata.layers["counts"] > 50])
    if "log1p" not in adata.layers:
        adata.layers["log1p"] = adata.layers["counts"].copy()
        sc.pp.normalize_total(adata, target_sum=1e4, layer="log1p")
        sc.pp.log1p(adata, layer="log1p")
    print(adata.layers["log1p"][adata.layers["log1p"] > 5])

    # Load NicheNet resources from pickle file
    with open(args.pklpath, "rb") as f:
        nichenet_resources = pickle.load(f)
    predictor: LigandActivityPredictor = nichenet_resources["predictor"]
    lr_network: LigandReceptorNetwork = nichenet_resources["lr_network"]
    lr_sig: WeightedNetwork = nichenet_resources["lr_sig"]
    predictor.gene_presence(adata.var_names)

    # Run NicheNet analysis
    res = run_nichenet(
        adata,
        predictor=predictor,
        lr_network=lr_network,
        lr_sig=lr_sig,
        celltype_col=args.annotcol,
        layer="log1p",
        receiver=args.receiver,
        condition_col=args.condicol,
        condition_oi=args.condi_oi,
        condition_ref=args.condi_ref,
        sender_celltypes=args.senders,
        get_ltl=True,
        get_lfc=True,
        max_pval_adj=0.05,
        min_abs_lfc=args.minabslfc,
        expression_pct=args.minexp,
        ligands_top_n=args.nligand,
        targets_top_n=args.ntarget,
    )

    # Save results to output directory
    tmppath = f"{respath}.part"
    try:
        with open(tmppath, "wb") as f:
            pickle.dump(res, f, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmppath, respath)
    finally:
        if os.path.exists(tmppath):
            os.remove(tmppath)

    print("NicheNet analysis complete.")
