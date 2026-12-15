import os
import sys

PYTHON = sys.executable
print(f"Using Python interpreter: {PYTHON}")

PARDIR = os.path.pardir
PROJECT_DIR = os.path.join(workflow.basedir, PARDIR, PARDIR, PARDIR)


RESOURCES = config["computing_resources"]

DCFG = config["download"]
ACFG = config["analysis"]


rule full:
    input:
        expand(
            os.path.join(config["outdir"], "{taskname}", "nichenet_results.pkl"),
            taskname=ACFG["tasks"].keys(),
        ),
    localrule: True


SPC = DCFG["species"]


rule download_resources:
    output:
        os.path.join(config["outdir"], f"nichenet_{SPC}.pkl"),
        os.path.join(config["outdir"], f"geneinfo_alias_{SPC}.csv"),
    log:
        os.path.join(config["outdir"], "nichenet_download.log"),
    localrule: False
    resources:
        **RESOURCES,
    params:
        outdir=config["outdir"],
        species=DCFG["species"],
        redownload_cmd="--redownload" if DCFG.get("redownload", False) else "",
    shell:
        """
        {PYTHON:q} -m cellhub.core.nichenet_download \
            {params.outdir} \
            --species {params.species} \
            {params.redownload_cmd} \
            >{log} 2>&1
        """


rule analyse_nichenet:
    input:
        h5adpath=os.path.join(ACFG["h5ad"]),
        pkl=ACFG.get("pkl", os.path.join(config["outdir"], f"nichenet_{SPC}.pkl")),
        als=ACFG.get("als", os.path.join(config["outdir"], f"geneinfo_alias_{SPC}.csv")),
    output:
        os.path.join(config["outdir"], "{taskname}", "nichenet_results.pkl"),
    log:
        os.path.join(config["outdir"], "{taskname}", "nichenet_analysis.log"),
    localrule: False
    resources:
        **RESOURCES,
    params:
        outdir=os.path.join(config["outdir"], "{taskname}"),
        taskname="{taskname}",
        annotcol=ACFG["annotcol"],
        condicol=ACFG["condicol"],
        receiver=lambda wc: ACFG["tasks"][wc.taskname]["receiver"],
        senders=lambda wc: ACFG["tasks"][wc.taskname]["senders"],
        condi_oi=lambda wc: ACFG["tasks"][wc.taskname]["condi_oi"],
        condi_ref=lambda wc: ACFG["tasks"][wc.taskname]["condi_ref"],
        minexp=lambda wc: ACFG["tasks"][wc.taskname]["minexp"],
        minabslfc=lambda wc: ACFG["tasks"][wc.taskname]["minabslfc"],
        nligand=lambda wc: ACFG["tasks"][wc.taskname]["nligand"],
        ntarget=lambda wc: ACFG["tasks"][wc.taskname]["ntarget"],
    shell:
        """
        {PYTHON:q} -m cellhub.core.nichenet_analysis \
            {input.h5adpath} \
            {params.outdir} \
            --pklpath {input.pkl} \
            --alspath {input.als} \
            --annotcol {params.annotcol} \
            --condicol {params.condicol} \
            --condi-oi {params.condi_oi} \
            --condi-ref {params.condi_ref} \
            --receiver {params.receiver} \
            --senders {params.senders} \
            --minexp {params.minexp} \
            --minabslfc {params.minabslfc} \
            --nligand {params.nligand} \
            --ntarget {params.ntarget} \
            >{log} 2>&1
        """
