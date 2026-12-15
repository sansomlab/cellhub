import os
import sys

PYTHON = sys.executable
print(f"Using Python interpreter: {PYTHON}")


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


rule download:
    output:
        os.path.join(config["outdir"], "download", "{fname}"),
    log:
        os.path.join(config["outdir"], "download", "{fname}.log"),
    wildcard_constraints:
        fname=r"[^/]+\.(pkl|csv)",
    localrule: True
    params:
        url2down=lambda wc: DCFG["tasks"][wc.fname],
    shell:
        """
        curl -fL --retry 3 -o {output:q}.part {params.url2down:q} >{log:q} 2>&1
        mv {output:q}.part {output:q}
        """


rule analyse:
    input:
        h5adpath=ACFG["h5ad"],
        pkl=os.path.join(config["outdir"], "download", "nichenet_database.pkl"),
        als=os.path.join(config["outdir"], "download", "nichenet_genealias.csv"),
    output:
        os.path.join(config["outdir"], "{taskname}", "nichenet_results.pkl"),
    log:
        os.path.join(config["outdir"], "{taskname}", "nichenet_analysis.log"),
    wildcard_constraints:
        taskname=r"[^/]+",
    localrule: False
    resources:
        **RESOURCES,
    params:
        outdir=os.path.join(config["outdir"], "{taskname}"),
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
            {input.h5adpath:q} \
            {params.outdir:q} \
            --pklpath {input.pkl:q} \
            --alspath {input.als:q} \
            --annotcol {params.annotcol:q} \
            --condicol {params.condicol:q} \
            --condi-oi {params.condi_oi:q} \
            --condi-ref {params.condi_ref:q} \
            --receiver {params.receiver:q} \
            --senders {params.senders:q} \
            --minexp {params.minexp} \
            --minabslfc {params.minabslfc} \
            --nligand {params.nligand} \
            --ntarget {params.ntarget} \
            >{log:q} 2>&1
        """
