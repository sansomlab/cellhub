import os
import sys

PYTHON = sys.executable
print(f"Using Python interpreter: {PYTHON}")


RESOURCES = config["computing_resources"]


rule full:
    input:
        expand(
            os.path.join(config["outdir"], "{taskname}", "nichenet_results.pkl"),
            taskname=config["analysis"]["tasks"].keys(),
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
        url2down=lambda wc: config["download"][wc.fname],
    shell:
        """
        curl -fL --retry 3 -o {output:q}.part {params.url2down:q} >{log:q} 2>&1
        mv {output:q}.part {output:q}
        """


rule analyse:
    input:
        h5adpath=config["analysis"]["h5ad"],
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
        annotcol=config["analysis"]["annotcol"],
        condicol=config["analysis"]["condicol"],
        receiver=lambda wc: config["analysis"]["tasks"][wc.taskname]["receiver"],
        senders=lambda wc: config["analysis"]["tasks"][wc.taskname]["senders"],
        condi_oi=lambda wc: config["analysis"]["tasks"][wc.taskname]["condi_oi"],
        condi_ref=lambda wc: config["analysis"]["tasks"][wc.taskname]["condi_ref"],
        minexp=lambda wc: config["analysis"]["tasks"][wc.taskname]["minexp"],
        minabslfc=lambda wc: config["analysis"]["tasks"][wc.taskname]["minabslfc"],
        nligand=lambda wc: config["analysis"]["tasks"][wc.taskname]["nligand"],
        ntarget=lambda wc: config["analysis"]["tasks"][wc.taskname]["ntarget"],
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
