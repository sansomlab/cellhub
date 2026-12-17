'''
resources.py
============

Translate the ``resources:`` section of a workflow config into the ``threads``
and ``resources`` directives of the Snakemake rules.

The section holds the defaults for every job. Individual steps that need
something different are listed under ``steps``, e.g. ::

    resources:
        threads: 1
        mem_mb: 4000
        runtime: 60
        slurm_account: your_slurm_account
        slurm_partition: short
        steps:
            scrublet:
                threads: 3
                mem_mb: 50000

Any resource understood by the executor in use (see ``cellhub --help``) may be
given for a step. Both executors use the same names, for example
``slurm_partition`` and ``gres`` for a GPU job.

Code
====

'''

__all__ = ["job_resources"]

DEFAULTS = {"threads": 1, "mem_mb": 4000, "runtime": 60}

# The account and partition of the top-level section are applied to every job
# by the cellhub CLI (via --default-resources), so they are not repeated in
# the rules. A value given for an individual step takes precedence.
CLI_KEYS = ("slurm_account", "slurm_partition")


class job_resources():
    '''
    Look up the threads and resources of the workflow steps.

    Usage in a workflow::

        RES = T.job_resources(config)

        rule scrublet:
            ...
            threads: RES.threads("scrublet")
            resources: **RES.get("scrublet")

    More than one name can be given, in which case the later ones take
    precedence. This is used in the cluster workflow, in which the rules share a
    few memory settings: ``RES.get("standard", "findMarkers")``.
    '''

    def __init__(self, config):

        section = dict(config.get("resources") or {})
        self.steps = section.pop("steps", None) or {}

        for key in CLI_KEYS:
            section.pop(key, None)

        self.defaults = {**DEFAULTS, **_drop_unset(section)}

    def _merged(self, *steps):
        merged = dict(self.defaults)
        for step in steps:
            merged.update(_drop_unset(self.steps.get(step) or {}))
        return merged

    def threads(self, *steps):
        '''The number of threads for the step'''
        return int(self._merged(*steps)["threads"])

    def get(self, *steps):
        '''The resources of the step, excluding the number of threads'''
        merged = self._merged(*steps)
        merged.pop("threads")
        return merged


def _drop_unset(section):
    return {k: v for k, v in section.items() if v is not None}
