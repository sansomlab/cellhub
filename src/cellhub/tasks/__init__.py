'''
tasks
=====

Helper functions and classes used by the cellhub workflows.

Core components (available directly from ``cellhub.tasks``):

* :mod:`cellhub.tasks.paths` - locations of the packaged scripts
* :mod:`cellhub.tasks.resources` - Slurm/Snakemake resources for each rule
* :mod:`cellhub.tasks.api` - registration of outputs on the cellhub API
* :mod:`cellhub.tasks.tables` - table concatenation and config helpers

Workflow-specific components:

* :mod:`cellhub.tasks.samples` - sample and library tables (cellranger)
* :mod:`cellhub.tasks.celldb` - the cell database (celldb)
* :mod:`cellhub.tasks.cluster`, :mod:`cellhub.tasks.report` - cluster reports
* :mod:`cellhub.tasks.cellxgene`, :mod:`cellhub.tasks.h5` - file conversion
'''

from cellhub.tasks.api import *
from cellhub.tasks.paths import *
from cellhub.tasks.resources import *
from cellhub.tasks.tables import *
