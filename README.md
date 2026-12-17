# cellhub

A scalable set of workflows for the analysis of single-cell datasets using compute clusters.

> **⚠️ WARNING: The Snakemake version of `cellhub` is in pre-release and under active
> development. Please use it with caution and report any issues by opening a GitHub issue.**

<img src="docs/images/cellhub.workflow.overview.png" width="600" />

Cellhub maps and quantifies 10x libraries, computes per-cell quality control statistics
and cell type predictions, and gathers the results in a database from which sets of cells
can be selected for downstream analysis. Integrated datasets are clustered and annotated,
with PDF reports of the markers and genesets of each cluster.

The workflows are run with [Snakemake](https://snakemake.readthedocs.io). Before version
0.1.0 cellhub was based on cgatcore: see
[Moving from the cgatcore version](#moving-from-the-cgatcore-version).

## Installation

### Python dependencies

Python 3.11 or 3.12 is required.

```bash
git clone https://github.com/sansomlab/cellhub.git
cd cellhub
uv venv --python 3.12 cellhub_venv
source cellhub_venv/bin/activate
uv pip install -e .
```

Some of the workflows need additional Python packages, which can be added with e.g.
`uv pip install -e ".[dehash]"`:

| Extra | Used by |
| --- | --- |
| `dehash` | `dehash` (GMM-Demux, pegasusio) |
| `tcr` | `tcr` (scirpy, dandelion) |
| `integration` | the integration notebook of the ifnb example |

These have their own requirements and may not all be compatible with each other. If there
is a conflict install them in a separate environment.

### R dependencies

```bash
Rscript src/cellhub/R/install.packages.R
R CMD INSTALL src/cellhub/R/cellhub
```

### Other software

Depending on the workflows that are used: cellranger, CellBender, samtools, velocyto, demuxEM,
apptainer (with the souporcell and dandelion containers) and a LaTeX distribution with
`pdflatex` (for the reports of the `cluster` workflow).

## Usage

```bash
cellhub <workflow> <task> [options] [-- snakemake options]
```

`<task>` is either `config` (write out a template configuration file), `full` (run the
complete workflow), or the name of an additional target or rule.

| Workflow | Description | Additional targets |
| --- | --- | --- |
| `reference` | Build custom GEX and V(D)J references for Cell Ranger | |
| `cellranger` | Map and quantify GEX, ADT and V(D)J libraries with Cell Ranger | `useCounts` |
| `emptydrops` | Identify cells with emptyDrops from the unfiltered counts | |
| `ambient_rna` | Profile the ambient RNA of each library and compare the libraries | |
| `cellbender` | Remove ambient counts with CellBender | `useCounts` |
| `filter_cells` | Extract the cells called by one method from the counts of another | `useCounts` |
| `velocyto` | Quantify spliced and unspliced reads with velocyto | |
| `cell_qc` | Compute per-cell QC metrics and scrublet doublet scores | |
| `singleR` | Predict cell identities with SingleR | |
| `dehash` | Demultiplex hashed libraries with GMM-Demux (or demuxEM) | `demuxemAPI` |
| `souporcell` | Demultiplex libraries by genotype with souporcell | |
| `tcr` | Annotate TCR contigs with scirpy and dandelion | |
| `annotation` | Retrieve the Ensembl and KEGG annotations (needs internet access) | |
| `celldb` | Build the cell database from the per-cell tables on the API | |
| `fetch_cells` | Fetch a selected set of cells into a single anndata object | |
| `adt_norm` | Normalise ADT counts (DSB, median-based and CLR) | |
| `cluster` | Cluster an integrated dataset and report markers and genesets | `markers`, `genesets`, `plots`, `report` |

The inputs and outputs are described at the top of each workflow file, in
`src/cellhub/workflow`.

### Running a workflow

Each workflow is driven by a configuration file, named `<workflow>.yaml`, in the directory
from which the command is run. For example:

```bash
# 1. Move to the directory in which the workflow should run
cd /path/to/cellhub

# 2. Write out the template configuration file (creates ./cell_qc.yaml)
cellhub cell_qc config

# 3. Edit ./cell_qc.yaml to set the parameters for the run

# 4. Check which jobs will be run
cellhub cell_qc full --dry

# 5. Run the workflow, with up to 20 jobs at the same time
cellhub cell_qc full --jobs 20
```

A typical analysis runs the workflows in this order:

```bash
# in the cellhub directory
cellhub cellranger full --jobs 20
cellhub cellranger useCounts        # sets the counts to use for the steps below
cellhub cell_qc full --jobs 20
cellhub singleR full --jobs 20
cellhub annotation full             # on a machine with internet access
cellhub celldb full

# in a directory for the analysis
cellhub fetch_cells full            # then integrate the data, e.g. in a notebook

# in a directory for the clustering
cellhub cluster full --jobs 50
```

### Options

| Option | Description | Default |
| --- | --- | --- |
| `--jobs` | Number of jobs submitted in parallel | `1` |
| `--dry` | Perform a dry run: display the jobs without running them | off |
| `--executor` | How the jobs are submitted to Slurm: `slurm-drmaa` (through DRMAA) or `slurm` (with `sbatch`) | `slurm-drmaa` |
| `--local` | Run the jobs on the current machine instead of submitting them to Slurm | off |
| `--cores` | Number of cores to use on the current machine. This does not limit the jobs submitted to Slurm | all |
| `-v`, `--version` | Print the installed version and exit | |

Anything after `--` is passed to Snakemake. For example, if a run was killed the directory
may need to be unlocked with `cellhub cell_qc full -- --unlock`.

### Job submission

Jobs are submitted to Slurm through DRMAA by default, with
[snakemake-executor-plugin-slurm-drmaa](https://github.com/kir-rescomp/snakemake-executor-plugin-slurm-drmaa).
This needs the `slurm-drmaa` library. If it is not in a standard location, give its path:

```bash
export DRMAA_LIBRARY_PATH=/path/to/libdrmaa.so
```

Where the library is not available, use the Snakemake Slurm plugin instead:

```bash
cellhub cell_qc full --jobs 20 --executor slurm
```

The configuration files are the same for both. A run that was started with one can be
continued with the other.

The output of each job is written to `logs/<rule>/<Slurm job ID>.log` with DRMAA, and to
`.snakemake/slurm_logs` with `--executor slurm`.

### Compute resources

The resources are set at the end of each configuration file. The values at the top apply to
every job, and steps with other needs are listed under `steps`:

```yaml
resources:
  threads: 1
  mem_mb: 16000        # total memory of the job
  runtime: 120         # minutes
  slurm_account: your_slurm_account
  slurm_partition: short
  steps:
    scrublet:
      threads: 3
      mem_mb: 50000
```

Other resources can also be given for a step, for example a different `slurm_partition`, or
`gres` for a GPU job. The names are those of the Snakemake Slurm plugin, and the
[DRMAA plugin](https://github.com/kir-rescomp/snakemake-executor-plugin-slurm-drmaa#resources)
lists the ones that it supports.

A valid `slurm_account` is required, unless `--local` is used. It is pre-filled with your
default Slurm account when the template is written, where this can be determined. The
accounts available to you are listed by
`sacctmgr -nP show assoc user=$USER format=Account`.

## Moving from the cgatcore version

| cgatcore version | Snakemake version |
| --- | --- |
| `cellhub cell_qc config` | `cellhub cell_qc config` |
| `pipeline_cell_qc.yml` | `cell_qc.yaml` |
| `cellhub cell_qc make full -v5 -p20` | `cellhub cell_qc full --jobs 20` |
| `cellhub cell_qc make full --local` | `cellhub cell_qc full --local` |
| `cellhub cell_qc show full` | `cellhub cell_qc full --dry` |
| `cellhub cellranger make useCounts` | `cellhub cellranger useCounts` |

- The parameters have kept their names, so settings can be copied across. The `resources`
  section is new, and memory and thread settings from elsewhere in the files have moved to
  it. Parameters that had no effect have been removed.
- The locations of the results, the layout of the `api` folder and the columns of the cell
  database have not changed. Results from the cgatcore version on the API can be used by
  the Snakemake workflows.
- Existing cellranger runs are recognised by their `.sentinel` files. Run
  `cellhub cellranger full --dry` first to check that no libraries would be mapped again.
- Unlike cgatcore, Snakemake also runs a step again if its parameters have changed.

## Development

```bash
uv pip install -e ".[dev]"
pytest
```

The tests include a dry-run of every workflow.
