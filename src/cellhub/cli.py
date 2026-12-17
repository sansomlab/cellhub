"""Command line interface of cellhub.

A thin wrapper around Snakemake that locates the packaged workflow files, checks
the workflow config and submits the jobs to Slurm, through DRMAA or directly.
"""

import getpass
import os
import shutil
import subprocess
import sys

from argparse import ArgumentParser as AP
from ctypes.util import find_library
from importlib.resources import files
from pathlib import Path

import yaml

from rich_argparse import RawDescriptionRichHelpFormatter

from cellhub import __version__

RED = "\033[91m"
GREEN = "\033[92m"
YELLOW = "\033[93m"
RESET = "\033[0m"

PLACEHOLDER_ACCOUNT = "your_slurm_account"
DEFAULT_PARTITION = "short"

# How the jobs are submitted to Slurm. Both executors read the same resource
# names, so the workflows and their configs are the same for either of them.
#   "slurm-drmaa" - through the DRMAA library (snakemake-executor-plugin-slurm-drmaa)
#   "slurm"       - with sbatch (snakemake-executor-plugin-slurm)
EXECUTORS = ("slurm-drmaa", "slurm")
DEFAULT_EXECUTOR = "slurm-drmaa"
DRMAA_LOG_DIR = "logs"

# Single source of truth for available workflows.
# The keys are the .smk filenames (without extension) in cellhub/workflow/.
# name -> (one-line summary, [additional targets])
WORKFLOWS = {
    "reference": (
        "Build custom GEX and V(D)J references for Cell Ranger.",
        [],
    ),
    "cellranger": (
        "Map and quantify GEX, ADT and V(D)J libraries with Cell Ranger.",
        ["useCounts"],
    ),
    "emptydrops": (
        "Identify cells with emptyDrops from the unfiltered counts.",
        [],
    ),
    "ambient_rna": (
        "Profile the ambient RNA of each library and compare the libraries.",
        [],
    ),
    "cellbender": (
        "Remove ambient counts with CellBender.",
        ["useCounts"],
    ),
    "filter_cells": (
        "Extract the cells called by one method from the counts of another.",
        ["useCounts"],
    ),
    "velocyto": (
        "Quantify spliced and unspliced reads with velocyto.",
        [],
    ),
    "cell_qc": (
        "Compute per-cell QC metrics and scrublet doublet scores.",
        [],
    ),
    "singleR": (
        "Predict cell identities with SingleR.",
        [],
    ),
    "dehash": (
        "Demultiplex hashed libraries with GMM-Demux (or demuxEM).",
        ["demuxemAPI"],
    ),
    "souporcell": (
        "Demultiplex libraries by genotype with souporcell.",
        [],
    ),
    "tcr": (
        "Annotate TCR contigs with scirpy and dandelion.",
        [],
    ),
    "annotation": (
        "Retrieve the Ensembl and KEGG annotations (needs internet access).",
        [],
    ),
    "celldb": (
        "Build the cell database from the per-cell tables on the API.",
        [],
    ),
    "fetch_cells": (
        "Fetch a selected set of cells into a single anndata object.",
        [],
    ),
    "adt_norm": (
        "Normalise ADT counts (DSB, median-based and CLR).",
        [],
    ),
    "cluster": (
        "Cluster an integrated dataset and report markers and genesets.",
        ["markers", "genesets", "plots", "report"],
    ),
}


def workflows_help():
    """Render a compact workflow catalogue for the --help epilog."""
    width = max(len(name) for name in WORKFLOWS)
    lines = ["[bold]Available workflows:[/]", ""]
    for name, (summary, targets) in WORKFLOWS.items():
        lines.append(f"  [bold cyan]{name:<{width}}[/]  {summary}")
        if targets:
            lines.append(f"  {'':<{width}}  Additional targets: {', '.join(targets)}")
    lines.append("")
    lines.append("Run a workflow with:  [bold]cellhub <workflow> <task>[/]")
    lines.append("  <task> is one of: config | full | <rulename>")
    lines.append("")
    lines.append("Arguments after [bold]--[/] are passed to Snakemake, e.g.")
    lines.append("  cellhub cell_qc full -- --unlock")
    return "\n".join(lines)


def welcome_message():
    width = 68

    print()
    print("=" * width)
    print(f"Welcome to cellhub (v{__version__})!".center(width))
    print("Snakemake workflows for single-cell analysis.".center(width))
    print("=" * width)
    print(flush=True)


def _sacctmgr(*args):
    """Run sacctmgr and return its stdout lines, or None if unavailable/failed."""
    if shutil.which("sacctmgr") is None:
        return None
    try:
        result = subprocess.run(
            ["sacctmgr", "-nP", *args],
            capture_output=True,
            text=True,
            timeout=15,
        )
    except (subprocess.SubprocessError, OSError):
        return None
    if result.returncode != 0:
        return None
    return [line.strip() for line in result.stdout.splitlines() if line.strip()]


def get_default_slurm_account():
    """Return the user's default Slurm account, or None if undeterminable."""
    lines = _sacctmgr("show", "user", getpass.getuser(), "format=DefaultAccount")
    return lines[0] if lines else None


def get_valid_slurm_accounts():
    """Return the accounts the user is associated with, or None if undeterminable."""
    lines = _sacctmgr("show", "assoc", f"user={getpass.getuser()}", "format=Account")
    return {line.lower() for line in lines} if lines else None


def _error(message, hint=None):
    print(f"{RED}[ERROR] {message}{RESET}")
    if hint:
        print(f"{YELLOW}[HINT] {hint}{RESET}")
    raise SystemExit(1)


def _account_error(message):
    default_account = get_default_slurm_account()
    if default_account:
        hint = (
            f"Your default Slurm account appears to be '{default_account}'. Set "
            f"'resources.slurm_account' in the workflow config accordingly."
        )
    else:
        hint = (
            "To list the Slurm accounts available to you, run:\n"
            "           sacctmgr -nP show assoc user=$USER format=Account"
        )
    _error(message, hint)


def load_config(workflow):
    """Read ./<workflow>.yaml, or stop with an informative message."""
    config_path = Path.cwd().joinpath(f"{workflow}.yaml")
    if not config_path.exists():
        legacy = Path.cwd().joinpath(f"pipeline_{workflow}.yml")
        hint = f"Run 'cellhub {workflow} config' to create it."
        if legacy.exists():
            hint += (
                f" The settings in '{legacy.name}' (cgatcore version) need to be"
                f" copied across by hand, as some of the keys have changed."
            )
        _error(
            f"Config file '{config_path.name}' not found in the current directory.",
            hint,
        )

    with config_path.open() as fh:
        return yaml.safe_load(fh) or {}


def validate_slurm(workflow, config):
    """Check the Slurm account before Snakemake is invoked.

    Failures therefore surface here rather than inside a verbose
    Snakemake/Slurm traceback. Returns (account, partition).
    """
    config_name = f"{workflow}.yaml"
    resources = config.get("resources") or {}
    account = str(resources.get("slurm_account") or "").strip()
    partition = str(resources.get("slurm_partition") or DEFAULT_PARTITION).strip()

    if not account:
        _account_error(
            f"No Slurm account set under 'resources.slurm_account' in {config_name}."
        )

    if account == PLACEHOLDER_ACCOUNT:
        _account_error(
            f"'resources.slurm_account' in {config_name} is still the template "
            f"placeholder '{account}'. Assign a valid Slurm account."
        )

    valid_accounts = get_valid_slurm_accounts()
    if valid_accounts is not None and account.lower() not in valid_accounts:
        _account_error(
            f"Slurm account '{account}' in {config_name} is not one of "
            f"your associated accounts ({', '.join(sorted(valid_accounts))})."
        )

    print(
        f"{GREEN}[INFO] Config validated: Slurm account '{account}', "
        f"partition '{partition}'.{RESET}"
    )
    return account, partition


def check_drmaa_library():
    """Check that the DRMAA library can be found before Snakemake is invoked."""
    path = os.environ.get("DRMAA_LIBRARY_PATH")
    if path and not Path(path).is_file():
        message = f"DRMAA_LIBRARY_PATH is set to '{path}', which does not exist."
    elif not path and find_library("drmaa") is None:
        message = "The DRMAA library was not found."
    else:
        return
    _error(
        message,
        "Set DRMAA_LIBRARY_PATH to the location of libdrmaa.so, or use"
        " '--executor slurm' to submit the jobs without DRMAA.",
    )


def copy_config_file(workflow):
    """Write the config template of the workflow to the current directory."""
    # config files are named config_<workflow>.yaml in the package
    src = files("cellhub").joinpath("configfiles", f"config_{workflow}.yaml")
    dst = Path.cwd().joinpath(f"{workflow}.yaml")

    if dst.exists():
        _error(f"The config file '{dst.name}' already exists.")

    text = src.read_text()
    # Pre-fill the user's default Slurm account where it can be determined.
    default_account = get_default_slurm_account()
    if default_account:
        text = text.replace(
            f"slurm_account: {PLACEHOLDER_ACCOUNT}",
            f"slurm_account: {default_account}",
            1,
        )
    dst.write_text(text)
    print(f"[INFO] Created '{dst.name}' in the current directory.")
    if default_account:
        print(
            f"[INFO] Set 'resources.slurm_account' to your default Slurm account "
            f"'{default_account}'; edit {dst.name} to use a different one."
        )


def remove_broken_links(endpoint="api"):
    """Remove the links on the API for which the file has been deleted.

    Snakemake can not process these. The manifest of the dataset is also removed, so
    that the files are made and registered again when the dataset is needed.
    """
    broken = [
        path
        for path in Path(endpoint).glob("*/**/*")
        if path.is_symlink() and not path.exists()
    ]
    for path in broken:
        path.unlink(missing_ok=True)
        path.with_name("manifest.yml").unlink(missing_ok=True)
    if broken:
        print(
            f"{YELLOW}[WARNING] Removed {len(broken)} links from '{endpoint}' as the"
            f" files no longer exist, e.g. {broken[0]}{RESET}"
        )


def snakemake_command(
    workflow, task, cores, jobs, dry_run, slurm, extra, executor=DEFAULT_EXECUTOR
):
    """Build the Snakemake command. slurm is (account, partition), or None to
    run the jobs on the current machine. executor is one of EXECUTORS."""
    cmd = [
        # The interpreter is given explicitly so that the Snakemake of the
        # cellhub environment is always the one that runs.
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(files("cellhub").joinpath("workflow", f"{workflow}.smk")),
        "--configfile",
        str(Path.cwd().joinpath(f"{workflow}.yaml")),
        "--rerun-incomplete",
        "-p",
    ]

    if slurm is None:
        cmd.extend(["--cores", str(cores or "all")])
    else:
        account, partition = slurm
        # --cores is not passed on, because Snakemake also uses it to limit the
        # threads of the submitted jobs: these would then get fewer CPUs than
        # requested in the config if the current machine has fewer cores.
        if cores:
            cmd.extend(["--local-cores", str(cores)])
        cmd.extend(["--executor", executor, "--jobs", str(jobs)])
        if executor == "slurm-drmaa":
            cmd.extend(["--slurm-drmaa-log-dir", DRMAA_LOG_DIR])
        cmd.extend(
            [
                # The account and partition are supplied as default resources,
                # which applies them to every submitted job. The values are
                # quoted because Snakemake evaluates default resources as
                # Python expressions; an unquoted account name could otherwise
                # resolve to a builtin or a number.
                "--default-resources",
                f"slurm_account={account!r}",
                f"slurm_partition={partition!r}",
            ]
        )

    if dry_run:
        cmd.append("--dry-run")

    cmd.extend(extra)
    # "--" closes the options that accept several values.
    cmd.extend(["--", task])
    return cmd


def build_parser():
    p = AP(
        prog="cellhub",
        usage="%(prog)s workflow task [options] [-- snakemake options]",
        description="Snakemake workflows for single-cell analysis.",
        epilog=workflows_help(),
        formatter_class=RawDescriptionRichHelpFormatter,
    )
    p.add_argument(
        "workflow",
        choices=WORKFLOWS.keys(),
        metavar="workflow",
        help="The workflow to run (see the list below).",
    )
    p.add_argument("task", help="The task to run: config, full or the name of a rule.")
    p.add_argument("--dry", action="store_true", help="Perform a dry run only.")
    p.add_argument(
        "--cores",
        type=int,
        help="Number of cores to use on the current machine. This does not limit "
        "the jobs submitted to Slurm.",
    )
    p.add_argument("--jobs", default="1", help="Number of parallel jobs to run.")
    p.add_argument(
        "--executor",
        choices=EXECUTORS,
        default=DEFAULT_EXECUTOR,
        help="How to submit the jobs to Slurm: through DRMAA (slurm-drmaa) or "
        "directly with sbatch (slurm). Default: %(default)s.",
    )
    p.add_argument(
        "--local",
        action="store_true",
        help="Run the jobs on the current machine instead of submitting to Slurm.",
    )
    p.add_argument(
        "-v", "--version", action="version", version=f"%(prog)s {__version__}"
    )
    return p


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)

    # Everything after "--" is for Snakemake.
    extra = []
    if "--" in argv:
        split = argv.index("--")
        argv, extra = argv[:split], argv[split + 1 :]

    args = build_parser().parse_args(argv)
    welcome_message()

    if args.task == "config":
        copy_config_file(args.workflow)
        return

    config = load_config(args.workflow)
    slurm = None if args.local else validate_slurm(args.workflow, config)
    if slurm and args.executor == "slurm-drmaa" and not args.dry:
        check_drmaa_library()

    remove_broken_links()

    cmd = snakemake_command(
        args.workflow,
        args.task,
        args.cores,
        args.jobs,
        args.dry,
        slurm,
        extra,
        args.executor,
    )
    print("Running command:", " ".join(cmd), flush=True)

    result = subprocess.run(cmd)
    if result.returncode != 0:
        print(
            f"{RED}[ERROR] Snakemake did not complete (exit code "
            f"{result.returncode}); see the messages above.{RESET}"
        )
        raise SystemExit(result.returncode)

    print(f"{GREEN}Completed successfully!{RESET}")


if __name__ == "__main__":
    main()
