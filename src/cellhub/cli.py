import os
import typer
import subprocess

from typing import Annotated

ConfigOption = Annotated[
    str | None,
    typer.Option(
        "--configfile",
        "-c",
        help="Path to configuration file.",
        exists=True,
        file_okay=True,
        dir_okay=False,
        readable=True,
        resolve_path=True,
    ),
]
DryRunOption = Annotated[
    bool,
    typer.Option(
        "--dry",
        "-n",
        help="Perform a dry run without actual execution.",
    ),
]
NJobsOption = Annotated[
    int,
    typer.Option(
        "--njobs",
        "-j",
        help="Number of parallel jobs to run.",
        min=1,
    ),
]
executorOption = Annotated[
    str,
    typer.Option(
        "--executor",
        "-l",
        help="executor for parallel execution.",
        show_choices=True,
        case_sensitive=False,
        autocompletion=lambda: ["local", "slurm", "drmaa"],
    ),
]

app = typer.Typer(
    name="cellhub",
    help="Pipelines for single-cell transcriptomics analysis.",
    no_args_is_help=True,
)


@app.callback()
def callback() -> None:
    """Pipelines for single-cell transcriptomics analysis."""


def run_snakemake(
    flowname: str,
    executor: str,
    rulename: str,
    njobs: int,
    dry: bool,
    configfile: str | None,
):
    """Run Snakemake workflow."""
    snakefile = os.path.join(os.path.dirname(__file__), "pipelines", f"{flowname}.smk")
    cmd = [
        "snakemake",
        rulename,
        "--printshellcmds",
        "--rerun-incomplete",
    ]
    cmd.extend(["--snakefile", snakefile])
    cmd.extend(["--executor", executor])
    cmd.extend(["--cores", "all"])
    cmd.extend(["--jobs", str(njobs)])
    if configfile is not None:
        cmd.extend(["--configfile", configfile])
    if dry:
        cmd.append("--dry-run")
    if executor == "drmaa":
        drmaa_args = (
            " -A {resources.slurm_account} -p {resources.slurm_partition} "
            + "--mem={resources.mem_mb} --cpus-per-task={threads} --time={resources.time} "
            + "--output=logs/job_%j.out --error=logs/job_%j.err "
        )
        cmd.extend(["--drmaa-args", drmaa_args])
        cmd.extend(["--drmaa-log-dir", "logs"])
    subprocess.run(cmd, check=True)


@app.command()
def config(pipename: str) -> None:
    """Generate a configuration file template for the specified pipeline."""
    cmd = [
        "cp",
        os.path.join(
            os.path.dirname(__file__),
            os.path.pardir,
            os.path.pardir,
            "examples",
            f"{pipename}.yaml",
        ),
        ".",
    ]
    subprocess.run(cmd, check=True)


@app.command()
def nichenet(
    rulename: str,
    executor: executorOption = "local",
    njobs: NJobsOption = 1,
    dry: DryRunOption = False,
    configfile: ConfigOption = None,
) -> None:
    """Run the nichenet pipeline."""
    if rulename != "config" and configfile is None:
        raise typer.BadParameter("Missing configuration file for pipeline execution.")
    run_snakemake("nichenet", executor, rulename, njobs, dry, configfile)


def main() -> None:
    app()
