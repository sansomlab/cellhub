"""Tests of the command line interface"""

import os
from importlib.resources import files

import pytest
import yaml

from cellhub import cli


def test_files_for_every_workflow():
    for name in cli.WORKFLOWS:
        assert files("cellhub").joinpath("workflow", f"{name}.smk").is_file()
        assert files("cellhub").joinpath("configfiles", f"config_{name}.yaml").is_file()


def test_config(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "get_default_slurm_account", lambda: "kir.prj")
    cli.main(["cell_qc", "config"])
    with open("cell_qc.yaml") as handle:
        assert yaml.safe_load(handle)["resources"]["slurm_account"] == "kir.prj"
    # an existing config is not overwritten
    with pytest.raises(SystemExit):
        cli.main(["cell_qc", "config"])


def test_missing_config(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "pipeline_cell_qc.yml").touch()
    with pytest.raises(SystemExit):
        cli.main(["cell_qc", "full"])
    out = capsys.readouterr().out
    assert "cellhub cell_qc config" in out and "pipeline_cell_qc.yml" in out


@pytest.mark.parametrize("account", [None, "", cli.PLACEHOLDER_ACCOUNT, "other.prj"])
def test_invalid_account(account, monkeypatch):
    monkeypatch.setattr(cli, "get_valid_slurm_accounts", lambda: {"kir.prj"})
    monkeypatch.setattr(cli, "get_default_slurm_account", lambda: None)
    with pytest.raises(SystemExit):
        cli.validate_slurm("cell_qc", {"resources": {"slurm_account": account}})


@pytest.mark.parametrize("executor", cli.EXECUTORS)
def test_slurm_command(executor):
    cmd = cli.snakemake_command(
        "cell_qc", "full", None, 10, False, ("kir.prj", "short"), ["--unlock"], executor
    )
    text = " ".join(cmd)
    assert cmd[cmd.index("--executor") + 1] == executor
    assert ("--slurm-drmaa-log-dir" in cmd) == (executor == "slurm-drmaa")
    assert "slurm_account='kir.prj' slurm_partition='short'" in text
    assert "--jobs 10" in text
    # --cores would limit the threads of the submitted jobs
    assert "--cores" not in cmd
    assert cmd[-3:] == ["--unlock", "--", "full"]


def test_drmaa_library(tmp_path, monkeypatch, capsys):
    library = tmp_path / "libdrmaa.so"
    monkeypatch.setattr(cli, "find_library", lambda name: None)
    monkeypatch.delenv("DRMAA_LIBRARY_PATH", raising=False)
    with pytest.raises(SystemExit):
        cli.check_drmaa_library()
    monkeypatch.setenv("DRMAA_LIBRARY_PATH", str(library))
    with pytest.raises(SystemExit):
        cli.check_drmaa_library()
    assert capsys.readouterr().out.count("--executor slurm") == 2
    library.touch()
    cli.check_drmaa_library()


@pytest.mark.parametrize("executor", cli.EXECUTORS)
def test_dry_run_with_executor(executor, tmp_path, monkeypatch):
    """Snakemake accepts the options of each executor."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "get_default_slurm_account", lambda: "kir.prj")
    monkeypatch.setattr(cli, "get_valid_slurm_accounts", lambda: {"kir.prj"})
    cli.main(["annotation", "config"])
    # raises SystemExit if Snakemake fails
    cli.main(["annotation", "full", "--dry", "--executor", executor])


def test_local_command():
    cmd = cli.snakemake_command("cell_qc", "full", 4, 1, True, None, [])
    assert "--executor" not in cmd
    assert cmd[cmd.index("--cores") + 1] == "4"
    assert "--dry-run" in cmd


def test_remove_broken_links(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    os.makedirs("api/a/one")
    os.makedirs("api/a/two")
    (tmp_path / "data").touch()
    os.symlink("../../../data", "api/a/one/file")
    os.symlink("../../../deleted", "api/a/two/file")
    (tmp_path / "api/a/one/manifest.yml").touch()
    (tmp_path / "api/a/two/manifest.yml").touch()

    cli.remove_broken_links()

    assert sorted(os.listdir("api/a/one")) == ["file", "manifest.yml"]
    assert os.listdir("api/a/two") == []
