"""Tests of the helper functions"""

import gzip
import os
import sqlite3

import pytest

import cellhub.tasks as T
from cellhub.tasks import celldb


def write(path, text):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt") as out:
        out.write(text)


@pytest.fixture(autouse=True)
def run_dir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def test_job_resources():
    res = T.job_resources(
        {
            "resources": {
                "mem_mb": 8000,
                "slurm_account": "a",
                "slurm_partition": "short",
                "steps": {
                    "big": {"threads": 8, "mem_mb": 64000},
                    "gpu": {"slurm_partition": "gpu_short", "gres": "gpu:1"},
                },
            }
        }
    )
    assert res.threads() == 1 and res.threads("big") == 8
    assert res.get("other") == {"mem_mb": 8000, "runtime": 60}
    assert res.get("big", "gpu") == {
        "mem_mb": 64000,
        "runtime": 60,
        "slurm_partition": "gpu_short",
        "gres": "gpu:1",
    }


def test_split_list():
    assert T.split_list("a, b,c ") == ["a", "b", "c"]
    assert T.split_list(0.5) == ["0.5"]
    assert T.split_list([1, 2]) == ["1", "2"]
    assert T.split_list(None) == T.split_list("none") == T.split_list(False) == []


def test_find_ids():
    for x in ["b", "a"]:
        write(f"api/counts/{x}/mtx/matrix.mtx.gz", "")
    assert T.find_ids("api/counts/*/mtx/matrix.mtx.gz") == ["a", "b"]


def test_concatenate_tables():
    write("a.csv", "x,y\n1,2\n")
    write("b.csv", 'y,z\n3,"q"\n')
    T.concatenate_tables(["a.csv", "b.csv"], ["A", "B"], "out/m.tsv.gz", sep=",")
    with gzip.open("out/m.tsv.gz", "rt") as handle:
        assert handle.read() == 'library_id\tx\ty\tz\nA\t1\t2\t\nB\t\t3\t"q"\n'


def test_api_registration():
    for f in T.MTX_FILES:
        write(f"data/{f}", "x")
    T.register_mtx("cell_qc", "lib", "data")
    folder = "api/cell.qc/counts/filtered/lib/mtx"
    assert sorted(os.listdir(folder)) == sorted(T.MTX_FILES + ["manifest.yml"])
    assert os.path.samefile(f"{folder}/matrix.mtx.gz", "data/matrix.mtx.gz")


def test_use_counts():
    os.makedirs("api/cellranger/counts")
    T.use_counts("cellranger")
    T.use_counts("cellranger")
    assert os.readlink("api/counts") == "cellranger/counts"
    with pytest.raises(ValueError, match="already been registered"):
        T.use_counts("cellbender")


@pytest.fixture
def database():
    write("samples.tsv", "sample_id\tlibrary_id\tage-group\ns1\tA\told\ns2\tB\tyoung\n")
    for x in "AB":
        rows = "".join(f"{b}-1\t{x}\t{n}\tTRUE\n" for b, n in [("AA", 100), ("CC", 900)])
        write(f"qc/{x}.tsv.gz", "barcode\tlibrary_id\tngenes\tpass\n" + rows)
    celldb.build(
        [
            {"name": "sample", "path": "samples.tsv"},
            {"name": "qc", "path": "qc", "glob": "*.tsv.gz"},
        ],
        "CREATE VIEW final AS SELECT s.*, qc.* FROM qc LEFT JOIN sample s USING (library_id);",
        "csvdb",
    )
    return "csvdb"


def test_celldb(database):
    con = sqlite3.connect(database)
    columns = [x[1] for x in con.execute("PRAGMA table_info(qc)")]
    assert columns == ["filename", "barcode", "library_id", "ngenes", "pass"]
    assert con.execute("SELECT filename FROM qc LIMIT 1").fetchone() == ("A",)
    # spaces and hyphens in the names of columns are replaced
    assert con.execute("SELECT DISTINCT age_group FROM final").fetchall() == [
        ("old",),
        ("young",),
    ]
    indexes = {x[0] for x in con.execute("SELECT name FROM sqlite_master WHERE type='index'")}
    assert {"qc_cell_id", "qc_library_id", "sample_sample_id"} <= indexes


def test_celldb_invalid_view(database):
    """A failed build does not replace the database"""
    with pytest.raises(sqlite3.OperationalError):
        celldb.build(
            [{"name": "sample", "path": "samples.tsv"}],
            "CREATE VIEW final AS SELECT * FROM missing;",
            database,
        )
    assert sqlite3.connect(database).execute("SELECT count(*) FROM final").fetchone() == (4,)


def test_fetch(database):
    query = "select * from final where ngenes > 200"
    assert celldb.fetch(database, query, "cells.tsv.gz") == 2
    with gzip.open("cells.tsv.gz", "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
    assert header[:3] == ["sample_id", "library_id", "age_group"]

    # strings can be quoted in the query, and the draw is reproducible
    query = "select * from final where age_group = 'old'"
    assert celldb.fetch(database, query, "one.tsv", sample=1) == 1
    celldb.fetch(database, query, "two.tsv", sample=1)
    assert gzip.open("one.tsv").read() == gzip.open("two.tsv").read()

    with pytest.raises(ValueError, match="No cells"):
        celldb.fetch(database, "select * from final where ngenes > 1e6", "none.tsv.gz")
