"""
celldb.py
=========

Helper functions for the celldb and fetch_cells workflows. The cell database is
a sqlite database.

Code
====

"""

import csv
import glob
import gzip
import os
import random
import re
import sqlite3
import tempfile

import pandas as pd

from cellhub.tasks.tables import concatenate_tables

# Indexes are made for these sets of columns, when they are present in a table.
INDEXES = {
    "cell_id": ["library_id", "barcode"],
    "library_id": ["library_id"],
    "sample_id": ["sample_id"],
}


def table_files(table):
    '''
    Return the sorted list of files for a table of the config. The path is either
    a single file, or a directory that is searched with the "glob" of the table.
    '''

    path = table["path"]

    if not os.path.isdir(path):
        return [path]

    hits = sorted(glob.glob(os.path.join(path, table.get("glob", "*.tsv.gz"))))

    if not hits:
        raise ValueError(f"No tables found for '{table['name']}' in: {path}")

    return hits


def sanitise(name):
    '''
    Replace the characters that are not allowed in a table name.
    '''
    if name[0].isdigit():
        name = "_" + name
    return re.sub(r"[-(),\[\].:]", "_", name)


def _read(path):
    '''
    Read a tsv file that may have comment lines at the start. In the column names
    spaces and hyphens are replaced by underscores.
    '''
    opener = gzip.open if path.endswith(".gz") else open

    ncomments = 0
    with opener(path, "rt") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            ncomments += 1

    # low_memory=False: infer the type from the whole of a column
    table = pd.read_csv(path, sep="\t", skiprows=ncomments, index_col=False,
                        low_memory=False)
    table.columns = [re.sub(r"[ -]", "_", x) for x in table.columns]

    return table


def load(connection, table):
    '''
    Load a table of the config into the database.

    If the path of the table is a directory the tables that it contains are
    concatenated. The name of each file is recorded in the "filename" column.

    Returns the name of the table and the number of rows.
    '''

    name = sanitise(table["name"])
    files = table_files(table)

    if os.path.isdir(table["path"]):

        suffix = table.get("glob", "*.tsv.gz").split("*")[-1]

        with tempfile.TemporaryDirectory() as tmp:
            merged = os.path.join(tmp, "merged.tsv")
            concatenate_tables(
                files,
                [os.path.basename(x)[:-len(suffix) or None] for x in files],
                merged, id_column="filename")
            data = _read(merged)
    else:
        data = _read(files[0])

    if len(data) == 0:
        raise ValueError(f"table is empty: {table['name']}")

    data.to_sql(name, connection, index=False, if_exists="replace")

    extra = [x.strip() for x in (table.get("extra_indexes") or "").split(",")
             if x.strip()]
    indexes = {**INDEXES, **{x: [x] for x in extra}}

    for index, columns in indexes.items():
        if all(x in data.columns for x in columns):
            connection.execute('CREATE INDEX "%s_%s" ON "%s" (%s)' % (
                name, index, name, ", ".join(f'"{x}"' for x in columns)))

    return name, len(data)


def build(tables, view_query, outfile):
    '''
    Build the database.

    The database is made under a temporary name, so that an incomplete database
    can not be mistaken for a finished one.

    Args:
        tables: the list of table definitions from the config
        view_query: the statement that makes the "final" view
        outfile: the path of the database
    '''

    tmp_file = outfile + ".tmp"

    if os.path.exists(tmp_file):
        os.remove(tmp_file)

    connection = sqlite3.connect(tmp_file)

    try:
        for table in tables:
            name, nrows = load(connection, table)
            print(f"loaded table '{name}': {nrows} rows", flush=True)

        connection.execute(view_query)

        # Views are not checked when they are created.
        cursor = connection.execute("SELECT * FROM final LIMIT 1")
        if cursor.fetchone() is None:
            raise ValueError('the "final" view is empty')

        connection.commit()
    finally:
        connection.close()

    os.replace(tmp_file, outfile)


def fetch(database, query, outfile, sample=None, seed=0):
    '''
    Save the result of a query to a gzipped tsv file.

    Args:
        database: the path of the database
        query: the sql query
        outfile: the path of the table to write
        sample: the number of rows to draw at random. Optional.
        seed: the seed for the random draw

    Returns the number of rows that were written.
    '''

    # open the database read-only
    connection = sqlite3.connect(f"file:{os.path.abspath(database)}?mode=ro",
                                 uri=True)

    try:
        cursor = connection.execute(query)
        header = [x[0] for x in cursor.description]
        rows = cursor.fetchall()
    finally:
        connection.close()

    if not rows:
        raise ValueError("No cells were found by the query: " + query)

    if sample is not None and sample < len(rows):
        rows = random.Random(seed).sample(rows, sample)

    with gzip.open(outfile, "wt", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)

    return len(rows)
