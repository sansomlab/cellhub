'''
tables.py
=========

Small helpers shared by the workflows: locating inputs, reading lists from the
config and concatenating tables.

Code
====

'''

import csv
import glob
import gzip
import os

__all__ = ["split_list", "is_set", "find_ids", "concatenate_tables"]


def split_list(value):
    '''
    Return a list of strings from a comma separated string, a yaml list or a
    single value. Empty values give an empty list.
    '''
    if not is_set(value):
        return []
    if not isinstance(value, (list, tuple)):
        value = str(value).split(",")
    return [str(x).strip() for x in value if str(x).strip()]


def is_set(value):
    '''False for the values used to switch an option off in the configs'''
    return value is not None and value is not False \
        and str(value).strip().lower() not in ("", "none", "false")


def find_ids(pattern):
    '''
    Return the sorted names matched by the single "*" directory of a pattern,
    e.g. the library ids for "api/counts/filtered/*/mtx/matrix.mtx.gz".
    '''
    if pattern.count("*") != 1:
        raise ValueError("the pattern must contain exactly one '*': " + pattern)

    prefix, suffix = pattern.split("*")
    hits = glob.glob(pattern)
    return sorted(x[len(prefix):len(x) - len(suffix)] for x in hits)


def _open(path, mode="rt"):
    return gzip.open(path, mode, newline="") if str(path).endswith(".gz") \
        else open(path, mode, newline="")


def concatenate_tables(paths, names, outfile, id_column="library_id", sep="\t"):
    '''
    Concatenate tables that have a header into a (gzipped) tsv file.

    The name of each table is added as the first column. The output has the
    union of the columns, in order of appearance; values that are missing from
    a table are left empty.

    Args:
        paths: the paths of the tables
        names: the value of the id_column for each table
        outfile: the path of the table to write
        id_column: the name of the column that is added
        sep: the separator used in the input tables
    '''
    # Fields are passed through untouched: quotes have no special meaning.
    raw = {"quoting": csv.QUOTE_NONE, "quotechar": None}
    columns = {}

    for path in paths:
        with _open(path) as handle:
            for column in next(csv.reader(handle, delimiter=sep, **raw), []):
                columns[column] = None

    columns.pop(id_column, None)
    columns = list(columns)

    os.makedirs(os.path.dirname(os.path.abspath(outfile)), exist_ok=True)

    with _open(outfile, "wt") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n", **raw)
        writer.writerow([id_column] + columns)

        for path, name in zip(paths, names, strict=True):
            with _open(path) as handle:
                for row in csv.DictReader(handle, delimiter=sep, **raw):
                    writer.writerow([name] + [row.get(c) or "" for c in columns])
