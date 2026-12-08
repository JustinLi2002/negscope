"""Read the columns a comparison needs from a CSV or TSV file (optionally gzipped)
or, when pandas is installed, a Parquet file."""
import csv
import gzip
import io
import os

import numpy as np

from .core import InputError


def _open_text(path):
    if path.lower().endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


def _delimiter(path, first_line, sep):
    if sep:
        return {"tab": "\t", "\\t": "\t", "comma": ",", "semicolon": ";"}.get(sep, sep)
    name = path[:-3] if path.lower().endswith(".gz") else path
    ext = os.path.splitext(name)[1].lower()
    if ext == ".csv":
        return ","
    if ext in (".tsv", ".tab", ".txt"):
        return "\t"
    return "\t" if "\t" in first_line else ","


def read_columns(path, columns, sep=None):
    """Return ({column: values}, number of rows). Values are text, as in the file."""
    columns = list(dict.fromkeys(c for c in columns if c))
    if path.lower().endswith((".parquet", ".pq")):
        try:
            import pandas as pd
        except ImportError:
            raise InputError("reading Parquet needs pandas and pyarrow; or save the table as TSV") from None
        frame = pd.read_parquet(path, columns=columns)
        return {c: frame[c].to_numpy() for c in columns}, len(frame)
    with _open_text(path) as fh:
        first = fh.readline()
        if not first:
            raise InputError(f"{path} is empty")
        delim = _delimiter(path, first, sep)
        header = [h.strip() for h in next(csv.reader([first], delimiter=delim))]
        if header and header[0].startswith("﻿"):
            header[0] = header[0][1:]
        missing = [c for c in columns if c not in header]
        if missing:
            raise InputError(f"column(s) {missing} not in {path}; the header has {header}")
        if len(set(header)) != len(header):
            dup = sorted({h for h in header if header.count(h) > 1})
            if any(c in dup for c in columns):
                raise InputError(f"column name(s) {dup} appear more than once in {path}")
        idx = [header.index(c) for c in columns]
        need = max(idx) + 1
        vals = [[] for _ in columns]
        for lineno, row in enumerate(csv.reader(fh, delimiter=delim), start=2):
            if not row or (len(row) == 1 and not row[0].strip()):
                continue
            if len(row) < need:
                raise InputError(f"{path}, line {lineno}: {len(row)} fields, but column "
                                 f"{columns[idx.index(max(idx))]!r} is field {need}")
            for j, k in enumerate(idx):
                vals[j].append(row[k])
    n = len(vals[0]) if vals else 0
    return {c: np.array(v, dtype=object) for c, v in zip(columns, vals)}, n
