"""Tables of the elements, isotopes, form factors and orbitals (DATABASE).

``DATABASE["Elements"][("Atomic number", "Fe")]``, ... The tables are kept in
database.json.gz (JSON, gzip) with the types of their values: arrays and
scalars of numpy keep their dtype (complex ones as [real, imaginary]),
tuples stay tuples. They are read at the first access, not at the import
of cryspy.
"""
import gzip
import json
import os
from collections.abc import Iterator, Mapping

import numpy

F_DATABASE = os.path.join(os.path.dirname(__file__), "database.json.gz")


def decode_value(value):
    """Value of the JSON file as it was stored: {"nd": ...} is a numpy array,
    {"np": ...} a numpy scalar, {"t": [...]} a tuple."""
    if isinstance(value, dict):
        if "nd" in value:
            dtype = numpy.dtype(value["dtype"])
            if dtype.kind == "c":
                real, imag = value["nd"]
                array = numpy.array(real, dtype=float) + 1j * numpy.array(imag, dtype=float)
                return array.astype(dtype).reshape(value["shape"])
            return numpy.array(value["nd"], dtype=dtype).reshape(value["shape"])
        if "np" in value:
            dtype = numpy.dtype(value["dtype"])
            if dtype.kind == "c":
                return dtype.type(complex(*value["np"]))
            return dtype.type(value["np"])
        if "t" in value:
            return tuple(decode_value(item) for item in value["t"])
    return value


def read_database(f_name: str = F_DATABASE) -> dict:
    """All tables of the file: {table name: {key: value}}."""
    with gzip.open(f_name, "rt", encoding="utf-8") as fid:
        d_json = json.load(fid)
    return {name: {decode_value(key): decode_value(value) for key, value in l_pair}
            for name, l_pair in d_json.items()}


class Database(Mapping):
    """The tables, read from the file at the first access."""

    def __init__(self, f_name: str = F_DATABASE):
        self.f_name = f_name
        self._tables: dict | None = None

    def take_tables(self) -> dict:
        if self._tables is None:
            self._tables = read_database(self.f_name)
        return self._tables

    def __getitem__(self, name: str) -> dict:
        return self.take_tables()[name]

    def __iter__(self) -> Iterator:
        return iter(self.take_tables())

    def __len__(self) -> int:
        return len(self.take_tables())


DATABASE = Database()
