"""Hybrid MESA reader for ASCII and HDF5 profiles.

The trimmed HDF5 archive keeps the same ``profileN.data`` names as the
original ASCII archive.  This module provides ``MesaData`` and ``MesaLogDir``
objects with the same interface as ``mesa_reader`` and detects HDF5 files by
their magic bytes, so existing plotting code works after changing only::

    import mesa_reader as mr

to::

    import mesa_h5 as mr

ASCII files (including ``history.data`` and the untrimmed restart profiles)
are delegated to ``mesa_reader`` unchanged.
"""

from __future__ import annotations

import json
import os

import numpy as np

import mesa_reader as _mr

HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"

__all__ = [
    "MesaData",
    "MesaLogDir",
    "MesaProfileIndex",
    "BadPathError",
    "UnknownFileTypeError",
    "is_hdf5",
]


BadPathError = _mr.BadPathError
UnknownFileTypeError = _mr.UnknownFileTypeError
MesaProfileIndex = _mr.MesaProfileIndex


def is_hdf5(path: str | os.PathLike[str]) -> bool:
    """Return True if *path* is an HDF5 file."""
    try:
        with open(path, "rb") as fh:
            return fh.read(8) == HDF5_MAGIC
    except OSError:
        return False


class MesaData(_mr.MesaData):
    """A ``mesa_reader.MesaData`` that also reads trimmed HDF5 profiles."""

    def read_data(self) -> None:
        if is_hdf5(self.file_name):
            self.read_hdf5()
        else:
            super().read_data()

    def read_hdf5(self) -> None:
        import h5py

        with h5py.File(self.file_name, "r") as h5:
            self.header_names = [
                value.decode("utf-8") for value in h5["header_names"][:]
            ]
            header_values = [
                value.decode("utf-8") for value in h5["header_values"][:]
            ]
            self.bulk_names = tuple(
                value.decode("utf-8") for value in h5["data_names"][:]
            )
            values = np.asarray(h5["data_vals"][:], dtype="f8")
            attrs = dict(h5.attrs)

        self.header_data = {}
        for name, value in zip(self.header_names, header_values):
            try:
                self.header_data[name] = float(value)
            except ValueError:
                self.header_data[name] = value

        dtype = np.dtype([(name, "f8") for name in self.bulk_names])
        bulk = np.empty(values.shape[0], dtype=dtype)
        for i, name in enumerate(self.bulk_names):
            bulk[name] = values[:, i]
        self.bulk_data = bulk
        self.file_type = "log"

        # Kept for round-tripping or inspection; not used by mesa_reader.
        self.header_line1 = attrs.get("header_line1")
        self.header_line4 = attrs.get("header_line4")
        self.hdf5_format = attrs.get("format")
        self.schema_version = int(attrs.get("schema_version", 1))
        self.column_groups = json.loads(attrs.get("column_groups", "{}"))
        self.reaction_columns = json.loads(attrs.get("reaction_columns", "[]"))


class MesaLogDir(_mr.MesaLogDir):
    """A ``mesa_reader.MesaLogDir`` that loads hybrid profiles."""

    def profile_data(self, model_number: int = -1, profile_number: int = -1):
        if model_number == -1:
            if profile_number == -1:
                to_use = self.profile_numbers[-1]
            else:
                to_use = profile_number
        else:
            to_use = self.profile_with_model_number(model_number)

        if to_use in self.profile_dict:
            return self.profile_dict[to_use]

        file_name = os.path.join(
            self.log_path,
            f"{self.profile_prefix}{to_use}.{self.profile_suffix}",
        )
        profile = MesaData(file_name)
        if self.memoize_profiles:
            self.profile_dict[to_use] = profile
        return profile
