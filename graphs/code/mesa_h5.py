"""Read the HDF5 MESA logs written by the run folders' src/hdf5_logs.f90.

Drop-in replacement for the parts of ``mesa_reader`` used by the plotting
scripts (``import mesa_h5 as mr``):

    mr.MesaData(path)        history or profile, same behaviour as mesa_reader
    mr.MesaLogDir(logs_dir)  profiles.index + history, like mesa_reader
    mr.MesaProfileIndex      (mesa_reader's, profiles.index stays ASCII)

Paths may name either format: ``LOGS/history.data`` is read from
``LOGS/history.h5`` when that exists, and plain ASCII files (no .h5 next to
them) are still read with mesa_reader.

File layout: ``data`` (float64, rows x columns), ``column_names``,
``column_is_int`` and the MESA header items as root attributes.
"""

import os
import re

import h5py
import mesa_reader as _mr
import numpy as np
from numpy.lib._iotools import NameValidator

MesaProfileIndex = _mr.MesaProfileIndex
BadPathError = _mr.BadPathError
HistoryError = _mr.HistoryError
ModelNumberError = _mr.ModelNumberError
ProfileError = _mr.ProfileError


def h5_path(path: str) -> str:
    """'.../history.data' -> '.../history.h5' (other names get '.h5' appended)."""
    if path.endswith(".h5"):
        return path
    if path.endswith(".data"):
        return path[: -len(".data")] + ".h5"
    return path + ".h5"


def resolve(path: str) -> str:
    """The file to read for `path`: its .h5 twin if present, else `path`."""
    h5 = h5_path(path)
    if os.path.isfile(h5):
        return h5
    return path


def exists(path: str) -> bool:
    """True when `path` exists in either format."""
    return os.path.isfile(resolve(path))


def _header_value(value):
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace")
    if isinstance(value, np.ndarray) and value.shape == ():
        value = value[()]
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    return value


def _column_names(f):
    """Column names of an open log file, spelled as mesa_reader spells them
    (numpy.genfromtxt names=True)."""
    raw_names = [n.decode() if isinstance(n, bytes) else str(n) for n in f["column_names"][()]]
    return NameValidator()(raw_names)


# Column spellings that MesaData would use for a key before looking in the
# header (see MesaData._log_version / _ln_version).
_COLUMN_PREFIXES = ("", "log_", "log", "lg_", "lg", "ln_", "ln")


def first_row_and_header(file_name, column, header_key):
    """(first row of `column`, header item `header_key`) of one profile file,
    read without loading the whole table.

    Returns the same two values as ``p = MesaData(file_name)``,
    ``getattr(p, column)[0]`` and ``getattr(p, header_key)``.  Returns None
    whenever that shortcut is not plainly safe (ASCII file, unreadable file,
    missing column or header item, a column that shadows the header item, a
    history file); the caller then reads the file with MesaData as usual.
    """
    path = resolve(file_name)
    if not path.endswith(".h5"):
        return None
    try:
        with h5py.File(path, "r") as f:
            names = list(_column_names(f))
            data = f["data"]
            if (
                column not in names
                or "model_number" in names  # history: rows may be dropped
                or any(prefix + header_key in names for prefix in _COLUMN_PREFIXES)
                or header_key not in f.attrs
                or data.ndim != 2
                or data.shape[0] < 1
            ):
                return None
            j = names.index(column)
            value = np.float64(data[0, j])
            if bool(f["column_is_int"][j]):
                value = np.int64(value)
            return value, _header_value(f.attrs[header_key])
    except Exception:
        return None


class MesaData:
    """A history or profile file; HDF5 when available, otherwise ASCII.

    Same interface as mesa_reader.MesaData: ``bulk_data``, ``bulk_names``,
    ``header_data``, ``header_names``, ``data(key)``, ``header(key)``,
    attribute access (``prof.logT``, ``prof.model_number``), the log/ln
    fallbacks, and duplicate history rows from restarts removed.

    Header items are read from the file when first asked for, not when the
    file is opened: a profile has ~50 of them and reading them all costs more
    than reading the table, while the plots use one or two.
    """

    def __new__(cls, file_name=os.path.join(".", "LOGS", "history.data"), file_type=None):
        if not resolve(file_name).endswith(".h5"):
            return _mr.MesaData(file_name, file_type)
        return super().__new__(cls)

    def __init__(self, file_name=os.path.join(".", "LOGS", "history.data"), file_type=None):
        self.file_name = resolve(file_name)
        self.file_type = "log"
        self._header_cache = {}
        self._header_complete = False
        self.read_data()

    def read_data(self):
        with h5py.File(self.file_name, "r") as f:
            names = _column_names(f)
            is_int = np.asarray(f["column_is_int"][()], dtype=bool)
            values = np.asarray(f["data"][()], dtype=np.float64)
            self.header_names = list(f.attrs.keys())
        self._header_cache = {}
        self._header_complete = False
        if values.ndim == 1:
            values = values.reshape(-1, len(names))
        dtype = np.dtype([(n, np.int64 if i else np.float64) for n, i in zip(names, is_int)])
        bulk = np.empty(values.shape[0], dtype=dtype)
        for j, n in enumerate(names):
            bulk[n] = values[:, j]
        self.bulk_data = bulk
        self.bulk_names = bulk.dtype.names
        self.remove_backups()

    def __lt__(self, other):
        try:
            return float(self.star_age) < float(other.star_age)
        except Exception:
            return self.file_name < other.file_name

    def __str__(self):
        try:
            return "MESA model # {:6}, t = {:20.10g} yr".format(int(self.model_number), float(self.star_age))
        except Exception:
            return "{}".format(self.file_name)

    def data(self, key):
        if self.in_data(key):
            return self.bulk_data[key]
        elif self._log_version(key) is not None:
            return 10 ** self.bulk_data[self._log_version(key)]
        elif self._ln_version(key) is not None:
            return np.exp(self.bulk_data[self._ln_version(key)])
        elif self._exp10_version(key) is not None:
            return np.log10(self.bulk_data[self._exp10_version(key)])
        elif self._exp_version(key) is not None:
            return np.log(self.bulk_data[self._exp_version(key)])
        raise KeyError("'" + str(key) + "' is not a valid data type.")

    @property
    def header_data(self):
        """Every header item, as a dict in ``header_names`` order."""
        if not self._header_complete:
            with h5py.File(self.file_name, "r") as f:
                self._header_cache = {
                    k: self._header_cache[k] if k in self._header_cache else _header_value(f.attrs[k])
                    for k in self.header_names
                }
            self._header_complete = True
        return self._header_cache

    def header(self, key):
        if not self.in_header(key):
            raise KeyError("'" + str(key) + "' is not a valid header name.")
        if key not in self._header_cache:
            with h5py.File(self.file_name, "r") as f:
                self._header_cache[key] = _header_value(f.attrs[key])
        return self._header_cache[key]

    def is_history(self):
        return "model_number" in self.bulk_names

    def in_header(self, key):
        return key in self.header_names

    def in_data(self, key):
        return key in self.bulk_names

    def _log_version(self, key):
        for prefix in ["log_", "log", "lg_", "lg"]:
            if self.in_data(prefix + key):
                return prefix + key

    def _ln_version(self, key):
        for prefix in ["ln_", "ln"]:
            if self.in_data(prefix + key):
                return prefix + key

    def _exp10_version(self, key):
        matches = re.match(r"^lo?g_?(.+)", key)
        if matches is not None and self.in_data(matches.groups()[0]):
            return matches.groups()[0]

    def _exp_version(self, key):
        matches = re.match(r"^ln_?(.+)", key)
        if matches is not None and self.in_data(matches.groups()[0]):
            return matches.groups()[0]

    def _any_version(self, key):
        return bool(
            self.in_data(key)
            or self._log_version(key)
            or self._ln_version(key)
            or self._exp_version(key)
            or self._exp10_version(key)
        )

    def data_at_model_number(self, key, m_num):
        return self.data(key)[self.index_of_model_number(m_num)]

    def index_of_model_number(self, m_num):
        if not self.is_history():
            raise HistoryError("Can't get data at model number because this isn't a history file")
        index = np.where(self.data("model_number") == m_num)[0]
        if len(index) > 1:
            raise ModelNumberError(
                f"Found more than one entry where model number is {m_num} in {self.file_name}. Report this."
            )
        if len(index) == 0:
            raise ModelNumberError(f"Couldn't find any entries with model number {m_num}.")
        return index[0]

    def remove_backups(self, dbg=False):
        """Drop history rows superseded by a restart (as mesa_reader does):
        a row is removed when a later row has the same or a smaller model number."""
        if not self.is_history() or len(self.bulk_data) < 2:
            return None
        mn = self.bulk_data["model_number"]
        later_min = np.minimum.accumulate(mn[::-1])[::-1]  # min of mn[i:]
        keep = np.ones(len(mn), dtype=bool)
        keep[:-1] = mn[:-1] < later_min[1:]
        if dbg:
            print("Removing {} lines.".format(int((~keep).sum())))
        if not keep.all():
            self.bulk_data = self.bulk_data[keep]

    def __getattr__(self, method_name):
        if method_name.startswith("__") or method_name in ("bulk_names", "header_names", "bulk_data", "header_data"):
            raise AttributeError(method_name)
        if self._any_version(method_name):
            return self.data(method_name)
        elif self.in_header(method_name):
            return self.header(method_name)
        raise AttributeError(method_name)


class MesaLogDir:
    """LOGS directory (history + profiles.index), like mesa_reader.MesaLogDir,
    reading profile<N>.h5 (or profile<N>.data where no .h5 exists)."""

    def __init__(self, log_path="LOGS", profile_prefix="profile", profile_suffix="data",
                 history_file="history.data", index_file="profiles.index", memoize_profiles=True):
        self.log_path = log_path
        self.profile_prefix = profile_prefix
        self.profile_suffix = profile_suffix
        self.history_file = history_file
        self.index_file = index_file
        if not os.path.isdir(self.log_path):
            raise BadPathError(self.log_path + " is not a valid directory.")
        self.history_path = os.path.join(self.log_path, self.history_file)
        if not exists(self.history_path):
            raise BadPathError(self.history_file + " not found in " + self.log_path + ".")
        self.index_path = os.path.join(self.log_path, self.index_file)
        if not os.path.isfile(self.index_path):
            raise BadPathError(self.index_file + " not found in " + self.log_path + ".")
        self.memoize_profiles = memoize_profiles
        self.read_logs()

    def read_logs(self):
        self.history = MesaData(self.history_path)
        self.history_data = self.history
        self.profiles = MesaProfileIndex(self.index_path)
        self.profile_numbers = self.profiles.profile_numbers
        self.model_numbers = self.profiles.model_numbers
        self.profile_dict = dict()

    def have_profile_with_model_number(self, m_num):
        return self.profiles.have_profile_with_model_number(m_num)

    def have_profile_with_profile_number(self, p_num):
        return self.profiles.have_profile_with_profile_number(p_num)

    def profile_with_model_number(self, m_num):
        return self.profiles.profile_with_model_number(m_num)

    def model_with_profile_number(self, p_num):
        return self.profiles.model_with_profile_number(p_num)

    def profile_data(self, model_number=-1, profile_number=-1):
        if model_number == -1:
            to_use = self.profile_numbers[-1] if profile_number == -1 else profile_number
        else:
            to_use = self.profile_with_model_number(model_number)
        if to_use in self.profile_dict:
            return self.profile_dict[to_use]
        file_name = os.path.join(self.log_path, f"{self.profile_prefix}{to_use}.{self.profile_suffix}")
        p = MesaData(file_name)
        if self.memoize_profiles:
            self.profile_dict[to_use] = p
        return p

    def select_models(self, f, *keys):
        if not keys:
            raise ProfileError("Must provide at least one key.")
        indices = []
        for i in range(len(self.history.data(keys[0]))):
            if f(*[self.history.data(key)[i] for key in keys]):
                indices.append(i)
        indices = np.array(indices)
        return self.history.data("model_number")[indices]
