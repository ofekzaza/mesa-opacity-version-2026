#!/usr/bin/env python3
"""
Rebuild a MESA LOGS archive with a slim profile column set.

The script writes a parallel archive tree by default and never modifies
``--src``.  Each profile keeps MESA's six-line header: the first four lines
are copied verbatim, while the column-number and column-name lines are
regenerated for the retained columns.  Selected profiles can be copied
untrimmed so they remain usable as MESA restart points.

Typical use::

    # list every option
    python trim_mesa_archive.py --help

    python trim_mesa_archive.py --src archive --dst archive_trimmed

    # inspect without writing
    python trim_mesa_archive.py --dry-run

    # trim one run only
    python trim_mesa_archive.py --only 30m-ours_reduction

    # write compressed HDF5 profiles instead of ASCII
    python trim_mesa_archive.py --format hdf5

The default schema (version 2) retains 59 columns, including MESA's complete
nuclear reaction-heating inventory. HDF5 profiles record the schema version,
column groups, and reaction-column list as attributes, and every run manifest
repeats that contract.

The output layout is::

    archive_trimmed/
        <run>/LOGS/history.data
        <run>/LOGS/profile*.data
        <run>/LOGS/profiles.index
        <run>/trim_manifest.json
    archive_trimmed/trim_summary.json

Requirements: Python 3.10+ and numpy.
"""

from __future__ import annotations

import argparse
import fnmatch
import hashlib
import json
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np


# ---------------------------------------------------------------------------
# Default column set
# ---------------------------------------------------------------------------

COLUMN_GROUPS: dict[str, list[str]] = {
    "mass_geometry": ["zone", "mass", "dm"],
    "structure": ["logR", "logT", "logRho", "logP"],
    "thermodynamics": ["entropy", "mu", "abar", "ye", "gamma1", "eta", "logtau"],
    "opacity": ["extra_opacity_factor", "log_opacity"],
    "radiation_energy": ["L_div_Ledd_effective", "log_L_div_Ledd", "logL"],
    "composition": ["h1", "he3", "he4", "c12", "n14", "o16", "ne20", "mg24"],
    "mixing": ["conv_vel", "mix_type", "gradT", "gradr", "gradT_sub_grada"],
    # Every reaction column stored by the source profiles. Nuclear heating is
    # decomposed into the same channels MESA used to compute eps_nuc; "other"
    # is MESA's explicitly unresolved residual, not an inferred rate.
    "reaction_context": ["eps_grav", "eps_nuc", "non_nuc_neu"],
    "hydrogen_burning": ["pp", "cno"],
    "helium_burning": ["tri_alpha"],
    "alpha_chain": [
        "c_alpha",
        "n_alpha",
        "o_alpha",
        "ne_alpha",
        "na_alpha",
        "mg_alpha",
        "si_alpha",
        "s_alpha",
        "ar_alpha",
        "ca_alpha",
        "ti_alpha",
        "cr_alpha",
        "fe_co_ni",
    ],
    "heavy_ion_burning": ["c12_c12", "c12_o16", "o16_o16"],
    "photodisintegration_weak": ["pnhe4", "photo", "ni56_co56", "co56_fe56"],
    "unresolved": ["other"],
}

DEFAULT_COLUMNS: list[str] = [
    name for group in COLUMN_GROUPS.values() for name in group
]

# The reaction inventory is part of the public snapshot contract, not just an
# implementation detail of a particular plotting script.
REACTION_COLUMNS: list[str] = [
    "eps_nuc",
    "pp",
    "cno",
    "tri_alpha",
    "c_alpha",
    "n_alpha",
    "o_alpha",
    "ne_alpha",
    "na_alpha",
    "mg_alpha",
    "si_alpha",
    "s_alpha",
    "ar_alpha",
    "ca_alpha",
    "ti_alpha",
    "cr_alpha",
    "fe_co_ni",
    "c12_c12",
    "c12_o16",
    "o16_o16",
    "pnhe4",
    "photo",
    "ni56_co56",
    "co56_fe56",
    "other",
]
PROFILE_SCHEMA_VERSION = 2
HDF5_FORMAT = "mesa-trimmed-hdf5-v2"

PROFILE_PREFIX = "profile"
PROFILE_SUFFIX = ".data"


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------


@dataclass
class ProfileInfo:
    path: str
    name: str
    number: int
    model_number: float
    star_age: float | None
    center_h1: float | None
    num_zones: int
    columns: tuple[str, ...]


@dataclass
class RunPlan:
    run: str
    src_run: Path
    dst_run: Path
    logs: Path
    history: Path | None
    profiles: list[ProfileInfo]
    columns: list[str]
    missing_columns: list[str]
    full: dict[str, list[str]]
    zams_model: float | None
    end_ms_model: float | None
    warnings: list[str]

    @property
    def trimmed(self) -> list[ProfileInfo]:
        return [p for p in self.profiles if p.name not in self.full]

    @property
    def full_infos(self) -> list[ProfileInfo]:
        return [p for p in self.profiles if p.name in self.full]

    @property
    def bytes_in(self) -> int:
        return sum(os.path.getsize(p.path) for p in self.profiles)

    def estimated_bytes_out(self, precision: int, fmt: str = "ascii") -> int:
        width = 24  # %24.16E fits every double, including exponents
        bytes_out = 0
        for p in self.profiles:
            if p.name in self.full:
                bytes_out += os.path.getsize(p.path)
            elif fmt == "hdf5":
                # Float64 payload plus HDF5 metadata; gzip typically keeps
                # about 65% of the raw binary payload.
                bytes_out += int(p.num_zones * len(self.columns) * 8 * 0.65) + 4096
            else:
                # 6-line header plus one line per zone.
                header = 40 * 2 * len(self.columns) + 4 * 120
                row = len(self.columns) * (width + 1)
                bytes_out += header + p.num_zones * row
        return bytes_out


# ---------------------------------------------------------------------------
# Header and history helpers
# ---------------------------------------------------------------------------


def read_profile_header(path: str | Path) -> dict:
    """Read the six-line MESA profile header without touching the data."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        line1 = fh.readline()
        header_names = fh.readline().split()
        header_values = fh.readline().split()
        line4 = fh.readline()
        fh.readline()  # column numbers
        column_names = fh.readline().split()

    header = dict(zip(header_names, header_values))

    def as_float(key: str) -> float | None:
        value = header.get(key)
        if value is None:
            return None
        try:
            return float(value)
        except ValueError:
            return None

    num_zones = as_float("num_zones")
    return {
        "line1": line1,
        "header_names": header_names,
        "header_values": header_values,
        "line4": line4,
        "columns": column_names,
        "model_number": as_float("model_number"),
        "star_age": as_float("star_age"),
        "center_h1": as_float("center_h1"),
        "num_zones": int(num_zones) if num_zones is not None else 0,
    }


def read_history(path: str | Path, wanted: Sequence[str]) -> dict[str, np.ndarray]:
    """Read selected columns from a MESA history file."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        fh.readline()
        fh.readline()
        fh.readline()
        fh.readline()
        names = fh.readline().split()

    index = {name: i for i, name in enumerate(names)}
    available = [name for name in wanted if name in index]
    if not available:
        return {}

    data = np.loadtxt(
        path,
        skiprows=6,
        usecols=[index[name] for name in available],
    )
    if data.ndim == 1:
        data = data[:, None]
    return {name: data[:, i] for i, name in enumerate(available)}


def profile_number(name: str) -> int:
    return int(name[len(PROFILE_PREFIX) : -len(PROFILE_SUFFIX)])


def column_group_metadata(columns: Sequence[str]) -> dict[str, list[str]]:
    """Return schema groups restricted to the columns actually written."""
    selected = set(columns)
    groups = {
        group: [name for name in names if name in selected]
        for group, names in COLUMN_GROUPS.items()
    }
    grouped = {name for names in groups.values() for name in names}
    ungrouped = [name for name in columns if name not in grouped]
    if ungrouped:
        groups["custom"] = ungrouped
    return {group: names for group, names in groups.items() if names}


def list_profiles(logs: Path) -> list[Path]:
    paths = [
        p
        for p in logs.iterdir()
        if p.is_file()
        and p.name.startswith(PROFILE_PREFIX)
        and p.name.endswith(PROFILE_SUFFIX)
        and p.name[len(PROFILE_PREFIX) : -len(PROFILE_SUFFIX)].isdigit()
    ]
    return sorted(paths, key=lambda p: profile_number(p.name))


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------


def first_crossing(x: np.ndarray, y: np.ndarray, threshold: float) -> float | None:
    hits = np.nonzero(y < threshold)[0]
    return float(x[hits[0]]) if hits.size else None


def last_above(x: np.ndarray, y: np.ndarray, threshold: float) -> float | None:
    hits = np.nonzero(y > threshold)[0]
    return float(x[hits[-1]]) if hits.size else None


def pick_near(
    profiles: Sequence[ProfileInfo],
    model_number: float,
    prefer_below: bool = False,
) -> ProfileInfo:
    if prefer_below:
        candidates = [p for p in profiles if p.model_number <= model_number]
        if candidates:
            return max(candidates, key=lambda p: p.model_number)
    return min(profiles, key=lambda p: abs(p.model_number - model_number))


def plan_run(
    src_run: Path,
    dst_run: Path,
    requested_columns: Sequence[str],
    zams_xc: float,
    end_ms_xc: float,
    keep_first: bool,
    extra_full_models: Sequence[float],
) -> RunPlan:
    logs = src_run / "LOGS"
    history_path = logs / "history.data"
    profile_paths = list_profiles(logs)
    if not profile_paths:
        raise RuntimeError(f"no profile*.data files in {logs}")

    # One header pass gives model numbers, zone counts, and the intersection
    # of column sets across the run.  Some MESA runs add isotopes partway
    # through, so the intersection keeps every trimmed profile uniform.
    infos: list[ProfileInfo] = []
    common: set[str] | None = None
    for path in profile_paths:
        header = read_profile_header(path)
        columns = tuple(header["columns"])
        common = set(columns) if common is None else common & set(columns)
        infos.append(
            ProfileInfo(
                path=str(path),
                name=path.name,
                number=profile_number(path.name),
                model_number=float(header["model_number"] or 0.0),
                star_age=header["star_age"],
                center_h1=header["center_h1"],
                num_zones=header["num_zones"],
                columns=columns,
            )
        )

    common = common or set()
    columns = [c for c in requested_columns if c in common]
    missing = [c for c in requested_columns if c not in common]

    warnings: list[str] = []
    if missing:
        warnings.append("columns absent from at least one profile: " + ", ".join(missing))

    # Phase selection from history.
    zams_model: float | None = None
    end_ms_model: float | None = None
    history: dict[str, np.ndarray] = {}
    if history_path.exists():
        history = read_history(
            history_path, ["model_number", "star_age", "center_h1"]
        )
        if "model_number" in history and "center_h1" in history:
            model = history["model_number"]
            xc = history["center_h1"]
            if xc.size:
                zams_model = first_crossing(model, xc, zams_xc)
                end_ms_model = last_above(model, xc, end_ms_xc)
                if zams_model is None:
                    warnings.append(
                        f"no ZAMS crossing (center_h1 < {zams_xc}); "
                        "run starts after ZAMS"
                    )
                if end_ms_model is None:
                    warnings.append(
                        f"no end-MS crossing (center_h1 > {end_ms_xc}); "
                        "run starts after the main sequence"
                    )
                elif float(xc[-1]) > end_ms_xc:
                    warnings.append(
                        "run does not reach the end of the main sequence "
                        f"(final center_h1 = {float(xc[-1]):.4f}); "
                        "no end-MS full snapshot"
                    )
                    end_ms_model = None
    else:
        warnings.append("history.data missing; phase snapshots unavailable")

    full: dict[str, list[str]] = {}

    def add_full(info: ProfileInfo | None, reason: str) -> None:
        if info is not None:
            full.setdefault(info.name, []).append(reason)

    if keep_first:
        add_full(infos[0], "first")
    if zams_model is not None:
        add_full(pick_near(infos, zams_model), f"zams(center_h1<{zams_xc:g})")
    if end_ms_model is not None:
        add_full(
            pick_near(infos, end_ms_model, prefer_below=True),
            f"end_ms(center_h1>{end_ms_xc:g})",
        )
    add_full(infos[-1], "last")
    for model in extra_full_models:
        add_full(pick_near(infos, model), f"model={model:g}")

    return RunPlan(
        run=src_run.name,
        src_run=src_run,
        dst_run=dst_run,
        logs=logs,
        history=history_path if history_path.exists() else None,
        profiles=infos,
        columns=columns,
        missing_columns=missing,
        full=full,
        zams_model=zams_model,
        end_ms_model=end_ms_model,
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# Workers
# ---------------------------------------------------------------------------


def trim_profile_atomic(
    src: str,
    dst: str,
    columns: Sequence[str],
    precision: int,
) -> int:
    """Write one trimmed profile and return its size in bytes."""
    with open(src, "r", encoding="utf-8", errors="replace") as fh:
        line1 = fh.readline()
        header_names = fh.readline()
        header_values = fh.readline()
        line4 = fh.readline()
        fh.readline()
        source_columns = fh.readline().split()

    indices = {name: i for i, name in enumerate(source_columns)}
    usecols = [indices[name] for name in columns]
    data = np.loadtxt(src, skiprows=6, usecols=usecols)
    if data.ndim == 1:
        data = data[:, None]

    tmp = dst + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(line1)
        fh.write(header_names)
        fh.write(header_values)
        fh.write(line4)
        fh.write("".join(f"{i:>40d}" for i in range(1, len(columns) + 1)))
        fh.write("\n")
        fh.write("".join(f"{name:>40s}" for name in columns))
        fh.write("\n")
        np.savetxt(fh, data, fmt=f"%24.{precision}E")
    os.replace(tmp, dst)
    return os.path.getsize(dst)


def write_hdf5_profile_atomic(
    src: str,
    dst: str,
    columns: Sequence[str],
    compression: str = "gzip",
    level: int = 4,
    scaleoffset: int | None = None,
) -> int:
    """Write one trimmed profile as HDF5 and return its size in bytes."""
    import h5py  # imported lazily so ASCII mode has no h5py dependency

    with open(src, "r", encoding="utf-8", errors="replace") as fh:
        line1 = fh.readline()
        header_names = fh.readline().split()
        header_values = fh.readline().split()
        line4 = fh.readline()
        fh.readline()
        source_columns = fh.readline().split()

    indices = {name: i for i, name in enumerate(source_columns)}
    usecols = [indices[name] for name in columns]
    data = np.loadtxt(src, skiprows=6, usecols=usecols)
    if data.ndim == 1:
        data = data[:, None]

    header_vals = np.full(len(header_names), np.nan, dtype="f8")
    for i, value in enumerate(header_values):
        try:
            header_vals[i] = float(value)
        except ValueError:
            pass

    kwargs: dict = {"shuffle": True}
    if compression == "gzip":
        kwargs.update(compression="gzip", compression_opts=level)
    elif compression == "lzf":
        kwargs.update(compression="lzf")
    elif compression == "none":
        kwargs.pop("shuffle")
    else:
        raise ValueError(f"unknown HDF5 compression {compression!r}")
    if scaleoffset is not None:
        kwargs["scaleoffset"] = scaleoffset

    tmp = dst + ".tmp"
    with h5py.File(tmp, "w") as h5:
        h5.attrs["format"] = HDF5_FORMAT
        h5.attrs["schema_version"] = PROFILE_SCHEMA_VERSION
        h5.attrs["column_groups"] = json.dumps(column_group_metadata(columns))
        h5.attrs["reaction_columns"] = json.dumps(
            [name for name in REACTION_COLUMNS if name in source_columns]
        )
        h5.attrs["source_profile"] = os.path.basename(src)
        h5.attrs["header_line1"] = line1.rstrip("\n")
        h5.attrs["header_line4"] = line4.rstrip("\n")
        h5.create_dataset("header_names", data=np.array(header_names, dtype="S40"))
        h5.create_dataset("header_vals", data=header_vals)
        h5.create_dataset("header_values", data=np.array(header_values, dtype="S80"))
        h5.create_dataset("data_names", data=np.array(columns, dtype="S40"))
        h5.create_dataset("data_vals", data=data, **kwargs)
    os.replace(tmp, dst)
    return os.path.getsize(dst)


def copy_atomic(src: str, dst: str) -> int:
    tmp = dst + ".tmp"
    shutil.copy2(src, tmp)
    os.replace(tmp, dst)
    return os.path.getsize(dst)


def run_task(
    task: tuple,
    columns: Sequence[str],
    precision: int,
    fmt: str = "ascii",
    hdf5_options: tuple[str, int, int | None] = ("gzip", 4, None),
) -> tuple[str, str, str, int]:
    kind, run_name, src, dst = task
    if kind == "trim" and fmt == "hdf5":
        compression, level, scaleoffset = hdf5_options
        size = write_hdf5_profile_atomic(
            src, dst, columns, compression, level, scaleoffset
        )
    elif kind == "trim":
        size = trim_profile_atomic(src, dst, columns, precision)
    elif kind == "copy":
        size = copy_atomic(src, dst)
    else:  # pragma: no cover - defensive
        raise ValueError(f"unknown task kind {kind!r}")
    return run_name, Path(dst).name, kind, size


# ---------------------------------------------------------------------------
# Writing and verification
# ---------------------------------------------------------------------------


def write_profiles_index(plan: RunPlan, dst_logs: Path) -> None:
    lines = [
        f"{len(plan.profiles):12d} models.    "
        "lines hold model number, priority, and profile number."
    ]
    for info in plan.profiles:
        lines.append(
            f"{int(round(info.model_number)):12d}{1:12d}{info.number:12d}"
        )
    (dst_logs / "profiles.index").write_text("\n".join(lines) + "\n")


def config_hash(args: argparse.Namespace, columns: Sequence[str]) -> str:
    payload = {
        "columns": list(columns),
        "format": args.format,
        "precision": args.precision,
        "hdf5_compression": args.hdf5_compression,
        "hdf5_level": args.hdf5_level,
        "hdf5_scaleoffset": args.hdf5_scaleoffset,
        "zams_xc": args.zams_xc,
        "end_ms_xc": args.end_ms_xc,
        "keep_first": args.keep_first,
        "extra_full_models": list(args.extra_full_models),
    }
    if isinstance(payload["extra_full_models"], str):
        payload["extra_full_models"] = [
            float(item)
            for item in payload["extra_full_models"].replace(",", " ").split()
            if item
        ]
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True).encode("utf-8")
    ).hexdigest()


def load_valid_manifest(plan: RunPlan, conf_hash: str) -> dict | None:
    path = plan.dst_run / "trim_manifest.json"
    if not path.exists():
        return None
    try:
        manifest = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return None
    if manifest.get("config_hash") != conf_hash:
        return None
    files = manifest.get("output_files", [])
    logs = plan.dst_run / "LOGS"
    if not files or not all((logs / name).exists() for name in files):
        return None
    return manifest


def write_manifest(
    plan: RunPlan,
    conf_hash: str,
    bytes_out: int,
    elapsed: float,
    precision: int,
    fmt: str = "ascii",
    hdf5_options: tuple[str, int, int | None] = ("gzip", 4, None),
) -> dict:
    manifest = {
        "run": plan.run,
        "source": str(plan.src_run),
        "config_hash": conf_hash,
        "format": fmt,
        "precision": precision,
        "hdf5_compression": hdf5_options[0] if fmt == "hdf5" else None,
        "hdf5_level": hdf5_options[1] if fmt == "hdf5" else None,
        "hdf5_scaleoffset": hdf5_options[2] if fmt == "hdf5" else None,
        "columns": plan.columns,
        "column_groups": column_group_metadata(plan.columns),
        "schema_version": PROFILE_SCHEMA_VERSION,
        "reaction_columns": [name for name in REACTION_COLUMNS if name in plan.columns],
        "missing_columns": plan.missing_columns,
        "n_profiles": len(plan.profiles),
        "n_trimmed": len(plan.trimmed),
        "n_full": len(plan.full_infos),
        "full_profiles": [
            {
                "file": info.name,
                "reasons": plan.full[info.name],
                "model_number": info.model_number,
                "star_age": info.star_age,
                "center_h1": info.center_h1,
            }
            for info in plan.full_infos
        ],
        "zams_model": plan.zams_model,
        "end_ms_model": plan.end_ms_model,
        "warnings": plan.warnings,
        "bytes_in": plan.bytes_in,
        "bytes_out": bytes_out,
        "elapsed_seconds": round(elapsed, 3),
        "output_files": [p.name for p in plan.profiles],
    }
    (plan.dst_run / "trim_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n"
    )
    return manifest


def is_hdf5_file(path: str | Path) -> bool:
    try:
        with open(path, "rb") as fh:
            return fh.read(8) == b"\x89HDF\r\n\x1a\n"
    except OSError:
        return False


def read_hdf5_profile(path: str | Path) -> tuple[list[str], np.ndarray, dict]:
    import h5py

    with h5py.File(path, "r") as h5:
        data_names = [x.decode("utf-8") for x in h5["data_names"][:]]
        data = np.asarray(h5["data_vals"][:], dtype="f8")
        header_names = [x.decode("utf-8") for x in h5["header_names"][:]]
        header_values = [x.decode("utf-8") for x in h5["header_values"][:]]
        attrs = dict(h5.attrs)
    header = {
        "columns": data_names,
        "header_names": header_names,
        "header_values": header_values,
        "line1": str(attrs.get("header_line1", "")) + "\n",
        "line4": str(attrs.get("header_line4", "")) + "\n",
    }
    return data_names, data, header


def read_selected(path: str | Path, columns: Sequence[str]) -> np.ndarray:
    if is_hdf5_file(path):
        names, data, _ = read_hdf5_profile(path)
        index = {name: i for i, name in enumerate(names)}
        return data[:, [index[name] for name in columns]]

    header = read_profile_header(path)
    index = {name: i for i, name in enumerate(header["columns"])}
    data = np.loadtxt(
        path,
        skiprows=6,
        usecols=[index[name] for name in columns],
    )
    return data[:, None] if data.ndim == 1 else data


def read_header_any(path: str | Path) -> dict:
    if is_hdf5_file(path):
        _, _, header = read_hdf5_profile(path)
        return header
    return read_profile_header(path)


def verify_run(
    plan: RunPlan,
    sample_per_run: int,
    precision: int,
    fmt: str = "ascii",
    hdf5_scaleoffset: int | None = None,
) -> tuple[bool, list[str]]:
    messages: list[str] = []
    ok = True
    dst_logs = plan.dst_run / "LOGS"

    trimmed = plan.trimmed
    if trimmed and sample_per_run > 0:
        count = min(sample_per_run, len(trimmed))
        indices = np.linspace(0, len(trimmed) - 1, count, dtype=int)
        for i in sorted(set(int(j) for j in indices)):
            info = trimmed[i]
            dst = dst_logs / info.name
            try:
                src_header = read_header_any(info.path)
                dst_header = read_header_any(dst)
                if (
                    src_header["line1"] != dst_header["line1"]
                    or src_header["header_names"] != dst_header["header_names"]
                    or src_header["header_values"] != dst_header["header_values"]
                    or src_header["line4"] != dst_header["line4"]
                ):
                    ok = False
                    messages.append(f"FAIL {plan.run}/{info.name}: header changed")
                    continue
                if list(dst_header["columns"]) != plan.columns:
                    ok = False
                    messages.append(
                        f"FAIL {plan.run}/{info.name}: trimmed column order differs"
                    )
                    continue
                a = read_selected(info.path, plan.columns)
                b = read_selected(dst, plan.columns)
                if a.shape != b.shape:
                    ok = False
                    messages.append(
                        f"FAIL {plan.run}/{info.name}: shape {a.shape} != {b.shape}"
                    )
                    continue
                exact = (fmt == "ascii" and precision >= 16) or (
                    fmt == "hdf5" and hdf5_scaleoffset is None
                )
                if exact:
                    equal = np.array_equal(a, b)
                    max_diff = float(np.max(np.abs(a - b))) if a.size else 0.0
                else:
                    equal = bool(np.allclose(a, b, rtol=1e-12, atol=0.0))
                    denom = np.maximum(np.abs(a), 1e-300)
                    max_diff = float(np.max(np.abs(a - b) / denom)) if a.size else 0.0
                if not equal:
                    ok = False
                    messages.append(
                        f"FAIL {plan.run}/{info.name}: values differ "
                        f"(max diff {max_diff:g})"
                    )
            except Exception as exc:  # noqa: BLE001 - report and continue
                ok = False
                messages.append(f"FAIL {plan.run}/{info.name}: {exc}")

    for info in plan.full_infos:
        dst = dst_logs / info.name
        try:
            if hashlib.sha256(Path(info.path).read_bytes()).digest() != hashlib.sha256(
                dst.read_bytes()
            ).digest():
                ok = False
                messages.append(f"FAIL {plan.run}/{info.name}: full copy differs")
        except Exception as exc:  # noqa: BLE001
            ok = False
            messages.append(f"FAIL {plan.run}/{info.name}: {exc}")

    if ok:
        messages.append(f"PASS {plan.run}: {len(trimmed)} trimmed, {len(plan.full)} full")
    return ok, messages


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def parse_columns(args: argparse.Namespace) -> list[str]:
    if args.columns and args.columns_file:
        raise SystemExit("use either --columns or --columns-file, not both")
    if args.columns_file:
        columns: list[str] = []
        for line in Path(args.columns_file).read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                columns.extend(line.replace(",", " ").split())
    elif args.columns:
        columns = [c.strip() for c in args.columns.split(",") if c.strip()]
    else:
        columns = list(DEFAULT_COLUMNS)

    seen: set[str] = set()
    unique: list[str] = []
    for name in columns:
        if name not in seen:
            unique.append(name)
            seen.add(name)
    return unique


def discover_runs(src: Path, only: Sequence[str] | None) -> list[Path]:
    runs = []
    for child in sorted(src.iterdir()):
        if not child.is_dir():
            continue
        if only and not any(fnmatch.fnmatch(child.name, pat) for pat in only):
            continue
        if (child / "LOGS").is_dir():
            runs.append(child)
    return runs


def human_bytes(value: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(value) < 1024.0:
            return f"{value:.1f} {unit}"
        value /= 1024.0
    return f"{value:.1f} PB"


class HelpFormatter(
    argparse.RawDescriptionHelpFormatter,
    argparse.ArgumentDefaultsHelpFormatter,
):
    """Keep epilog line breaks and avoid duplicate default notes."""

    def _get_help_string(self, action: argparse.Action) -> str:
        text = action.help or ""
        if (
            "default:" not in text.lower()
            and action.default not in (None, argparse.SUPPRESS, "")
            and not isinstance(action.default, bool)
        ):
            text += " (default: %(default)s)"
        return text


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Trim MESA LOGS archives to a compact profile column set.",
        formatter_class=HelpFormatter,
        epilog=(
            "examples:\n"
            "  python trim_mesa_archive.py --help\n"
            "  python trim_mesa_archive.py --dry-run\n"
            "  python trim_mesa_archive.py --only '30m-*' --dst archive_trimmed_30m\n"
            "  python trim_mesa_archive.py --format hdf5\n"
            "  python trim_mesa_archive.py --resume\n"
        ),
    )
    parser.add_argument("--src", default="archive", help="source archive root")
    parser.add_argument(
        "--dst",
        default=None,
        help=(
            "destination root (default: <src>_trimmed, or <src>_hdf5 "
            "with --format hdf5)"
        ),
    )
    parser.add_argument(
        "--format",
        choices=("ascii", "hdf5"),
        default="ascii",
        help="trimmed profile storage format",
    )
    parser.add_argument(
        "--columns",
        default=None,
        help=(
            "comma-separated profile columns "
            f"(default: built-in {len(DEFAULT_COLUMNS)}-column set including reactions)"
        ),
    )
    parser.add_argument(
        "--columns-file",
        default=None,
        help="file with one column name per line",
    )
    parser.add_argument(
        "--only",
        nargs="+",
        default=None,
        help="run-name glob patterns to include (default: all runs)",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="worker processes",
    )
    parser.add_argument(
        "--precision",
        type=int,
        default=16,
        choices=range(6, 18),
        metavar="N",
        help="digits after the decimal point in ASCII trimmed data",
    )
    parser.add_argument(
        "--hdf5-compression",
        choices=("gzip", "lzf", "none"),
        default="gzip",
        help="HDF5 compression filter",
    )
    parser.add_argument(
        "--hdf5-level",
        type=int,
        default=4,
        choices=range(0, 10),
        metavar="N",
        help="gzip compression level (0-9)",
    )
    parser.add_argument(
        "--hdf5-scaleoffset",
        type=int,
        default=None,
        metavar="N",
        help="optional HDF5 scaleoffset (decimal digits); reduces precision",
    )
    parser.add_argument(
        "--zams-xc",
        type=float,
        default=0.699,
        help="central H mass fraction defining ZAMS",
    )
    parser.add_argument(
        "--end-ms-xc",
        type=float,
        default=0.05,
        help="central H mass fraction defining the end-MS snapshot",
    )
    parser.add_argument(
        "--no-keep-first",
        dest="keep_first",
        action="store_false",
        help="do not force the first saved profile to stay untrimmed",
    )
    parser.add_argument(
        "--extra-full-models",
        default="",
        help="comma-separated model numbers to keep untrimmed",
    )
    parser.add_argument(
        "--no-profiles-index",
        dest="profiles_index",
        action="store_false",
        help="do not write LOGS/profiles.index",
    )
    parser.add_argument(
        "--verify",
        type=int,
        default=3,
        metavar="N",
        help="sample N trimmed profiles per run and compare values (0 disables)",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="plan and print sizes without writing",
    )
    parser.add_argument(
        "--resume",
        action="store_true",
        help="skip runs with a matching manifest and complete output",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="replace existing run directories in the destination",
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="print only warnings, errors, and the final summary",
    )
    return parser


def parse_extra_models(text: str) -> list[float]:
    if not text:
        return []
    return [float(item) for item in text.replace(",", " ").split() if item]


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    started = time.time()

    src = Path(args.src).expanduser().resolve()
    if args.dst:
        dst = Path(args.dst).expanduser().resolve()
    else:
        suffix = "hdf5" if args.format == "hdf5" else "trimmed"
        dst = src.parent / f"{src.name}_{suffix}"

    hdf5_options = (
        args.hdf5_compression,
        args.hdf5_level,
        args.hdf5_scaleoffset,
    )

    if not src.is_dir():
        raise SystemExit(f"source not found: {src}")
    if dst == src or src in dst.parents:
        raise SystemExit("destination must not be the source or inside it")

    columns = parse_columns(args)
    extra_models = parse_extra_models(args.extra_full_models)
    args.extra_full_models = extra_models

    runs = discover_runs(src, args.only)
    if not runs:
        raise SystemExit(f"no runs found under {src}")

    if dst.exists() and any(dst.iterdir()):
        if not (args.overwrite or args.resume):
            raise SystemExit(
                f"destination is not empty: {dst}\n"
                "use --resume to continue a previous run, or --overwrite to redo it"
            )
    dst.mkdir(parents=True, exist_ok=True)

    if not args.quiet:
        print(f"source:  {src}")
        print(f"dest:    {dst}")
        print(f"runs:    {len(runs)}")
        print(f"columns: {len(columns)}")
        print(f"format:  {args.format}")
        print(f"jobs:    {args.jobs}")
        print()

    # ------------------------------------------------------------------
    # Phase 1: plan
    # ------------------------------------------------------------------
    plans: list[RunPlan] = []
    skipped: list[dict] = []
    planning_start = time.time()
    for i, run in enumerate(runs, 1):
        plan = plan_run(
            run,
            dst / run.name,
            columns,
            args.zams_xc,
            args.end_ms_xc,
            args.keep_first,
            extra_models,
        )
        conf = config_hash(args, plan.columns)
        if args.resume and not args.overwrite:
            manifest = load_valid_manifest(plan, conf)
            if manifest is not None:
                skipped.append(manifest)
                if not args.quiet:
                    print(
                        f"[{i}/{len(runs)}] {run.name}: resume, "
                        f"{manifest['n_trimmed']} trimmed + {manifest['n_full']} full"
                    )
                continue
        plans.append(plan)
        if not args.quiet:
            print(
                f"[{i}/{len(runs)}] {run.name}: "
                f"{len(plan.profiles)} profiles, "
                f"{len(plan.trimmed)} trimmed, {len(plan.full)} full, "
                f"{human_bytes(plan.bytes_in)} -> "
                f"~{human_bytes(plan.estimated_bytes_out(args.precision, args.format))}"
            )
            for warning in plan.warnings:
                print(f"    warning: {warning}")
    planning_elapsed = time.time() - planning_start

    if not args.quiet:
        total_in = sum(p.bytes_in for p in plans)
        total_est = sum(p.estimated_bytes_out(args.precision, args.format) for p in plans)
        print()
        print(
            f"planning: {planning_elapsed:.1f}s, "
            f"{sum(len(p.profiles) for p in plans)} profiles, "
            f"{human_bytes(total_in)} -> ~{human_bytes(total_est)}"
        )
        print()

    if args.dry_run:
        print(json.dumps(
            {
                "runs": len(plans),
                "profiles": sum(len(p.profiles) for p in plans),
                "bytes_in": sum(p.bytes_in for p in plans),
                "estimated_bytes_out": sum(
                    p.estimated_bytes_out(args.precision, args.format) for p in plans
                ),
                "format": args.format,
                "columns": columns,
            },
            indent=2,
        ))
        return 0

    # ------------------------------------------------------------------
    # Phase 2: write
    # ------------------------------------------------------------------
    for plan in plans:
        if plan.dst_run.exists():
            shutil.rmtree(plan.dst_run)
        (plan.dst_run / "LOGS").mkdir(parents=True, exist_ok=True)

    tasks: list[tuple] = []
    task_columns: list[tuple[str, ...]] = []
    for plan in plans:
        dst_logs = plan.dst_run / "LOGS"
        columns_tuple = tuple(plan.columns)
        for info in plan.profiles:
            dst_path = str(dst_logs / info.name)
            if info.name in plan.full:
                tasks.append(("copy", plan.run, info.path, dst_path))
            else:
                tasks.append(("trim", plan.run, info.path, dst_path))
            task_columns.append(columns_tuple)

    sizes: dict[str, int] = {plan.run: 0 for plan in plans}
    failures: list[str] = []
    done = 0
    write_start = time.time()
    batch_size = max(256, args.jobs * 64)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for start in range(0, len(tasks), batch_size):
            batch = tasks[start : start + batch_size]
            futures = [
                pool.submit(
                    run_task,
                    task,
                    task_columns[start + i],
                    args.precision,
                    args.format,
                    hdf5_options,
                )
                for i, task in enumerate(batch)
            ]
            for future in as_completed(futures):
                try:
                    run_name, _name, _kind, size = future.result()
                    sizes[run_name] += size
                    done += 1
                except Exception as exc:  # noqa: BLE001
                    failures.append(str(exc))
                    done += 1
                if not args.quiet and (done % 500 == 0 or done == len(tasks)):
                    elapsed = time.time() - write_start
                    rate = done / elapsed if elapsed > 0 else 0.0
                    print(
                        f"  {done}/{len(tasks)} profiles "
                        f"({rate:.1f}/s, {elapsed:.0f}s)"
                    )

    if failures:
        print("\nworker failures:", file=sys.stderr)
        for message in failures[:20]:
            print(f"  {message}", file=sys.stderr)
        if len(failures) > 20:
            print(f"  ... and {len(failures) - 20} more", file=sys.stderr)
        return 1

    write_elapsed = time.time() - write_start

    # ------------------------------------------------------------------
    # Phase 3: history, index, manifest
    # ------------------------------------------------------------------
    manifests: list[dict] = []
    for plan in plans:
        dst_logs = plan.dst_run / "LOGS"
        if plan.history is not None:
            copy_atomic(str(plan.history), str(dst_logs / "history.data"))
        if args.profiles_index:
            write_profiles_index(plan, dst_logs)
        conf = config_hash(args, plan.columns)
        manifest = write_manifest(
            plan,
            conf,
            sizes.get(plan.run, 0),
            write_elapsed / max(len(plans), 1),
            args.precision,
            args.format,
            hdf5_options,
        )
        manifests.append(manifest)

    # ------------------------------------------------------------------
    # Phase 4: verification
    # ------------------------------------------------------------------
    verification_ok = True
    verification_messages: list[str] = []
    if args.verify > 0:
        if not args.quiet:
            print()
            print(f"verification ({args.verify} profiles per run):")
        for plan in plans:
            ok, messages = verify_run(
                plan,
                args.verify,
                args.precision,
                args.format,
                args.hdf5_scaleoffset,
            )
            verification_ok = verification_ok and ok
            verification_messages.extend(messages)
            for message in messages:
                print(message)

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    summary = {
        "source": str(src),
        "destination": str(dst),
        "columns": columns,
        "format": args.format,
        "precision": args.precision,
        "hdf5_compression": args.hdf5_compression if args.format == "hdf5" else None,
        "hdf5_level": args.hdf5_level if args.format == "hdf5" else None,
        "hdf5_scaleoffset": args.hdf5_scaleoffset if args.format == "hdf5" else None,
        "zams_xc": args.zams_xc,
        "end_ms_xc": args.end_ms_xc,
        "runs_processed": len(plans),
        "runs_skipped": len(skipped),
        "profiles_written": sum(len(p.profiles) for p in plans),
        "bytes_in": sum(m["bytes_in"] for m in manifests + skipped),
        "bytes_out": sum(m["bytes_out"] for m in manifests + skipped),
        "planning_seconds": round(planning_elapsed, 3),
        "write_seconds": round(write_elapsed, 3),
        "verification_ok": verification_ok,
        "verification_messages": verification_messages,
        "manifests": manifests + skipped,
    }
    (dst / "trim_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print()
    print("run                              profiles   in        out       full  warnings")
    for manifest in manifests:
        warnings = len(manifest.get("warnings", []))
        print(
            f"{manifest['run']:32s} "
            f"{manifest['n_profiles']:8d}  "
            f"{human_bytes(manifest['bytes_in']):>8s}  "
            f"{human_bytes(manifest['bytes_out']):>8s}  "
            f"{manifest['n_full']:4d}  {warnings:3d}"
        )
    for manifest in skipped:
        print(
            f"{manifest['run']:32s} "
            f"{manifest['n_profiles']:8d}  "
            f"{human_bytes(manifest['bytes_in']):>8s}  "
            f"{human_bytes(manifest['bytes_out']):>8s}  "
            f"{manifest['n_full']:4d}  {'resumed':>3s}"
        )

    total_in = summary["bytes_in"]
    total_out = summary["bytes_out"]
    print()
    print(
        f"total: {human_bytes(total_in)} -> {human_bytes(total_out)} "
        f"({100.0 * total_out / total_in:.1f}%) in "
        f"{time.time() - started:.0f}s"
    )
    print(f"summary: {dst / 'trim_summary.json'}")
    if args.verify > 0:
        print(f"verification: {'PASS' if verification_ok else 'FAIL'}")
    return 0 if verification_ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
