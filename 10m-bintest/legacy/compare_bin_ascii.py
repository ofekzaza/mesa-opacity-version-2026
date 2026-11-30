#!/usr/bin/env python3
"""Compare binary_logs output vs MESA ASCII output for the same run.

Usage: python compare_bin_ascii.py [LOGS-dir]
Expects both history.data/history.bin and profile*.data/profile*.bin from the
same run. Reports per-column equality (exact) plus max abs diff.
"""
import glob
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
import mesa_reader as mr  # noqa: E402
from binary_logs.read import BinaryMesaData  # noqa: E402


def load_ascii(path):
    return mr.MesaData(path)


def load_bin(path):
    return BinaryMesaData(path)


def compare_pair(ascii_path, bin_path, label):
    a = load_ascii(ascii_path)
    b = load_bin(bin_path)
    an = list(a.bulk_names)
    bn = list(b.bulk_names)
    print(f"\n=== {label} ===")
    print(f"  ascii: {len(an)} cols, {len(a.bulk_data)} rows | bin: {len(bn)} cols, {len(b.bulk_data)} rows")

    only_a = [c for c in an if c not in bn]
    only_b = [c for c in bn if c not in an]
    if only_a:
        print(f"  columns missing from bin: {only_a}")
    if only_b:
        print(f"  columns only in bin (extras): {only_b}")

    common = [c for c in an if c in bn]
    n_bad = 0
    worst = (None, 0.0)
    for c in common:
        av = np.asarray(a.data(c), dtype=float)
        bv = np.asarray(b.data(c), dtype=float)
        if av.shape != bv.shape:
            print(f"  MISMATCH {c}: shape ascii={av.shape} bin={bv.shape}")
            n_bad += 1
            continue
        same = np.array_equal(av, bv)
        if not same:
            d = np.abs(av - bv)
            mx = float(d.max()) if d.size else 0.0
            if mx > worst[1]:
                worst = (c, mx)
            n_bad += 1
            n = min(3, av.size)
            print(f"  DIFF {c}: maxdiff={mx:.3e} sample ascii={av[:n]} bin={bv[:n]}")
    print(f"  -> {len(common) - n_bad}/{len(common)} common columns EXACT")
    if worst[0] is not None:
        print(f"  worst diff: {worst[0]} max={worst[1]:.3e}")
    return n_bad


def main():
    logs = sys.argv[1] if len(sys.argv) > 1 else "LOGS"
    hs = os.path.join(logs, "history.data")
    hb = os.path.join(logs, "history.bin")
    total_bad = 0
    if os.path.isfile(hs) and os.path.isfile(hb):
        total_bad += compare_pair(hs, hb, "history")
    pa = sorted(glob.glob(os.path.join(logs, "profile*.data")))
    pb = sorted(glob.glob(os.path.join(logs, "profile*.bin")))
    # compare regular profile pairs 1:1; finals (profile_final.*) are reported
    # separately if both exist
    fa_reg = [f for f in pa if "final" not in os.path.basename(f)]
    fb_reg = [f for f in pb if "final" not in os.path.basename(f)]
    if fa_reg and fb_reg:
        for fa, fb in zip(fa_reg, fb_reg):
            total_bad += compare_pair(fa, fb, os.path.basename(fa))
        if len(fa_reg) != len(fb_reg):
            print(f"  NOTE: profile count differs ascii={len(fa_reg)} bin={len(fb_reg)}")
    faf = os.path.join(logs, "profile_final.data")
    fbf = os.path.join(logs, "profile_final.bin")
    if os.path.isfile(faf) and os.path.isfile(fbf):
        total_bad += compare_pair(faf, fbf, "profile_final")
    print(f"\nTOTAL non-exact column comparisons: {total_bad}")
    return 1 if total_bad else 0


if __name__ == "__main__":
    sys.exit(main())
