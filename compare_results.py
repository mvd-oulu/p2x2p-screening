#!/usr/bin/env python3
"""
Compare a results directory with the reference results of the manuscript.
Numerical columns are compared with a relative tolerance; text columns must
match exactly.

Usage:
    python compare_results.py [results] [reference_results]
"""
import os
import sys

import numpy as np
import pandas as pd


def _read(path):
    try:
        return pd.read_csv(path)
    except pd.errors.EmptyDataError:   # e.g. no decisions outside the bounds
        return pd.DataFrame()


def compare(res="results", ref="reference_results", rtol=1e-6):
    ok = True
    files = sorted(f for f in os.listdir(ref) if f.endswith(".csv"))
    for f in files:
        p = os.path.join(res, f)
        if not os.path.exists(p):
            print(f"MISSING  {f}"); ok = False; continue
        a, b = _read(p), _read(os.path.join(ref, f))
        if a.shape != b.shape or list(a.columns) != list(b.columns):
            print(f"DIFFER   {f}: shape {a.shape} vs {b.shape}"); ok = False; continue
        bad = 0
        for c in a.columns:
            x, y = a[c], b[c]
            if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
                bad += int((~np.isclose(x, y, rtol=rtol, atol=1e-9, equal_nan=True)).sum())
            else:
                bad += int((x.astype(str) != y.astype(str)).sum())
        print(f"{'OK      ' if bad == 0 else 'DIFFER  '} {f}" + (f": {bad} values" if bad else ""))
        ok &= bad == 0
    print("\nAll results match the reference." if ok else "\nSome results differ from the reference.")
    return ok


if __name__ == "__main__":
    sys.exit(0 if compare(sys.argv[1] if len(sys.argv) > 1 else "results",
                          sys.argv[2] if len(sys.argv) > 2 else "reference_results") else 1)
