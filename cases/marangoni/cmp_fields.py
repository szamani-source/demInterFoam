#!/usr/bin/env python3
"""Largest cell-by-cell differences between two runs of the same mesh.
Usage: cmp_fields.py <caseA> <caseB> <time> [field ...]"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "evap"))
import numpy as np
from foamio import field
a, b, t = sys.argv[1:4]
names = sys.argv[4:] or ["U", "T", "alpha.water", "p_rgh"]
for f in names:
    x = field(a, t, f); y = field(b, t, f)
    n = min(len(np.atleast_1d(x)), len(np.atleast_1d(y)))
    d = np.abs(np.asarray(x) - np.asarray(y))
    print("%-12s max|diff| %.3e  (max|value| %.3e)%s" % (f, d.max(), np.abs(y).max(),
          "  bit-identical" if d.max() == 0 else ""))
