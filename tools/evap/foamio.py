"""Minimal ASCII OpenFOAM field reader."""
import re, os, numpy as np

def read_field(path):
    s = open(path).read()
    i = s.index('internalField')
    m = re.match(r'internalField\s+uniform\s+([^;]+);', s[i:])
    if m:
        v = m.group(1).strip()
        return ('uniform', np.array([float(x) for x in v.strip('()').split()]) if '(' in v else float(v))
    m = re.match(r'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', s[i:])
    typ, n = m.group(1), int(m.group(2))
    body = s[i + m.end():]
    if typ == 'scalar':
        return np.array(body[:body.index(')')].split(), float)[:n]
    vals = re.findall(r'\(([^()]+)\)', body)[:n]
    return np.array([[float(x) for x in v.split()] for v in vals])

def field(case, t, name, ncell=None):
    r = read_field(os.path.join(case, t, name))
    if isinstance(r, tuple):
        return np.full(ncell, r[1]) if np.isscalar(r[1]) else np.tile(r[1], (ncell, 1))
    return r

def times(case):
    ts = []
    for d in os.listdir(case):
        try:
            ts.append((float(d), d))
        except ValueError:
            pass
    return [d for _, d in sorted(ts)]


def logfile(case):
    """Solver log of a case: log.compressibleDemInterFoam, log.demInterFoam or
    log.evapInterFoam (runs made before the solver was renamed)."""
    import os
    for name in ('log.compressibleDemInterFoam', 'log.demInterFoam', 'log.evapInterFoam'):
        f = os.path.join(case, name)
        if os.path.exists(f):
            return f
    return os.path.join(case, 'log.compressibleDemInterFoam')
