#!/usr/bin/env python3
"""Strong-scaling summary: wall time per step (ClockTime, steps 4..N) and RSS growth per step per process.
usage: scaling_stats.py <dir with <name>_np<N> cases>"""
import os, re, sys, numpy as np
W = sys.argv[1]
rows = []
for d in sorted(os.listdir(W)):
    m = re.match(r'(.+)_np(\d+)$', d)
    if not m: continue
    log = open(os.path.join(W, d, 'log.run')).read()
    ct = [float(x) for x in re.findall(r'ClockTime = ([\d.]+)', log)]
    if len(ct) < 6: continue
    tps = (ct[-1] - ct[3]) / (len(ct) - 4)
    mem = []
    for l in open(os.path.join(W, d, 'mem.log')):
        p = l.split()
        if len(p) >= 2: mem.append((int(p[-1]), np.mean([int(x) for x in p[:-1]]), sum(int(x) for x in p[:-1])))
    mem = np.array(mem)
    k = mem[:, 0] >= 4
    g = np.polyfit(mem[k, 0], mem[k, 1], 1)[0] / 1024 if k.sum() > 2 else float('nan')
    rows.append((m.group(1), int(m.group(2)), tps, mem[:, 2].max() / 1024**2, g))
base = {r[0]: r[2] for r in rows if r[1] == 1}
print('%-8s %3s %10s %8s %10s %12s' % ('case', 'np', 's/step', 'speedup', 'peakGB', 'MB/step/proc'))
for n, p, t, pk, g in rows:
    b = base.get(n)
    print('%-8s %3d %10.2f %8s %10.2f %12.2f' % (n, p, t, '%.2f' % (b / t) if b else '-', pk, g))
