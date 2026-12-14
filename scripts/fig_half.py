#!/usr/bin/env python3
"""Vista lateral das meias-pontes -SH (cis relaxada; trans em andamento) e medidas.
Uso: ~/miniforge3/envs/figs/bin/python fig_half.py"""
import os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

B = os.path.expanduser('~/work_cp2k/azo-au-bridge')
RAD = {'Au': 1.15, 'S': 0.62, 'C': 0.45, 'N': 0.45, 'H': 0.25}
COL = {'Au': '#e8b923', 'S': '#f4e04d', 'C': '#4a4a4a', 'N': '#2b5fd9', 'H': '#e6e6e6'}

def last(path):
    L = open(path).read().split('\n'); n = int(L[0])
    s = max(i for i in range(0, len(L) - n - 1, n + 2) if L[i].strip())
    rows = [l.split() for l in L[s + 2:s + 2 + n]]
    return [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows]), s // (n + 2)

def measure(tag, el, P):
    mol = range(28, len(el)); top = P[14:28]
    s = next(i for i in mol if el[i] == 'S')
    far = max((i for i in mol if el[i] == 'H'), key=lambda i: np.linalg.norm(P[i] - P[s]))
    c = min((i for i in mol if el[i] == 'C'), key=lambda i: np.linalg.norm(P[i] - P[far]))
    d = {'S_H': np.linalg.norm(P[far] - P[s]), 'S_C': np.linalg.norm(P[c] - P[s]),
         'Au_S': np.linalg.norm(P[:14] - P[s], axis=1).min(),
         'top_H': np.linalg.norm(top - P[far], axis=1).min(),
         'top_C': min(np.linalg.norm(top - P[i], axis=1).min() for i in mol if el[i] == 'C'),
         'apex': top[:, 2].min() - P[:14, 2].max()}
    print(tag, {k: round(float(v), 2) for k, v in d.items()})
    return d, s, far

def draw(ax, el, P, s, far, title, d, view):
    x, z, depth = P[:, view[0]] - P[s, view[0]], P[:, 2], P[:, view[1]]
    items = []
    for i in range(len(el)):
        for j in range(i + 1, len(el)):
            a, b = sorted((el[i], el[j])); r = np.linalg.norm(P[i] - P[j])
            cut = {('C','C'):1.65, ('C','H'):1.25, ('C','N'):1.6, ('N','N'):1.45, ('C','S'):1.95, ('Au','S'):2.7}.get((a, b))
            if cut and r < cut: items.append(((depth[i] + depth[j]) / 2, 'b', i, j))
    items += [(depth[i], 'a', i, None) for i in range(len(el))]
    for k, (_, kind, i, j) in enumerate(sorted(items, key=lambda t: t[0])):
        if kind == 'b': ax.plot([x[i], x[j]], [z[i], z[j]], color='#666', lw=3, zorder=k, solid_capstyle='round')
        else: ax.add_patch(Circle((x[i], z[i]), RAD[el[i]], fc=COL[el[i]], ec='black', lw=0.6, zorder=k))
    t = 14 + int(np.argmin(np.linalg.norm(P[14:28] - P[far], axis=1)))
    ax.plot([x[far], x[t]], [z[far], z[t]], ls='--', color='#d1495b', lw=1.6, zorder=999)
    ax.text((x[far] + x[t]) / 2 + 0.4, (z[far] + z[t]) / 2, f"H···Au\n{d['top_H']:.2f} Å", color='#d1495b', fontsize=11, zorder=1000)
    ax.text(x[s] + 1.3, z[s] - 0.3, f"S–Au {d['Au_S']:.2f} Å", fontsize=10, zorder=1000)
    ax.set_title(title, fontsize=13); ax.set_aspect('equal'); ax.axis('off'); ax.autoscale_view()

data = [('cis: relaxada', f'{B}/opt-half-sh-cis_dzvp-molopt_pbe/cis_sh_half-FINAL-1_248.xyz'),
        ('trans: EM ANDAMENTO (não convergida)', f'{B}/opt-half-sh-trans_dzvp-molopt_pbe/trans_sh_half-pos-1.xyz')]
fig, ax = plt.subplots(1, 2, figsize=(11, 8.5), dpi=150, sharey=True)
for a, (title, path) in zip(ax, data):
    el, P, k = last(path)
    d, s, far = measure(title, el, P)
    mol = P[28:]; view = (0, 1) if np.ptp(mol[:, 0]) >= np.ptp(mol[:, 1]) else (1, 0)
    draw(a, el, P, s, far, title, d, view)
lim = [ax[0].dataLim, ax[1].dataLim]
for a in ax: a.set_ylim(min(l.y0 for l in lim) - 0.5, max(l.y1 for l in lim) + 0.5)
fig.suptitle('Meia-ponte Au–S–azobenzeno (CP2K, PBE-D3)', fontsize=14)
fig.tight_layout()
fig.savefig(os.path.join(B, 'figures', 'half_sh.png'))
