#!/usr/bin/env python3
"""Two-anchor trans bridge from the relaxed single-anchor (-SH) half-bridge.

The free para H (highest H along z) becomes a second thiolate S (1.77 A along C-H);
electrodes are kept exactly as in the input geometry. Closed shell (no UKS).

usage: make_bridge_sh.py <half.inp> <half_geometry.xyz> <out.inp>
"""
import re
import sys

import numpy as np

src_path, xyz_path, out = sys.argv[1:4]
atoms = [l.split() for l in open(xyz_path).read().split("\n")[2:] if l.strip()]
el = [a[0] for a in atoms]
xyz = np.array([[float(v) for v in a[1:4]] for a in atoms])
h = max((i for i, e in enumerate(el) if e == "H"), key=lambda i: xyz[i, 2])
c = min((i for i, e in enumerate(el) if e == "C"), key=lambda i: np.linalg.norm(xyz[i] - xyz[h]))
u = (xyz[h] - xyz[c]) / np.linalg.norm(xyz[h] - xyz[c])
s_pos = xyz[c] + 1.77 * u
el = [e for i, e in enumerate(el) if i != h] + ["S"]
xyz = np.vstack([np.delete(xyz, h, axis=0), s_pos])
assert el[:28] == ["Au"] * 28 and el.count("S") == 2 and el.count("H") == 8

val = {"Au": 11, "C": 4, "H": 1, "N": 5, "S": 6}
nel = sum(val[e] for e in el)
assert nel % 2 == 0, nel
au, mol = xyz[:28], xyz[28:]
d = np.linalg.norm(au[:, None] - mol[None], axis=2)
for sym in ("S", "H", "C", "N"):
    print("min Au-%s %.3f" % (sym, d[:, [i for i, e in enumerate(el[28:]) if e == sym]].min()))
for i, e in enumerate(el):
    if e == "S":
        print("S atom %d nearest Au %.3f" % (i + 1, np.linalg.norm(au - xyz[i], axis=1).min()))
print("atoms", len(el), "electrons", nel, "apex gap z %.3f" % (au[14:, 2].min() - au[:14, 2].max()))

body = "\n".join("      %-2s %14.6f %14.6f %14.6f" % ((e,) + tuple(p)) for e, p in zip(el, xyz))
s = open(src_path).read()
s, n = re.subn(r"(&COORD\n).*?(\n\s*&END COORD)", lambda m: m[1] + body + m[2], s, flags=re.S)
assert n == 1
for old, new in (("PROJECT trans_sh_half", "PROJECT trans_sh_bridge"), ("    UKS\n", ""),
                 ("    MULTIPLICITY 2\n", ""), ("EXTRAPOLATION USE_GUESS", "EXTRAPOLATION USE_PREV_P"),
                 ("ADDED_MOS 10", "ADDED_MOS 30"), ("ALPHA 0.2", "ALPHA 0.1"), ("NBUFFER 8", "NBUFFER 20")):
    assert s.count(old) == 1, old
    s = s.replace(old, new)
open(out, "w").write(s)
