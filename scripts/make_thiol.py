#!/usr/bin/env python3
"""Thiol (H no S) da A3, mesma regra para cis e trans.
usage: make_thiol.py <mol.inp> <out.inp> <proj> relax|sp [FINAL.xyz]
relax: adiciona o H em S + (0.361, 0.612, -1.136) A (vetor relativo do cis_thiol) e otimiza SO o H (pesados fixos).
sp: singleto (MULTIPLICITY 1, sem UKS), coordenadas do xyz relaxado, ENERGY.
"""
import re, sys
src_path, out, proj, mode = sys.argv[1:5]
src = open(src_path).read()
m = re.search(r"(&COORD\n)(.*?)(\n\s*&END COORD)", src, re.S)
if mode == "relax":
    atoms = [l.split() for l in m[2].split("\n") if l.strip()]
    S = next(a for a in atoms if a[0] == "S")
    v = (0.361, 0.612, -1.136)
    atoms.append(["H"] + ["%.10f" % (float(S[i + 1]) + v[i]) for i in range(3)])
else:
    fin = sys.argv[5]
    atoms = [l.split() for l in open(fin).read().split("\n")[2:] if l.strip()]
body = "\n".join("  %-2s %18s %18s %18s" % tuple(a[:4]) for a in atoms)
s = src[: m.start(2)] + body + src[m.end(2):]
s = re.sub(r"PROJECT\s+\S+", "PROJECT " + proj, s, count=1)
s = re.sub(r"\n\s*UKS\n", "\n", s)
s = re.sub(r"MULTIPLICITY \d+", "MULTIPLICITY 1", s)
s = re.sub(r"RUN_TYPE \w+", "RUN_TYPE " + ("GEO_OPT" if mode == "relax" else "ENERGY"), s)
if mode == "relax":
    n = len(atoms) - 1
    motion = ("&MOTION\n  &CONSTRAINT\n    &FIXED_ATOMS\n      LIST 1..%d\n    &END FIXED_ATOMS\n  &END CONSTRAINT\n"
              "  &GEO_OPT\n    OPTIMIZER BFGS\n    MAX_ITER 200\n    MAX_FORCE 4.5E-4\n  &END GEO_OPT\n&END MOTION\n") % n
    assert s.count("&FORCE_EVAL") == 1
    s = s.replace("&FORCE_EVAL", motion + "&FORCE_EVAL", 1)
open(out, "w").write(s)
print(out, mode, len(atoms), "atomos", "H livre" if mode == "relax" else "SP")
