#!/usr/bin/env python3
"""Build A3 property inputs (PDOS, density cube, Mulliken/Hirshfeld) for a half-bridge:
complex, Au-only and molecule-only single points in the same cell/grid (for delta-rho).

usage: make_half_props.py <opt_dir> <out_dir> <tag>
  opt_dir holds <tag>_sh_half.inp, *FINAL*.xyz and <tag>_sh_half-RESTART.wfn (finished GEO_OPT).
  Atoms 1-28 are Au, 29-end the molecule (thiolate radical: doublet).
"""
import glob
import os
import re
import sys

opt, out, tag = sys.argv[1:4]
src = open(os.path.join(opt, f"{tag}_sh_half.inp")).read()
finals = glob.glob(os.path.join(opt, "*FINAL*.xyz"))
assert len(finals) == 1, finals
atoms = open(finals[0]).read().split("\n")[2:]
atoms = [l for l in atoms if l.strip()]
assert all(l.split()[0] == "Au" for l in atoms[:28]) and "Au" not in {l.split()[0] for l in atoms[28:]}
wfn = os.path.relpath(os.path.join(opt, f"{tag}_sh_half-RESTART.wfn"), out)
assert os.path.isfile(os.path.join(out, wfn)) or os.path.isfile(os.path.join(opt, f"{tag}_sh_half-RESTART.wfn"))

os.makedirs(out, exist_ok=True)
for part, sub, mult in (("cplx", atoms, 2), ("au", atoms[:28], 1), ("mol", atoms[28:], 2)):
    s = src[: src.index("&MOTION")] + src[src.index("&FORCE_EVAL") :]
    s = s.replace(f"PROJECT {tag}_sh_half", f"PROJECT {tag}_{part}").replace("RUN_TYPE GEO_OPT", "RUN_TYPE ENERGY")
    s = re.sub(r"(&COORD\n).*?(\n\s*&END COORD)", lambda m: m[1] + "\n".join(sub) + m[2], s, flags=re.S)
    s = s.replace("MULTIPLICITY 2", f"MULTIPLICITY {mult}")
    s = s.replace("ADDED_MOS 10", "ADDED_MOS 30").replace("ALPHA 0.2", "ALPHA 0.1").replace("NBUFFER 8", "NBUFFER 20")
    if part == "cplx":
        s = s.replace("SCF_GUESS ATOMIC", "SCF_GUESS RESTART")
        s = s.replace("  &DFT\n", f"  &DFT\n    WFN_RESTART_FILE_NAME {wfn}\n", 1)
    kinds = {l.split()[0] for l in sub}
    for k in ("Au", "C", "H", "N", "S"):
        if k not in kinds:
            s = re.sub(rf"\n\s*&KIND {k}\n.*?&END KIND", "", s, flags=re.S)
    ldos = ""
    if part == "cplx":  # molecule and anchor S
        ldos = f"        &LDOS\n          LIST 29..{len(atoms)}\n        &END LDOS\n"
        ldos += "".join(f"        &LDOS\n          LIST {i}\n        &END LDOS\n"
                        for i, l in enumerate(atoms, 1) if l.split()[0] == "S")
    prn = ("    &PRINT\n      &DOS\n        NLUMO 30\n        &PDOS\n        &END PDOS\n" + ldos +
           "      &END DOS\n      &E_DENSITY_CUBE\n        STRIDE 1 1 1\n      &END E_DENSITY_CUBE\n"
           "      &MULLIKEN\n      &END MULLIKEN\n      &HIRSHFELD\n      &END HIRSHFELD\n    &END PRINT\n")
    s = s.replace("  &END DFT\n", prn + "  &END DFT\n", 1)
    open(os.path.join(out, f"{tag}_{part}.inp"), "w").write(s)
    print(part, len(sub), "atoms, multiplicity", mult)
