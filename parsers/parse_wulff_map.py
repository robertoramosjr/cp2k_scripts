#!/usr/bin/env python3
"""
parse_wulff_map.py -- step 10: morphological transformation map (selective facet stabilization).

Reads the gammas of parse_surface_energy.py (best termination per plane) and,
for each {hkl} family, lowers ONLY that family's gamma (gamma_hkl -> s * gamma_hkl,
s < 1) until the family covers a target fraction of the Wulff area (default 25, 50,
75 %), the other gammas unchanged. s is found by bisection (the area fraction grows
monotonically as s decreases). A target the family already reaches in the free
Wulff shape is skipped (it would need raising gamma, not stabilization).

Same idea as the "morphological transformation map" of facet-stabilization studies
(free Wulff in the centre, one arm per facet); here the arm steps are defined by the
area fraction reached, so the criterion is reproducible.

Writes <out-dir>/wulff_map.json (s, effective gamma and area fractions per shape)
and one transparent PNG per shape (no text, same view and length scale for all
shapes of the phase, V = 1000 A^3; c axis up), the free Wulff shape, a legend PNG
and a preview grid wulff_map_preview.png.

  python ~/work_cp2k/cp2k_scripts/parsers/parse_wulff_map.py \\
      --slabs-dir slabs_studies --bulk-json 03_cellopt/bulk.json --out-dir wulff_map --label tetragonal
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from core import cp2k_blocks as cb  # noqa: E402
from parse_growth_shape import V_REF, facet_areas, frame, shape  # noqa: E402


def tag(hkl):
    return "".join(str(x).replace("-", "m") for x in hkl)


def brace(hkl):
    return "{" + "".join(str(x) for x in hkl) + "}"


def build(N, G, fam, target_fam, s):
    d = G.copy()
    for i, f in enumerate(fam):
        if f == target_fam:
            d[i] *= s
    v, hull = shape(N, d)
    k = (V_REF / hull.volume) ** (1 / 3)
    v = v * k
    hull = ConvexHull(v)
    area = facet_areas(hull, N, d * k)
    return v, hull, area


def fractions(area, fam, families):
    tot = area.sum()
    return {f: float(sum(area[i] for i in range(len(fam)) if fam[i] == f) / tot) for f in families}


def solve_s(N, G, fam, f, target, tol=1e-4):
    lo, hi = 1e-3, 1.0  # frac(lo) >= target > frac(hi)
    if fractions(build(N, G, fam, f, lo)[2], fam, [f])[f] < target:
        return None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if fractions(build(N, G, fam, f, mid)[2], fam, [f])[f] >= target:
            lo = mid
        else:
            hi = mid
    return lo


def render(fn, v, N, fam, cols, view, L):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    right = np.cross([0, 0, 1.0], view)
    right /= np.linalg.norm(right)
    up = np.cross(view, right)
    light = np.array([0.4, -0.3, 1.0])
    light /= np.linalg.norm(light)
    hull = ConvexHull(v)
    faces = {}
    for simp, eq in zip(hull.simplices, hull.equations):
        faces.setdefault(int(np.argmax(N @ eq[:3])), set()).update(int(j) for j in simp)
    fig = plt.figure(figsize=(4, 4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    for i, ids in faces.items():
        n = N[i]
        if n @ view <= 1e-9:
            continue
        ids = sorted(ids)
        c = v[ids].mean(axis=0)
        e1, e2, _ = frame(n)
        ids = [j for _, j in sorted(zip([np.arctan2((v[j] - c) @ e2, (v[j] - c) @ e1) for j in ids], ids))]
        P = v[ids]
        shade = 0.55 + 0.45 * max(0.0, n @ light)
        col = np.clip(np.array(cols[fam[i]][:3]) * shade, 0, 1)
        ax.add_patch(Polygon(np.c_[P @ right, P @ up], closed=True, fc=col, ec="k", lw=0.7, joinstyle="round"))
    ax.set_xlim(-L, L)
    ax.set_ylim(-L, L)
    ax.set_aspect("equal")
    fig.savefig(fn, dpi=300, transparent=True)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--slabs-dir", required=True)
    p.add_argument("--bulk-json", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--label", default="phase", help="Prefix of the PNG names.")
    p.add_argument("--targets", type=float, nargs="+", default=[0.25, 0.50, 0.75])
    p.add_argument("--elev", type=float, default=20.0)
    p.add_argument("--azim", type=float, default=35.0)
    a = p.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pymatgen.analysis.wulff import WulffShape

    sd = Path(a.slabs_dir)
    od = Path(a.out_dir)
    od.mkdir(parents=True, exist_ok=True)
    se = json.loads((sd / "surface_energies.json").read_text())
    bulk = json.loads(Path(a.bulk_json).read_text())
    lat = cb.read_structure(bulk["relaxed_cif"]).lattice
    best = {tuple(int(x) for x in k.strip("()").split(",")): g for k, g in se["best_per_plane"].items()}
    ws = WulffShape(lat, list(best), list(best.values()))
    N = np.array([f.normal / np.linalg.norm(f.normal) for f in ws.facets])
    G = np.array([f.e_surf for f in ws.facets])
    fam = [tuple(f.miller) for f in ws.facets]
    families = list(best)
    cols = dict(zip(families, plt.cm.tab10.colors))  # same colours as growth_shapes.png

    v0, _, area0 = build(N, G, fam, None, 1.0)
    f0 = fractions(area0, fam, families)
    shapes = [dict(name=f"{a.label}_wulff_livre", family=None, target=None, s=1.0,
                   gamma_eff=None, area_fraction=f0, _v=v0)]
    print(f"free Wulff: " + ", ".join(f"{brace(f)} {f0[f] * 100:.1f}%" for f in families))
    print(f"\n{'family':<10}{'gamma':>7}{'free':>7}{'target':>8}{'s':>8}{'gamma_eff':>10}")
    for f in families:
        for t in a.targets:
            if f0[f] >= t:
                print(f"{brace(f):<10}{best[f]:7.3f}{f0[f] * 100:6.1f}%{t * 100:7.0f}%   skipped (already >= target)")
                continue
            s = solve_s(N, G, fam, f, t)
            if s is None:
                print(f"{brace(f):<10}{best[f]:7.3f}{f0[f] * 100:6.1f}%{t * 100:7.0f}%   unreachable")
                continue
            v, _, area = build(N, G, fam, f, s)
            fr = fractions(area, fam, families)
            print(f"{brace(f):<10}{best[f]:7.3f}{f0[f] * 100:6.1f}%{t * 100:7.0f}%{s:8.3f}{s * best[f]:10.3f}")
            shapes.append(dict(name=f"{a.label}_{tag(f)}_area{round(t * 100):02d}", family=str(f), target=t,
                               s=float(s), gamma_eff=float(s * best[f]), area_fraction=fr, _v=v))

    el, az = np.radians(a.elev), np.radians(a.azim)
    view = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
    for r in shapes:
        r["_v"] = r["_v"] - r["_v"].mean(axis=0)
    L = 1.05 * max(np.linalg.norm(r["_v"], axis=1).max() for r in shapes)
    for r in shapes:
        render(od / f"{r['name']}.png", r["_v"], N, fam, cols, view, L)

    fig = plt.figure(figsize=(1.6 * len(families), 0.5))
    hs = [plt.Rectangle((0, 0), 1, 1, fc=cols[f], ec="k", lw=0.6) for f in families]
    fig.legend(hs, [brace(f) for f in families], loc="center", ncol=len(families), frameon=False, fontsize=11)
    fig.savefig(od / f"legenda_{a.label}.png", dpi=300, transparent=True)
    plt.close(fig)

    # preview: free Wulff in column 0 of row 0, one row per family
    nt = len(a.targets)
    fig, axs = plt.subplots(len(families) + 1, nt, figsize=(2.4 * nt, 2.4 * (len(families) + 1)))
    for ax in axs.flat:
        ax.axis("off")
    axs[0][0].imshow(plt.imread(od / f"{a.label}_wulff_livre.png"))
    axs[0][0].set_title("Wulff livre", fontsize=8)
    for r in shapes[1:]:
        i = families.index(tuple(int(x) for x in r["family"].strip("()").split(",")))
        j = a.targets.index(r["target"])
        axs[i + 1][j].imshow(plt.imread(od / f"{r['name']}.png"))
        axs[i + 1][j].set_title(f"{brace(families[i])} {r['target'] * 100:.0f}%  s={r['s']:.2f}", fontsize=8)
    fig.tight_layout()
    fig.savefig(od / "wulff_map_preview.png", dpi=110)
    plt.close(fig)

    out = [{k: (v if k != "area_fraction" else {str(kk): vv for kk, vv in v.items()})
            for k, v in r.items() if not k.startswith("_")} for r in shapes]
    (od / "wulff_map.json").write_text(json.dumps(dict(V_ref_A3=V_REF, gammas=se["best_per_plane"],
                                                       targets=a.targets, shapes=out), indent=1))
    print(f"\n[INFO] {len(shapes)} PNG + legend + preview + wulff_map.json in {od}")


if __name__ == "__main__":
    main()
