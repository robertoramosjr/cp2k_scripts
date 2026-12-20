#!/usr/bin/env python3
"""NEGF input for the trans -S/-S bridge (Au tips + azobenzene) with periodic Au [001] leads.

Device order along z (as in negf_au_bar_smoke.py / AuBar.inp):
  L2 L1 (bulk, atoms 1-16) | L0 (screening, 17-24) | S (scattering = bridge, 25-76)
  | R0 (screening, 77-84) | R1 R2 (bulk, 85-100)
Leads: 2x2-atom fcc [001] bars (4 Au per a, a = 4.078 A), one lateral centre shared by
both leads so the periodic wrap R2 -> L2 is a straight wire. Each contact cell = 2a.
Bridge atoms are shifted in z so that the bottom Au layer sits GAP A above the lead.

Usage: build_negf_bridge_trans.py final.xyz OUTDIR [--gap 2.5] [--cutoff 600] [--rel-cutoff 50]
"""
import argparse
from pathlib import Path

A = 4.078
REPEATS = 2            # a-repeats per contact cell (cell = 2a = 8.156 A, 8 Au)
NLEAD_CELLS = 3        # L2, L1, L0 (and R0, R1, R2)
BASIS = "DZVP-MOLOPT-SR-GTH"


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    atoms = []
    for ln in lines[2:2 + n]:
        p = ln.split()
        atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
    return atoms


def bar(cx, cy, z0, ncell):
    rows = []
    for ic in range(ncell):
        for r in range(REPEATS):
            zc = (ic * REPEATS + r) * A + z0
            for x, y, dz in ((0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)):
                rows.append(("Au", cx - A / 4 + x * A / 2, cy - A / 4 + y * A / 2, zc + dz * A / 2))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("xyz")
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--gap", type=float, default=2.5)
    ap.add_argument("--cutoff", type=float, default=600.0)
    ap.add_argument("--rel-cutoff", type=float, default=50.0)
    ap.add_argument("--project", default="azo_bridge_negf")
    a = ap.parse_args()

    dev = read_xyz(a.xyz)
    au = [d for d in dev if d[0] == "Au"]
    bot = [d for d in au if d[3] < 15.0]
    top = [d for d in au if d[3] > 20.0]
    cx = 0.5 * (sum(d[1] for d in bot) / len(bot) + sum(d[1] for d in top) / len(top))
    cy = 0.5 * (sum(d[2] for d in bot) / len(bot) + sum(d[2] for d in top) / len(top))

    cell_len = REPEATS * A
    # left leads: z in [0, 3*cell_len), top layer at 3*cell_len - a/2
    lead_top = NLEAD_CELLS * cell_len - A / 2
    zmin_dev = min(d[3] for d in dev)
    shift = (lead_top + a.gap) - zmin_dev                  # bridge bottom sits gap above lead top layer
    s_atoms = [(e, x, y, z + shift) for e, x, y, z in dev]
    zmax_dev = max(d[3] for d in s_atoms)
    r0_start = zmax_dev + a.gap
    left = bar(cx, cy, 0.0, NLEAD_CELLS)
    right = bar(cx, cy, r0_start, NLEAD_CELLS)
    lz = r0_start + NLEAD_CELLS * cell_len                 # R2 top layer and L2 bottom layer: spacing a/2 across the wrap

    rows = left + s_atoms + right
    n_l = len(left)            # 24
    n_s = len(s_atoms)         # 52
    n_r = len(right)           # 24
    assert (n_l, n_s, n_r) == (24, 52, 24), (n_l, n_s, n_r)
    coord = "\n".join(f"      {e:<2} {x:12.6f} {y:12.6f} {z:12.6f}" for e, x, y, z in rows)

    # Index ranges (1-based): L2 1-8, L1 9-16, L0 17-24, S 25-76, R0 77-84, R1 85-92, R2 93-100
    s0, s1 = n_l + 1, n_l + n_s
    r0a, r0b = s1 + 1, s1 + 8
    r1a, r1b = r0b + 1, r0b + 8
    r2a, r2b = r1b + 1, r1b + 8
    l2, l1, l0 = "1..8", "9..16", "17..24"
    inp = f"""&GLOBAL
  PROJECT {a.project}
  RUN_TYPE NEGF
  PRINT_LEVEL LOW
  EXTENDED_FFT_LENGTHS .TRUE.
  PREFERRED_DIAG_LIBRARY SL
&END GLOBAL

&NEGF
  ENERGY_LBOUND -1.0
  EPS_DENSITY 1e-5
  INTEGRATION_METHOD SIMPSON
  MAX_SCF 100
  NPROC_POINT 1
  V_SHIFT_MAX_ITERS 100
  &CONTACT
    ELECTRIC_POTENTIAL [eV] 0.0
    REFINE_FERMI_LEVEL
    TEMPERATURE [K] 300.0
    &BULK_REGION
      LIST {l2} {l1}
      &CELL
        LIST {l2}
      &END CELL
      &CELL
        LIST {l1}
      &END CELL
    &END BULK_REGION
    &SCREENING_REGION
      LIST {l0}
    &END SCREENING_REGION
  &END CONTACT
  &CONTACT
    ELECTRIC_POTENTIAL [eV] 0.0
    REFINE_FERMI_LEVEL
    TEMPERATURE [K] 300.0
    &BULK_REGION
      LIST {r1a}..{r1b} {r2a}..{r2b}
      &CELL
        LIST {r1a}..{r1b}
      &END CELL
      &CELL
        LIST {r2a}..{r2b}
      &END CELL
    &END BULK_REGION
    &SCREENING_REGION
      LIST {r0a}..{r0b}
    &END SCREENING_REGION
  &END CONTACT
  &MIXING
    ALPHA 0.2
    METHOD BROYDEN_MIXING
    NBUFFER 8
  &END MIXING
  &PRINT
    &DOS
      FILENAME device
      FROM_ENERGY [eV] -3
      TILL_ENERGY [eV] 3
      N_GRIDPOINTS 121
    &END DOS
    &PROGRAM_RUN_INFO LOW
    &END PROGRAM_RUN_INFO
    &TRANSMISSION
      FILENAME transm
      FROM_ENERGY [eV] -3
      TILL_ENERGY [eV] 3
      N_GRIDPOINTS 121
    &END TRANSMISSION
  &END PRINT
  &SCATTERING_REGION
    LIST {s0}..{s1}
  &END SCATTERING_REGION
&END NEGF

&FORCE_EVAL
  METHOD QUICKSTEP
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    &MGRID
      CUTOFF {a.cutoff:.1f}
      REL_CUTOFF {a.rel_cutoff:.1f}
      NGRIDS 5
    &END MGRID
    &QS
      EPS_DEFAULT 1E-12
    &END QS
    &POISSON
      PERIODIC XYZ
    &END POISSON
    &SCF
      SCF_GUESS ATOMIC
      EPS_SCF 1E-6
      MAX_SCF 400
      ADDED_MOS 30
      &MIXING
        METHOD BROYDEN_MIXING
        ALPHA 0.1
        NBUFFER 20
      &END MIXING
      &SMEAR
        METHOD FERMI_DIRAC
        ELECTRONIC_TEMPERATURE [K] 300.0
      &END SMEAR
      &PRINT
        &RESTART
          FILENAME RESTART
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &XC_FUNCTIONAL PBE
      &END XC_FUNCTIONAL
      &VDW_POTENTIAL
        POTENTIAL_TYPE PAIR_POTENTIAL
        &PAIR_POTENTIAL
          TYPE DFTD3(BJ)
          PARAMETER_FILE_NAME dftd3.dat
          REFERENCE_FUNCTIONAL PBE
        &END PAIR_POTENTIAL
      &END VDW_POTENTIAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
      ABC 22.000000 22.000000 {lz:.6f}
      PERIODIC XYZ
    &END CELL
    &COORD
{coord}
    &END COORD
    &KIND Au
      BASIS_SET {BASIS}
      POTENTIAL GTH-PBE-q11
    &END KIND
    &KIND C
      BASIS_SET {BASIS}
      POTENTIAL GTH-PBE-q4
    &END KIND
    &KIND H
      BASIS_SET {BASIS}
      POTENTIAL GTH-PBE-q1
    &END KIND
    &KIND N
      BASIS_SET {BASIS}
      POTENTIAL GTH-PBE-q5
    &END KIND
    &KIND S
      BASIS_SET {BASIS}
      POTENTIAL GTH-PBE-q6
    &END KIND
  &END SUBSYS
&END FORCE_EVAL
"""
    a.outdir.mkdir(parents=True, exist_ok=True)
    (a.outdir / f"{a.project}.inp").write_text(inp)
    print(f"atoms={len(rows)} lz={lz:.3f} shift={shift:.3f} lateral=({cx:.3f},{cy:.3f}) "
          f"S={s0}..{s1} R0={r0a}..{r0b} R1={r1a}..{r1b} R2={r2a}..{r2b}")


if __name__ == "__main__":
    main()
