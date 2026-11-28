"""Repeat-start sampling for the DME-displacement energies (GFN2-xTB/ALPB, xtb only).

For each species the saved geometry is re-optimized (start 0, a consistency check against
v3_thermo.json) and then re-optimized from N randomly displaced copies. This samples nearby
minima; it is NOT a global conformer search. Results are checkpointed, so you can stop
and rerun.

  python3 lc_01_multistart.py --n 6
"""
import argparse, itertools
import numpy as np
from lc_common import *

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=6, help="perturbed starts per species (plus start 0)")
ap.add_argument("--sigma", type=float, nargs=2, default=[0.08, 0.20], help="Cartesian noise range (A)")
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--alpb", default="thf")
a = ap.parse_args()

ck_path = RES / "lc_multistart.json"
ck = load_json(ck_path, {})
if any("same_topology" not in v for d in ck.values() for v in d.values()):
    print("Old-format checkpoint found (no bonding check): archiving it and starting fresh.", flush=True)
    ck_path.rename(ck_path.with_name("lc_multistart.OLD_INVALID.json"))
    ck = {}
for name, q in CHARGE.items():
    syms, xyz0 = read_xyz(BASE / name / "geom.xyz")
    ck.setdefault(name, {})
    for k in range(a.n + 1):
        key = str(k)
        if key in ck[name]:
            continue
        rng = np.random.default_rng(a.seed * 100003 + k * 997 + sum(map(ord, name)))
        sigma = 0.0 if k == 0 else float(rng.uniform(*a.sigma))
        xyz = xyz0 + (rng.normal(0, sigma, xyz0.shape) if k else 0.0)
        wd = WORK / "multistart" / f"{name}_{k}"
        r = run_xtb(wd, syms, xyz, q, a.alpb)
        if r is None:
            print(f"{name} start {k}: xtb FAILED: {log_tail(wd)}", flush=True)
            continue
        s2, x2 = read_xyz(r["xyz"])
        r["same_topology"] = bond_set(s2, x2) == bond_set(syms, xyz0)   # vs the ORIGINAL saved geometry
        r["sigma"] = round(sigma, 3)
        ck[name][key] = r
        save_json(ck_path, ck)
        print(f"{name:16s} start {k}  sigma={sigma:.2f}  E={r['E_Eh']:.6f} Eh  "
              f"conv={r['converged']}  CN={len(r['Mg_O_A'])}  "
              + ("ok" if r["same_topology"] else "REJECTED (bonding changed: different isomer)"), flush=True)

def minima(name, window=5.0):
    runs = [v for v in ck[name].values() if v["converged"] and v.get("same_topology", True)]
    es = sorted({round(v["E_Eh"], 5) for v in runs})
    out = [e for e in es if (e - es[0]) * HARTREE_KCAL <= window]
    return es, out[:3]

def dE(e_cL, e_dme, e_ref, e_L):
    return (e_cL + e_dme - e_ref - e_L) * HARTREE_KCAL

summary = {}
for lig, (cplx, free) in RXN.items():
    base = dE(ck[cplx]["0"]["E_Eh"], ck["DME"]["0"]["E_Eh"], ck["Mg_DME3"]["0"]["E_Eh"], ck[free]["0"]["E_Eh"])
    best = dE(minima(cplx)[0][0], minima("DME")[0][0], minima("Mg_DME3")[0][0], minima(free)[0][0])
    combos = [dE(*c) for c in itertools.product(minima(cplx)[1], minima("DME")[1],
                                                minima("Mg_DME3")[1], minima(free)[1])]
    n_conv = {s: sum(v["converged"] and v.get("same_topology", True) for v in ck[s].values())
              for s in (cplx, "DME", "Mg_DME3", free)}
    summary[lig] = {"dE_start0": round(base, 2), "dE_lowest_minima": round(best, 2),
                    "dE_range_low_lying": [round(min(combos), 2), round(max(combos), 2)],
                    "n_converged_starts": n_conv}
save_json(RES / "lc_multistart_summary.json", summary)
for lig, s_ in summary.items():
    if min(s_["n_converged_starts"].values()) < 3:
        print(f"WARNING {lig}: fewer than 3 accepted starts for some species; treat the range as unreliable")
print("\n=== xTB/ALPB dE (kcal/mol): start-0 should match v3_thermo.json (+23.41, +10.77, -12.35) ===")
for lig, s in summary.items():
    print(f"{lig:15s} start0 {s['dE_start0']:+7.2f} | lowest minima {s['dE_lowest_minima']:+7.2f} | "
          f"range over low-lying minima {s['dE_range_low_lying'][0]:+7.2f} .. {s['dE_range_low_lying'][1]:+7.2f}")
