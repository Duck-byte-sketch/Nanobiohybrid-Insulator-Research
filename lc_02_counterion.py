"""Chloride ion-pair variants (GFN2-xTB/ALPB, charge +1).

Cl- is placed 2.35 A from Mg at the most open of many random directions; the 4 most open
placements per complex are optimized and the lowest kept. The result is labelled
'contact' (Mg-Cl < 3.0 A) or 'outer-sphere'. A saturated six-coordinate [Mg(DME)3]2+ may
keep Cl- outside, whereas five-coordinate complexes bind it directly, so the 'dE with Cl-'
below mixes ligand exchange with chloride binding. The chloride binding energies are
printed separately so the two effects can be read apart.

  python3 lc_02_counterion.py
"""
import argparse
import numpy as np
from lc_common import *

ap = argparse.ArgumentParser()
ap.add_argument("--keep", type=int, default=4)
ap.add_argument("--r", type=float, default=2.35)
ap.add_argument("--alpb", default="thf")
ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()

def place_anion(syms, xyz, r, keep, rng, n_cand=400):
    mg = xyz[syms.index("Mg")]
    others = np.array([x for s, x in zip(syms, xyz) if s != "Mg"])
    u = rng.normal(size=(n_cand, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    clear = np.array([np.min(np.linalg.norm(others - (mg + r * v), axis=1)) for v in u])
    chosen = []
    for i in np.argsort(-clear):
        if all(float(u[i] @ u[j]) < 0.8 for j in chosen):
            chosen.append(i)
        if len(chosen) == keep:
            break
    return [mg + r * u[i] for i in chosen]

ck_path = RES / "lc_counterion.json"
ck = load_json(ck_path, {})
if any(k.endswith("+Cl") and "site" not in v for k, v in ck.items()):
    print("Old-format counterion checkpoint found: archiving it and starting fresh.", flush=True)
    ck_path.rename(ck_path.with_name("lc_counterion.OLD_INVALID.json"))
    ck = {}
th = load_json(RES / "v3_thermo.json", {}).get("species", {})

if "Cl-" not in ck:
    r = run_xtb(WORK / "counterion" / "Cl_free", ["Cl"], np.zeros((1, 3)), -1, a.alpb, opt=False)
    if r is None:
        raise SystemExit("could not compute the free Cl- energy; see lc_work/counterion/Cl_free/xtb.log")
    ck["Cl-"] = {"E_Eh": r["E_Eh"]}
    save_json(ck_path, ck)
for name in ("DME", "Methoxyethanol", "DMA", "Betaine"):
    if name not in ck:
        s, x = read_xyz(BASE / name / "geom.xyz")
        r = run_xtb(WORK / "counterion" / f"{name}_free", s, x, 0, a.alpb)
        ck[name] = {"E_Eh": r["E_Eh"], "converged": r["converged"]}
        save_json(ck_path, ck)

for name in ("Mg_DME3", "Mg_DME2_MeOEt", "Mg_DME2_DMA", "Mg_DME2_Betaine"):
    key = name + "+Cl"
    if key in ck:
        continue
    syms, xyz = read_xyz(BASE / name / "geom.xyz")
    rng = np.random.default_rng(a.seed + sum(map(ord, name)))
    best = None
    for j, pos in enumerate(place_anion(syms, xyz, a.r, a.keep, rng)):
        wd = WORK / "counterion" / f"{name}_Cl_{j}"
        r = run_xtb(wd, syms + ["Cl"], np.vstack([xyz, pos]), 1, a.alpb)
        if r is None or not r["converged"] or not r["bonds_same"]:
            why = "failed" if r is None else ("unconverged" if not r["converged"] else "bonding changed")
            print(f"{key} placement {j}: {why} {log_tail(wd) if r is None else ''}", flush=True)
            continue
        s2, x2 = read_xyz(r["xyz"])
        r["Mg_Cl_A"] = round(float(np.linalg.norm(x2[s2.index("Cl")] - x2[s2.index("Mg")])), 3)
        r["site"] = "contact" if r["Mg_Cl_A"] < 3.0 else "outer-sphere"
        print(f"{key:22s} placement {j}  E={r['E_Eh']:.6f}  Mg-Cl={r['Mg_Cl_A']} ({r['site']})  CN(O)={len(r['Mg_O_A'])}", flush=True)
        if best is None or r["E_Eh"] < best["E_Eh"]:
            best = r
    if best:
        ck[key] = best
        save_json(ck_path, ck)

print("\n=== Chloride binding to each dication (kcal/mol, xTB/ALPB; more negative = tighter) ===")
out = {}
for name in ("Mg_DME3", "Mg_DME2_MeOEt", "Mg_DME2_DMA", "Mg_DME2_Betaine"):
    k = name + "+Cl"
    if k in ck and name in th and "Cl-" in ck:
        b = (ck[k]["E_Eh"] - th[name]["E_Eh"] - ck["Cl-"]["E_Eh"]) * HARTREE_KCAL
        out.setdefault("binding", {})[name] = {"E_bind_Cl_kcal": round(b, 1), "Mg_Cl_A": ck[k]["Mg_Cl_A"], "site": ck[k]["site"],
                                               "CN_O": len(ck[k]["Mg_O_A"])}
        print(f"{name:16s} {b:8.1f}   Mg-Cl {ck[k]['Mg_Cl_A']} A ({ck[k]['site']}), CN(O)={len(ck[k]['Mg_O_A'])}")

print("\n=== dE (kcal/mol): [Mg(DME)3 Cl]+ + L -> [Mg(DME)2(L) Cl]+ + DME  (mixes exchange with Cl- binding) ===")
thermo = load_json(RES / "v3_thermo.json", {}).get("exchange", {})
for lig, (cplx, fr) in RXN.items():
    if all(k in ck for k in (cplx + "+Cl", "Mg_DME3+Cl", "DME", fr)):
        d = (ck[cplx + "+Cl"]["E_Eh"] + ck["DME"]["E_Eh"] - ck["Mg_DME3+Cl"]["E_Eh"] - ck[fr]["E_Eh"]) * HARTREE_KCAL
        out.setdefault("dE_with_Cl", {})[lig] = {"dE_with_Cl": round(d, 2), "dE_no_Cl": thermo.get(lig, {}).get("dE_kcal")}
        print(f"{lig:15s} with Cl- {d:+7.2f} | without {thermo.get(lig, {}).get('dE_kcal')}")
save_json(RES / "lc_counterion_summary.json", out)
