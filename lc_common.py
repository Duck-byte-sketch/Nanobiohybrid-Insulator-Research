"""Shared helpers for the light-compute scripts (xtb only; fine for a 2-core Codespace)."""
import json, math, re, subprocess
from pathlib import Path
import numpy as np

HARTREE_KCAL = 627.509474
BASE = Path("v3_thermo_hess")           # holds <species>/geom.xyz written by cb_01_thermo.py
RES = Path("results")
WORK = Path("lc_work")
CHARGE = {"DME": 0, "Methoxyethanol": 0, "DMA": 0, "Betaine": 0,
          "Mg_DME3": 2, "Mg_DME2_MeOEt": 2, "Mg_DME2_DMA": 2, "Mg_DME2_Betaine": 2}
# ligand -> (complex with that ligand, free ligand); reference complex is Mg_DME3, free DME
RXN = {"Methoxyethanol": ("Mg_DME2_MeOEt", "Methoxyethanol"),
       "DMA": ("Mg_DME2_DMA", "DMA"),
       "Betaine": ("Mg_DME2_Betaine", "Betaine")}

def read_xyz(path):
    L = Path(path).read_text().strip().splitlines()
    n = int(L[0])
    syms = [l.split()[0] for l in L[2:2 + n]]
    xyz = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    return syms, xyz

def write_xyz(path, syms, xyz, comment=""):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write(f"{len(syms)}\n{comment}\n")
        for s, (x, y, z) in zip(syms, xyz):
            f.write(f"{s:2s} {x:14.8f} {y:14.8f} {z:14.8f}\n")

def mg_o_distances(syms, xyz, cut=2.4):
    if "Mg" not in syms:
        return []
    mg = xyz[syms.index("Mg")]
    return sorted(round(float(np.linalg.norm(xyz[i] - mg)), 3)
                  for i, s in enumerate(syms) if s == "O" and np.linalg.norm(xyz[i] - mg) < cut)

COV_R = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}

def bond_set(syms, xyz, factor=1.3):
    """Covalent bonds among H/C/N/O atoms (index pairs). Mg and Cl are ignored on purpose."""
    idx = [i for i, s in enumerate(syms) if s in COV_R]
    out = set()
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            i, j = idx[a], idx[b]
            if np.linalg.norm(xyz[i] - xyz[j]) < factor * (COV_R[syms[i]] + COV_R[syms[j]]):
                out.add((i, j))
    return out

def run_xtb(workdir, syms, xyz, charge, alpb="thf", opt=True):
    """GFN2-xTB/ALPB tight optimization (or single point if opt=False). Returns dict or None."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    for stale in ("xtbopt.xyz", "xtbopt.log"):
        (workdir / stale).unlink(missing_ok=True)
    write_xyz(workdir / "geom.xyz", syms, xyz)
    cmd = ["xtb", "geom.xyz", "--alpb", alpb, "--chrg", str(charge)] + (["--opt", "tight"] if opt else [])
    p = subprocess.run(cmd, cwd=workdir, capture_output=True, text=True)
    (workdir / "xtb.log").write_text(p.stdout + "\n" + p.stderr)
    m = re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh", p.stdout)
    if not m or (opt and not (workdir / "xtbopt.xyz").exists()):
        return None
    out_xyz = workdir / ("xtbopt.xyz" if opt else "geom.xyz")
    s2, x2 = read_xyz(out_xyz)
    return {"E_Eh": float(m[-1]),
            "converged": ("GEOMETRY OPTIMIZATION CONVERGED" in p.stdout) if opt else True,
            "Mg_O_A": mg_o_distances(s2, x2),
            "bonds_same": bond_set(s2, x2) == bond_set(syms, xyz) if opt else True,
            "xyz": str(out_xyz)}

def log_tail(workdir, n=2):
    try:
        L = [l.strip() for l in (Path(workdir) / "xtb.log").read_text().splitlines() if l.strip()]
        return " | ".join(L[-n:])
    except Exception:
        return "(no log)"

def load_json(path, default):
    p = Path(path)
    return json.loads(p.read_text()) if p.exists() else default

def save_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2))
