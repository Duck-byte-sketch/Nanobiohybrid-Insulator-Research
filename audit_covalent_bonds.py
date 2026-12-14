import math
from pathlib import Path

COV_RADII = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}
TOL = 0.45  # Angstrom tolerance above sum of covalent radii

def read_first_xyz(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    atoms = []
    for line in lines[2 : 2 + n]:
        p = line.split()
        atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
    return atoms

def covalent_edges(atoms):
    edges = set()
    for i in range(len(atoms)):
        el1, x1, y1, z1 = atoms[i]
        if el1 not in COV_RADII:
            continue
        for j in range(i + 1, len(atoms)):
            el2, x2, y2, z2 = atoms[j]
            if el2 not in COV_RADII:
                continue
            d = math.dist((x1, y1, z1), (x2, y2, z2))
            if d <= COV_RADII[el1] + COV_RADII[el2] + TOL:
                edges.add((i, j, el1, el2))
    return edges

REF_MAP = {
    "hop_pure_bet_start": "relaxed_hop_v2/pure_bet_fwd_0/xtbopt.xyz",
    "hop_pure_bet_end": "relaxed_hop_v2/pure_bet_fwd_14/xtbopt.xyz",
    "hop_hybrid_dma_start": "relaxed_hop_v2/hybrid_dma_fwd_0/xtbopt.xyz",
    "hop_hybrid_dma_end": "relaxed_hop_v2/hybrid_dma_fwd_14/xtbopt.xyz",
    "counterion_Mg_DME3_Cl_0": "lc_work/counterion/Mg_DME3_Cl_0/xtbopt.xyz",
    "counterion_Mg_DME2_Betaine_Cl_1": "lc_work/counterion/Mg_DME2_Betaine_Cl_1/xtbopt.xyz",
    "counterion_Mg_DME2_DMA_Cl_1": "lc_work/counterion/Mg_DME2_DMA_Cl_1/xtbopt.xyz",
    "counterion_Mg_DME2_MeOEt_Cl_2": "lc_work/counterion/Mg_DME2_MeOEt_Cl_2/xtbopt.xyz",
}

for name, ref_path in REF_MAP.items():
    if not Path(ref_path).exists():
        continue
    ref_edges = covalent_edges(read_first_xyz(ref_path))
    cand = Path(f"hc_work/crest_exact/{name}/crest_best.xyz")
    status = "FINAL"
    if not cand.exists():
        live = sorted(Path("/tmp").glob(f"crest_{name}_*/crest_rotamers_0.xyz"))
        if not live:
            live = sorted(Path("/tmp").glob(f"crest_{name}_*/crest_conformers.xyz"))
        if not live:
            print(f"{name:32s} | PENDING (still in initial MTD)")
            continue
        cand = live[-1]
        status = "LIVE_TMP"

    cur_edges = covalent_edges(read_first_xyz(cand))
    broken = ref_edges - cur_edges
    formed = cur_edges - ref_edges
    if not broken and not formed:
        print(f"{name:32s} | [{status:8s}] PASS (0 covalent bond changes)")
    else:
        print(f"{name:32s} | [{status:8s}] ALERT! Broken={broken}, Formed={formed}")
