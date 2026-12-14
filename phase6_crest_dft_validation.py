import os
os.environ["OMP_NUM_THREADS"] = "18"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json, time
from pathlib import Path
from pyscf import dft, gto

HARTREE_TO_KCAL = 627.5094740631
OUT_FILE = Path("results/crest_dft_validation.json")
results = json.loads(OUT_FILE.read_text(encoding="utf-8")) if OUT_FILE.exists() else {}

TARGETS = [
    ("free_DME",                       "biohybrid_screen_v2/free_DME/xtbopt.xyz",                              0),
    ("free_Amide_DMA",                 "biohybrid_screen_v2/free_Amide_DMA/xtbopt.xyz",                        0),
    ("free_MeOEt",                     "biohybrid_screen_v2/complex_Mg_DME2_Methoxyethanol/input.xyz",                               0),
    ("free_Cl",                        "lc_work/counterion/Cl_free/xtbopt.xyz",                               -1),
    ("free_Zwitterion_Bet",            "hc_work/crest_exact/free_Zwitterion_Bet/crest_best.xyz",               0),
    ("complex_Mg_DME2_DME",            "hc_work/crest_exact/complex_Mg_DME2_DME/crest_best.xyz",               2),
    ("complex_Mg_DME2_Zwitterion_Bet", "hc_work/crest_exact/complex_Mg_DME2_Zwitterion_Bet/crest_best.xyz",    2),
    ("complex_Mg_DME2_Amide_DMA",      "hc_work/crest_exact/complex_Mg_DME2_Amide_DMA/crest_best.xyz",         2),
    ("counterion_Mg_DME3_Cl_0",        "hc_work/crest_exact/counterion_Mg_DME3_Cl_0/crest_best.xyz",           1),
    ("counterion_Mg_DME2_Betaine_Cl_1","hc_work/crest_exact/counterion_Mg_DME2_Betaine_Cl_1/crest_best.xyz",  1),
    ("counterion_Mg_DME2_DMA_Cl_1",    "hc_work/crest_exact/counterion_Mg_DME2_DMA_Cl_1/crest_best.xyz",      1),
    ("counterion_Mg_DME2_MeOEt_Cl_2",  "hc_work/crest_exact/counterion_Mg_DME2_MeOEt_Cl_2/crest_best.xyz",    1),
]

def load_xyz_str(path):
    lines = Path(path).read_text(encoding="utf-8").strip().splitlines()
    it = iter(lines)
    n = int(next(it).strip())
    next(it)
    return "\n".join(next(it) for _ in range(n))

def run_sp_dft(name, xyz_path, charge, basis="ma-def2-tzvp", eps=7.43):
    if name in results and "E_dft_Eh" in results[name]:
        print(f"[SKIP] {name}: E_dft = {results[name]['E_dft_Eh']:.8f} Eh", flush=True)
        return results[name]["E_dft_Eh"]

    p = Path(xyz_path)
    if not p.exists():
        if name == "free_Cl":
            xyz_str = "Cl 0.0 0.0 0.0"
        elif name == "free_MeOEt":
            alt = list(Path("lc_work").glob("*Me*OEt*/xtbopt.xyz"))
            assert alt, f"Missing {xyz_path}"
            xyz_str = load_xyz_str(alt[0])
        else:
            print(f"[MISSING] {xyz_path}", flush=True)
            return None
    else:
        xyz_str = load_xyz_str(p)

    t0 = time.time()
    print(f"[{time.strftime('%H:%M:%S')}] Running B3LYP-D3BJ/{basis}/ddCOSMO(THF): {name} (chrg={charge})", flush=True)

    mol = gto.M(atom=xyz_str, basis=basis, charge=charge, spin=0, verbose=0)
    mf = dft.RKS(mol)
    mf.max_memory = 4000
    mf.direct_scf = True
    mf.xc = "b3lyp"
    mf.disp = "d3bj"
    mf = mf.ddCOSMO()
    mf.with_solvent.eps = eps
    mf.conv_tol = 1e-6
    mf.max_cycle = 150
    e_tot = float(mf.kernel())
    dt = time.time() - t0

    results[name] = {
        "xyz_path": str(xyz_path),
        "basis": basis,
        "solvation": f"ddCOSMO(eps={eps})",
        "charge": charge,
        "converged": bool(mf.converged),
        "E_dft_Eh": round(e_tot, 8),
        "elapsed_sec": round(dt, 1),
    }
    OUT_FILE.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"[{time.strftime('%H:%M:%S')}] Done {name} in {dt:.1f}s | conv={mf.converged} | E_dft={e_tot:.8f} Eh", flush=True)
    return e_tot

def main():
    for name, path, chrg in TARGETS:
        run_sp_dft(name, path, chrg)

    req_no_cl = ["complex_Mg_DME2_DME", "free_DME", "free_Zwitterion_Bet", "complex_Mg_DME2_Zwitterion_Bet", "free_Amide_DMA", "complex_Mg_DME2_Amide_DMA"]
    if all(k in results for k in req_no_cl):
        e_mg_dme3 = results["complex_Mg_DME2_DME"]["E_dft_Eh"]
        e_dme     = results["free_DME"]["E_dft_Eh"]
        e_bet     = results["free_Zwitterion_Bet"]["E_dft_Eh"]
        e_mg_bet  = results["complex_Mg_DME2_Zwitterion_Bet"]["E_dft_Eh"]
        e_dma     = results["free_Amide_DMA"]["E_dft_Eh"]
        e_mg_dma  = results["complex_Mg_DME2_Amide_DMA"]["E_dft_Eh"]

        de_bet = (e_mg_bet + e_dme - e_mg_dme3 - e_bet) * HARTREE_TO_KCAL
        de_dma = (e_mg_dma + e_dme - e_mg_dme3 - e_dma) * HARTREE_TO_KCAL

        thermo = {
            "dE_exch_Betaine_kcal": round(de_bet, 2),
            "dE_exch_DMA_kcal": round(de_dma, 2),
            "selectivity_Bet_over_DMA_kcal": round(de_bet - de_dma, 2),
        }

        if all(k in results for k in ["free_Cl", "counterion_Mg_DME3_Cl_0", "counterion_Mg_DME2_Betaine_Cl_1", "counterion_Mg_DME2_DMA_Cl_1"]):
            e_cl         = results["free_Cl"]["E_dft_Eh"]
            e_mg_dme3_cl = results["counterion_Mg_DME3_Cl_0"]["E_dft_Eh"]
            e_mg_bet_cl  = results["counterion_Mg_DME2_Betaine_Cl_1"]["E_dft_Eh"]
            e_mg_dma_cl  = results["counterion_Mg_DME2_DMA_Cl_1"]["E_dft_Eh"]

            thermo["E_bind_Cl_MgDME3_kcal"]    = round((e_mg_dme3_cl - e_mg_dme3 - e_cl) * HARTREE_TO_KCAL, 2)
            thermo["E_bind_Cl_MgBet_kcal"]     = round((e_mg_bet_cl  - e_mg_bet  - e_cl) * HARTREE_TO_KCAL, 2)
            thermo["E_bind_Cl_MgDMA_kcal"]     = round((e_mg_dma_cl  - e_mg_dma  - e_cl) * HARTREE_TO_KCAL, 2)
            thermo["dE_exch_with_Cl_Bet_kcal"] = round((e_mg_bet_cl + e_dme - e_mg_dme3_cl - e_bet) * HARTREE_TO_KCAL, 2)
            thermo["dE_exch_with_Cl_DMA_kcal"] = round((e_mg_dma_cl + e_dme - e_mg_dme3_cl - e_dma) * HARTREE_TO_KCAL, 2)

        results["summary_thermodynamics"] = thermo
        OUT_FILE.write_text(json.dumps(results, indent=2), encoding="utf-8")
        print("\n=== DFT-VALIDATED THERMODYNAMICS SUMMARY ===")
        print(json.dumps(thermo, indent=2))

if __name__ == "__main__":
    main()
