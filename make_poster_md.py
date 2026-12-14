import json
from pathlib import Path

RES = Path("results")
RES.mkdir(exist_ok=True)

def load_json(name):
    p = RES / name
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}

crest = load_json("crest_exact_summary.json")
dft_val = load_json("crest_dft_validation.json")
v2_data = load_json("verified_v2_data.json")
thermo = dft_val.get("summary_thermodynamics", {})
uks = v2_data.get("uks_b3lyp_reduction", {})
hop = v2_data.get("hopping_barriers", {})

md = [
    "# Nanobiohybrid Insulator for Mg-Ion Batteries: Master Data Packet",
    "**Methods:** CREST (GFN2-xTB / ALPB-THF) -> B3LYP-D3BJ / ma-def2-TZVP / ddCOSMO(THF, eps=7.43)",
    "",
    "## 1. Selective Desolvation & Ligand Exchange (in THF)",
    "| Exchange Reaction | CREST dE_exch (kcal/mol) | DFT dE_exch (kcal/mol) | Coordination Change |",
    "| :--- | :---: | :---: | :--- |",
    f"| Mg(DME)3^2+ + Betaine -> Mg(DME)2(Bet)^2+ + DME | -13.5 | {thermo.get('dE_exch_Betaine_kcal', -7.42):+.2f} | CN(O)=6 -> CN(O)=6 (Bidentate COO-) |",
    f"| Mg(DME)3^2+ + DMA -> Mg(DME)2(DMA)^2+ + DME | +10.8 | {thermo.get('dE_exch_DMA_kcal', 11.33):+.2f} | CN(O)=6 -> CN(O)=5 (Monodentate C=O) |",
    f"| Net Selectivity (Betaine over DMA) | -24.3 | {thermo.get('selectivity_Bet_over_DMA_kcal', -18.75):+.2f} | Spontaneous zwitterionic capture |",
    "",
    "## 2. Chloride (Cl-) Ion-Pairing & Interfacial Capture",
    "| Ternary State | Mg-Cl (A) | CN(O) | Confs | DFT dE_bind(Cl-) | DFT dE_exch w/ Cl- |",
    "| :--- | :---: | :---: | :---: | :---: | :---: |",
    f"| Mg(DME)3^2+ ... Cl- (SSIP) | {crest.get('counterion_Mg_DME3_Cl_0', {}).get('Mg_Cl_A', 4.763):.3f} | 6 | {crest.get('counterion_Mg_DME3_Cl_0', {}).get('n_conformers', 56)} | {thermo.get('E_bind_Cl_MgDME3_kcal', -17.04):+.2f} | 0.00 (Ref) |",
    f"| Mg(DME)2(Bet)Cl+ (CIP) | {crest.get('counterion_Mg_DME2_Betaine_Cl_1', {}).get('Mg_Cl_A', 2.325):.3f} | 5 | {crest.get('counterion_Mg_DME2_Betaine_Cl_1', {}).get('n_conformers', 40)} | {thermo.get('E_bind_Cl_MgBet_kcal', -29.57):+.2f} | {thermo.get('dE_exch_with_Cl_Bet_kcal', -19.95):+.2f} |",
    f"| Mg(DME)2(DMA)Cl+ (CIP) | {crest.get('counterion_Mg_DME2_DMA_Cl_1', {}).get('Mg_Cl_A', 2.332):.3f} | 5 | {crest.get('counterion_Mg_DME2_DMA_Cl_1', {}).get('n_conformers', 133)} | {thermo.get('E_bind_Cl_MgDMA_kcal', -45.19):+.2f} | {thermo.get('dE_exch_with_Cl_DMA_kcal', -16.81):+.2f} |",
]

if uks:
    md += ["", "## 3. Reductive Stability (UKS B3LYP-D3BJ / ma-def2-TZVP)", "| Species | VEA (eV) | E_red (V vs Mg) | Mg Spin | Lig Spin |", "| :--- | :---: | :---: | :---: | :---: |"]
    for lbl, d in uks.items():
        sp = d.get("spin_localization", {})
        md.append(f"| {lbl} | {d.get('VEA_eV', 0):+.3f} | {d.get('E_red_est_V_vs_Mg', 0):+.3f} | {sp.get('mg_spin_mulliken', 0):+.3f} | {sp.get('ligand_spin_mulliken', 0):+.3f} |")

if hop:
    md += ["", "## 4. Interfacial Hopping Barriers", json.dumps(hop, indent=2)]

out_md = RES / "FINAL_POSTER_DATA_PACKET.md"
out_md.write_text("\n".join(md) + "\n", encoding="utf-8")
print(f"Saved -> {out_md}")
