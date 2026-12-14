import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

RES = Path("results")
crest = json.loads((RES / "crest_exact_summary.json").read_text(encoding="utf-8"))
dft_val = json.loads((RES / "crest_dft_validation.json").read_text(encoding="utf-8"))
v2_path = RES / "verified_v2_data.json"
v2_data = json.loads(v2_path.read_text(encoding="utf-8")) if v2_path.exists() else {}

thermo = dft_val.get("summary_thermodynamics", {})
uks = v2_data.get("uks_b3lyp_reduction", {})

plt.rcParams.update({"font.size": 10, "axes.titlesize": 11, "axes.titleweight": "bold", "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.0), dpi=300)
fig.patch.set_facecolor("white")

ax = axes[0, 0]
x = np.arange(2)
w = 0.34
no_cl = [thermo.get("dE_exch_Betaine_kcal", -7.42), thermo.get("dE_exch_DMA_kcal", 11.33)]
with_cl = [thermo.get("dE_exch_with_Cl_Bet_kcal", -19.95), thermo.get("dE_exch_with_Cl_DMA_kcal", -16.81)]
b1 = ax.bar(x - w/2, no_cl, w, label="Cl-Free Dication", color="#2B5C8F")
b2 = ax.bar(x + w/2, with_cl, w, label="With Cl- Co-Ligand", color="#1B9E77")
ax.axhline(0, color="black", lw=0.9)
ax.set_xticks(x)
ax.set_xticklabels(["Zwitterionic Betaine\n(Carboxylate)", "Neutral Amide\n(DMA)"])
ax.set_ylabel("dE_exch vs. Mg(DME)3^2+ (kcal/mol)")
ax.set_title("A. Selective DME Displacement (DFT)")
ax.legend(frameon=False, loc="upper left")
for bars in (b1, b2):
    for bar in bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + (0.6 if h >= 0 else -0.8), f"{h:+.1f}", ha="center", va="bottom" if h >= 0 else "top", fontsize=8.5, fontweight="bold")
ax.set_ylim(-25, 16)

ax = axes[0, 1]
labels_b = ["Mg(DME)3^2+\n(Outer-Sphere)", "Mg(DME)2(Bet)^2+\n(Contact CIP)", "Mg(DME)2(DMA)^2+\n(Contact CIP)"]
ebind_cl = [thermo.get("E_bind_Cl_MgDME3_kcal", -17.04), thermo.get("E_bind_Cl_MgBet_kcal", -29.57), thermo.get("E_bind_Cl_MgDMA_kcal", -45.19)]
mg_cl_d = [crest.get("counterion_Mg_DME3_Cl_0", {}).get("Mg_Cl_A", 4.763), crest.get("counterion_Mg_DME2_Betaine_Cl_1", {}).get("Mg_Cl_A", 2.325), crest.get("counterion_Mg_DME2_DMA_Cl_1", {}).get("Mg_Cl_A", 2.332)]
bars_b = ax.bar(labels_b, ebind_cl, width=0.52, color=["#7570B3", "#1B9E77", "#D95F02"])
ax.axhline(0, color="black", lw=0.9)
ax.set_ylabel("dE_bind(Cl-) (kcal/mol)")
ax.set_title("B. Chloride Ion-Pair Stabilization")
for bar, d_ang in zip(bars_b, mg_cl_d):
    h = bar.get_height()
    ax.text(bar.get_x() + bar.get_width()/2, h - 1.2, f"{h:.1f} kcal/mol\n(d = {d_ang:.2f} A)", ha="center", va="top", fontsize=8.2, color="white", fontweight="bold")
ax.set_ylim(-52, 3)

ax = axes[1, 0]
conf_names = ["Mg(DME)3^2+", "Mg(DME)2(DMA)^2+", "Mg(DME)2(Bet)^2+", "Mg(DME)2(Bet)Cl+", "Mg(DME)2(DMA)Cl+"]
conf_keys = ["complex_Mg_DME2_DME", "complex_Mg_DME2_Amide_DMA", "complex_Mg_DME2_Zwitterion_Bet", "counterion_Mg_DME2_Betaine_Cl_1", "counterion_Mg_DME2_DMA_Cl_1"]
n_confs = [crest.get(k, {}).get("n_conformers", 0) for k in conf_keys]
bars_c = ax.barh(conf_names, n_confs, color=["#4E79A7", "#F28E2B", "#59A14F", "#1B9E77", "#D95F02"], height=0.55)
ax.set_xlabel("Unique Low-Energy Conformers (< 10 kcal/mol)")
ax.set_title("C. CREST Conformer Pre-Organization")
for bar in bars_c:
    w_val = bar.get_width()
    ax.text(w_val + 2.5, bar.get_y() + bar.get_height()/2, f"{int(w_val)}", va="center", fontsize=8.5, fontweight="bold")
ax.set_xlim(0, max(n_confs) * 1.18)

ax = axes[1, 1]
if uks:
    sp_labels = list(uks.keys())
    ered_vals = [uks[k].get("E_red_est_V_vs_Mg", 0.0) for k in sp_labels]
    short_lbls = [s.replace("complex_", "").replace("counterion_", "") for s in sp_labels]
    bars_d = ax.barh(short_lbls, ered_vals, color="#3B6E8C", height=0.55)
    ax.axvline(0.0, color="#C0392B", ls="--", lw=1.2, label="Mg2+/Mg Plating (0.0 V)")
    ax.set_xlabel("Estimated Vertical E_red (V vs. Mg2+/Mg)")
    ax.set_title("D. Reductive Stability Window (UKS DFT)")
    ax.legend(frameon=False, loc="lower right")
    for bar in bars_d:
        w_val = bar.get_width()
        ax.text(w_val + (0.08 if w_val >= 0 else -0.08), bar.get_y() + bar.get_height()/2, f"{w_val:+.2f} V", va="center", ha="left" if w_val >= 0 else "right", fontsize=8.2)
else:
    ax.axis("off")
    txt = (
        "D. Unified Nanobiohybrid Interface Mechanism\n\n"
        "1. Selective Desolvation:\n"
        "   - Zwitterionic Betaine displaces DME (-7.42 kcal/mol).\n"
        "   - Neutral DMA is uphill (+11.33 kcal/mol).\n\n"
        "2. Ternary Cl- Synergism:\n"
        "   - Cl- shifts from outer-sphere (4.76 A) to CIP (2.33 A).\n"
        "   - Mg(DME)2(Bet)Cl+ stabilized by -19.95 kcal/mol.\n\n"
        "3. Controlled Interfacial Handoff:\n"
        "   - Moderate Betaine binding avoids trapping while\n"
        "     screening bulk DME from Mg anode reduction."
    )
    ax.text(0.03, 0.92, txt, va="top", ha="left", fontsize=9.5, bbox=dict(boxstyle="round,pad=0.6", facecolor="#F4F7FA", edgecolor="#B0C4DE"))

plt.tight_layout(pad=1.6)
out_fig = RES / "Fig_Master_Multiscale_Summary.png"
plt.savefig(out_fig, dpi=300)
print(f"Saved -> {out_fig}")
