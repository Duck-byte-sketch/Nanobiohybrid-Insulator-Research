"""Assemble the updated manuscript Table 1 (markdown) from existing result files."""
from lc_common import *

v2 = load_json(RES / "verified_v2_data.json", {})
th = load_json(RES / "v3_thermo.json", {}).get("exchange", {})
ms = load_json(RES / "lc_multistart_summary.json", {})
ci = load_json(RES / "lc_counterion_summary.json", {}).get("dE_with_Cl", {})
dft = v2.get("swap_energies", {})
names = {"Methoxyethanol": "Methoxyethanol", "DMA": "DMA_amide", "Betaine": "Betaine"}

rows = ["| Ligand | dE xTB | dG xTB | thermal corr. | dE DFT | dG composite (DFT dE + xTB corr.) | xTB dE, lowest accepted minima (range) | xTB dE with Cl- (mixes exchange and Cl- binding) |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |"]
for lig, key in names.items():
    t, d = th.get(lig, {}), dft.get(key, {})
    comp = round(d["dft_tzvp_pcm_kcal"] + t["ddG_corr"], 2) if d and t else "n/a"
    rng = ms.get(lig, {}).get("dE_range_low_lying"); low = ms.get(lig, {}).get("dE_lowest_minima")
    rows.append(f"| {lig} | {t.get('dE_kcal','n/a'):+} | {t.get('dG_kcal','n/a'):+} | {t.get('ddG_corr','n/a'):+} | "
                f"{d.get('dft_tzvp_pcm_kcal','n/a'):+} | {comp:+} | "
                + (f"{low:+} ({rng[0]:+} to {rng[1]:+})" if rng else "not run") + " | "
                + (f"{ci[lig]['dE_with_Cl']:+}" if lig in ci else "not run") + " |")
text = "\n".join(rows)
(RES / "table1_update.md").write_text(text + "\n")
print(text)
