# Nanobiohybrid Insulator for Mg-Ion Batteries: Master Data Packet
**Methods:** CREST (GFN2-xTB / ALPB-THF) -> B3LYP-D3BJ / ma-def2-TZVP / ddCOSMO(THF, eps=7.43)

## 1. Selective Desolvation & Ligand Exchange (in THF)
| Exchange Reaction | CREST dE_exch (kcal/mol) | DFT dE_exch (kcal/mol) | Coordination Change |
| :--- | :---: | :---: | :--- |
| Mg(DME)3^2+ + Betaine -> Mg(DME)2(Bet)^2+ + DME | -13.5 | -7.42 | CN(O)=6 -> CN(O)=6 (Bidentate COO-) |
| Mg(DME)3^2+ + DMA -> Mg(DME)2(DMA)^2+ + DME | +10.8 | +11.33 | CN(O)=6 -> CN(O)=5 (Monodentate C=O) |
| Net Selectivity (Betaine over DMA) | -24.3 | -18.75 | Spontaneous zwitterionic capture |

## 2. Chloride (Cl-) Ion-Pairing & Interfacial Capture
| Ternary State | Mg-Cl (A) | CN(O) | Confs | DFT dE_bind(Cl-) | DFT dE_exch w/ Cl- |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Mg(DME)3^2+ ... Cl- (SSIP) | 4.763 | 6 | 56 | -17.04 | 0.00 (Ref) |
| Mg(DME)2(Bet)Cl+ (CIP) | 2.325 | 5 | 40 | -29.57 | -19.95 |
| Mg(DME)2(DMA)Cl+ (CIP) | 2.332 | 5 | 133 | -45.19 | -16.81 |

## 3. Reductive Stability (UKS B3LYP-D3BJ / ma-def2-TZVP)
| Species | VEA (eV) | E_red (V vs Mg) | Mg Spin | Lig Spin |
| :--- | :---: | :---: | :---: | :---: |
| EC_Ref_Calib | +0.576 | -1.494 | +0.000 | +0.000 |
| Free_DME_Calib | +0.247 | -1.823 | +0.000 | +0.000 |
| Free_DMA_Calib | +0.477 | -1.593 | +0.000 | +0.000 |
| Free_Betaine_Calib | +0.571 | -1.499 | +0.000 | +0.000 |
| Mg(DME)3_2+ | +0.436 | -1.634 | +0.557 | +0.443 |
| Mg(DME)2(DMA)_2+ | +0.892 | -1.178 | +0.024 | +0.976 |
| Mg(DME)2(Betaine)_2+ | +0.654 | -1.416 | +0.153 | +0.847 |
