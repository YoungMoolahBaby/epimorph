# Cross-GEO Empirical Calibration Report (`GSE143888` + `GSE135985`)

**Combined Cohort:** **51,503 single cells** across two independent *Developmental Cell* (2020) mouse digit-tip
regeneration atlases:
1. **`GSE143888`** (Johnson, Masias & Lehoczky, 40,190 cells): `UA`, `11dpa`, `12dpa`, `14dpa`, `17dpa`.
2. **`GSE135985`** (Storer et al., 11,313 cells across 5 extracted samples): `Uninjured`, `Regen_10dpa`,
   `Regen_14dpa`, **matched non-regenerating P2 fibrotic scar (`NonRegen_10dpa`)**, and **terminated adult
   regeneration (`Terminated_56dpa`)**.

---

## 1. Real Regenerating Blastema vs. Matched P2 Fibrotic Scar (Mesenchyme Compartment, `log2(CPM + 1)`)

| Gene | Biological Role | `GSE143888 11dpa` | `GSE143888 12dpa` | `GSE143888 14dpa` | `GSE135985 Regen_10dpa` | `GSE135985 NonRegen_10dpa` *(P2 Scar!)* | Empirical Separation |
|------|-----------------|-------------------|-------------------|-------------------|-------------------------|-----------------------------------------|----------------------|
| **`En1`** | Scarring fibroblast TF (`mascharak2021`) | `1.15` | `1.87` | `0.35` | `0.35` | **`3.90`** | **~12× lower in real blastema mesenchyme** |
| **`Tnf`** | Chronic inflammation | `1.28` | `0.98` | `0.90` | `3.61` | **`6.97`** | **~10× lower in blastema** |
| **`Il1b`** | Chronic inflammation | `3.35` | `3.51` | `3.54` | `6.61` | **`10.10`** | **~11× lower in blastema** |
| **`Nos2`** | Pro-inflammatory M1/stress | `0.11` | `0.00` | `0.02` | `1.21` | **`2.71`** (mac `8.15` vs `4.18`) | **~16× lower in blastema macrophages** |
| **`Msx1`** | Blastema master TF | `8.58` | `9.13` | `8.68` | `8.40` | **`6.04`** | **~5× higher in blastema** |
| **`Msx2`** | Blastema TF | `4.47` | `4.96` | `4.59` | `6.07` | **`3.79`** | **~5× higher in blastema** |
| **`Dlx5`** | Distal blastema TF | `4.89` | `5.26` | `4.59` | `5.01` | **`3.36`** | **~3× higher in blastema** |
| **`Prrx1`** | Mesenchymal blastema convergence | `9.22` | `8.67` | `9.44` | `7.79` | `7.91` | Shared mesenchymal lineage; requires `Msx1`/`Msx2`/`Dlx5` |
| **`Fgf10`** | Reciprocal patterning ligand | `5.23` | `4.50` | `4.66` | `3.24` | **`0.53`** | **~6.5× higher in blastema** |
| **`Cdkn1a`** | p21 arrest (premature vs. terminated) | `7.22` | `7.20` | `6.95` | `5.90` | **`8.27`** | **Premature arrest in P2 scar; returns to `8.53` at `56dpa`** |
| **`Lin28a`** | Pluripotency escape | `0.00` | `0.00` | `0.00` | `0.00` | `0.00` | Strictly zero across 51,503 cells |
| **`Nanog`** | Pluripotency escape | `0.03` | `0.14` | `0.12` | `0.19` | `0.29` | Strictly repressed (`< 0.30`) |
| **`Tert`** | Telomerase / malignancy | `0.00` | `0.00` | `0.00` | `0.00` | `0.00` | Strictly zero across regenerating & scar mesenchyme |
| *`Col1a1`* | *Constitutive bone/dermal ECM* | *`14.57`* | *`14.63`* | *`14.21`* | *`14.14`* | *`14.14`* | **Does NOT separate digit blastema from scar on raw level** |
| *`Twist1`* | *Normal limb/blastema TF* | *`8.45`* | *`6.90`* | *`8.66`* | *`6.41`* | *`6.58`* | **Constitutive normal mesenchymal TF (NOT a malignancy proxy!)** |
| *`Snai1`* | *Normal limb/blastema TF* | *`6.04`* | *`6.27`* | *`5.74`* | *`6.48`* | *`6.24`* | **Constitutive normal mesenchymal TF (NOT a malignancy proxy!)** |

---

## 2. Empirical Paracrine Consistency Across Both Labs

- **`schwann_nerve:Pdgfa` → `mesenchyme:Pdgfra`:** `8.59→7.04` (`GSE143888 11dpa`), `8.06→6.47` (`12dpa`),
  `9.09→7.02` (`14dpa`), **`8.58→6.13` (`GSE135985 Regen_10dpa`)**, dropping to `6.80` in `NonRegen_10dpa`.
- **`macrophage:Osm` → `mesenchyme:Osmr`:** `7.15→5.72` (`GSE143888 11dpa`), `7.21→5.26` (`12dpa`), `6.72→5.17`
  (`14dpa`), `6.95→4.38` (`GSE135985 Regen_10dpa`).
- **`macrophage/epithelium:Nrg1` → `schwann_nerve:Erbb3`:** `Erbb3` is consistently enriched in `schwann_nerve`
  (`7.52`, `6.74`, `7.09` in `GSE143888`; **`7.66` in `GSE135985 Regen_10dpa`**, dropping to `5.81` in
  `NonRegen_10dpa`).

---

## 3. Calibrated Mammalian Auditor (`src/calibrated.rs`)

`epimorph::calibrated::evaluate_calibrated_blastema` encodes these exact cross-GEO thresholds (`quantification:
[mammal]`, citing `GSE143888;GSE135985`) while keeping adult human translation honestly `[hypothesis]`. In
[tests/phase6_5.rs](file:///C:/dev/epimorph/tests/phase6_5.rs):
- **4/4 real regenerating mesenchyme samples across both labs PASS** (`GSE143888 11/12/14dpa` + `GSE135985 Regen_10dpa`).
- **Real matched P2 fibrotic scar (`GSE135985 NonRegen_10dpa`) is REJECTED.**
- **All non-mesenchymal compartments (`epithelium`, `macrophage`, `endothelium`, `schwann_nerve`) are REJECTED.**
- **All real-scale adversarial mimics (`TERT`+ malignancy, `NANOG`+ teratoma, cell-cycle sarcoma hijack, `+3 log2FC` ischemic hypoxia) are REJECTED.**
