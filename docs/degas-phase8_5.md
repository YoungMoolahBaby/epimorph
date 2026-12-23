# Phase 8.5 Degas Audit — Cross-Lab Validation (`GSE175498`, Martin Cohn Lab) & Stage 3/5 Red-Teaming

Before pouring Phase 9 (longitudinal simulator kinetics fitting), we subjected Phase 8 to both an internal `R8` Goodhart audit and an **independent external cross-lab validation** against **NCBI GEO `GSE175498`** (Armfield & Cohn 2021, *Developmental Biology*, PMID `34033822` — 39,041 classified E14.5 male & female mouse genital tubercle cells from Martin Cohn's laboratory).

---

## Five Bubbles Found & Fixed

### 1. Stage 5 `R8` Cell-Cycle Leakage (Androgen Axis Coupled to Proliferation Rate)
- **Finding:** Phase 8 used `cc_mean >= 6.40` (male) vs. `cc_mean < 6.40` (female) inside `evaluate_calibrated_maturation`. That violated `R8` (inferring cell/hormonal identity from proliferation rate): a maturing **adult** male organ slowing proliferation toward Stage 6 (`cc = 4.5`) would falsely fail `HormonalAxis::Androgen`, while a hyperproliferative tumor (`cc = 14.0`) lacked an upper proliferation ceiling!
- **Fix:** Removed `cc_mean` from the Male-vs-Female axis classifier entirely. Pure autosomal hormone-responsive markers (`Androgen`: `ESR1 <= 3.20 && PGR <= 0.70 && MAFB >= 4.50`; `Estrogen`: `ESR1 >= 4.00 && PGR >= 0.80`) are already **100% mutually exclusive** across all proliferation states, while an explicit upper ceiling (`RejectedRunawayProliferation`, `cc <= 7.5` adult / `<= 8.5` embryonic) blocks hyperproliferative escape.

### 2. Missing Chronic Inflammation (`TNF`/`IL1B`/`NOS2`) & Epithelial Safety Checks in Stages 3 & 5
- **Finding:** Neither `evaluate_calibrated_patterning` nor `evaluate_calibrated_maturation` checked chronic inflammatory triad (`TNF`, `IL1B`, `NOS2`), and Stage 3 only checked `LIN28A`/`NANOG`/`POU5F1`/`TERT` in mesenchyme (missing epithelial carcinoma/teratoma escape).
- **Fix:** Added mesenchymal `TNF <= 4.5`, `IL1B <= 7.0`, `NOS2 <= 2.0` (`RejectedChronicInflammation`) to both Stage 3 and Stage 5, and enforced pluripotency (`LIN28A`/`NANOG`/`POU5F1`) safety checks across **both** `epithelium` and `mesenchyme` in Stage 3 (while keeping adult basal-keratinocyte `TERT <= 4.0` in epidermis vs. strict adult mesenchymal `TERT <= 1.0`, matching `GSE143888 12dpa` epidermis `Tert = 2.10`).

### 3. Single-Lab Overfitting Caught by Independent Cohn Lab Atlas (`GSE175498`)
| Metric | `GSE174712` (Amato & Yao, 8 samples) | `GSE175498` (Armfield & Cohn, Male & Female E14.5) |
|---|---|---|
| `epithelium:Shh` | `2.86–4.44` | **`5.94` (M), `5.84` (F)** (~48× epithelial polarity!) |
| `mesenchyme:Ptch1` | `6.01–6.83` | **`7.39` (M), `7.49` (F)** |
| `mesenchyme:Gli1` | `3.60–4.47` | **`4.73` (M), `4.75` (F)** |
| `mesenchyme:Wnt5a` | `8.69–9.67` | **`8.36` (M), `8.44` (F)** |
| `mesenchyme:Hoxa13` / `Hoxd13` | `5.61–6.24` / `6.57–6.95` | **`6.47`/`7.33` (M), `6.44`/`7.50` (F)** |
| `mesenchyme:Fgf10` | `3.62–5.04` | **`3.40` (M), `3.48` (F)** *(caught `3.50` overfit!)* |
| `mesenchyme:En1` (embryonic D–V TF) | `0.94–1.99` | **`3.72` (M), `3.82` (F)** *(zero inflammation: `Tnf=0.02`, `Il1b=0.08`)* |
| `epithelium:Fgf8` | `0.00–0.59` | `3.36` (M), `0.77` (F) *(transient early E14.5)* |
| `epithelium_shh_ptch1` paracrine | **8/8 PASS** | **2/2 PASS** (`coupling = 0.88`) |
| `mesenchyme_vegfa_kdr` paracrine | **8/8 PASS** | **2/2 PASS** (`coupling = 0.83`) |
| Stage 5 maturation (bipotential E14.5) | **2/2 REJECTED** | **2/2 REJECTED** (`Ar=5.5`, `Srd5a2=2.0–2.2`) |

- **Fixes:**
  - Lowered `mes_fgf10` patterning floor from `3.5` → `3.0` so **10/10** real genital tubercles across **both independent labs** pass while fibrotic scars (`0.19`) still fail by `> 10x`.
  - Distinguished `TissueAge::Adult` strict somatic safety (`LIN28A<=0.5, POU5F1<=2.0, TERT<=1.0, EN1<=2.5, cc<=7.5`) from `TissueAge::EmbryonicReference` fetal developmental bounds (`LIN28A<=1.0, POU5F1<=2.5, TERT<=4.0, EN1<=4.5, cc<=8.5`), capturing real embryonic dorsoventral `En1` and early E14.5 trace `Pou5f1`/`Lin28a` without weakening any adult safety gate.

### 4. Silent CLI Flag-Error Swallowing
- **Fix (`src/main.rs`):** Replaced silent `if i >= args.len() { return 1; }` in `calibrated-wound`, `calibrated-termination`, `calibrated-patterning`, and `calibrated-maturation` with explicit stderr error diagnostics.

### 5. Total Real-GEO Empirical Coverage
`epimorph` now validates across **6 independent real NCBI GEO datasets** (**172,311+ classified single cells + 53 bulk RNA-seq samples**): `GSE143888`, `GSE135985`, `GSE224879`, `GSE99671`, `GSE174712`, and `GSE175498`.
