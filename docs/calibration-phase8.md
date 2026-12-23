# Phase 8 Empirical Calibration Report — Embryonic Genital Tubercle Atlas (`GSE174712`)

## Dataset & Provenance
- **Source:** NCBI GEO **`GSE174712`** — Amato & Yao (2021), *"Developmental and sexual dimorphic atlas of the prenatal mouse external genitalia at the single cell level"*, *PNAS* (`PMID: 34155146`).
- **Processed Cohort:** **81,767 single cells** across 8 independent 10x Cell Ranger v3 samples spanning bipotential patterning (`E14.5`), early sexual differentiation (`E16.5`), and sexually differentiated penis vs. clitoris (`E18.5`, with independent biological replicates `M1`/`M2` and `F1`/`F2` for holdout testing).
- **Compact Fixtures (`fixtures/geo/GSE174712/`):** 8 marker-stratified compartment TSVs (`compartments_*_log2cpm.tsv`, ~3.9 KB each) + 1 combined 8-sample longitudinal TSV (`whole_gt_timecourse_log2cpm.tsv`, 5.8 KB), all normalized over exact genome-wide UMI counts.

---

## Key Real-Biology Findings

### 1. Stage 3 Organ Specificity: Epithelial `Shh` Polarity vs. Digit Tips
| Sample | `epi:Shh` | `mes:Shh` | `mes:Ptch1` | `mes:Gli1` | `mes:Wnt5a` | `mes:Fgf10` | `epi:Fgfr2` | `mes:Hoxa13` | `mes:Hoxd13` | `epi:Fgf8` |
|---|---|---|---|---|---|---|---|---|---|---|
| `E14.5_M1` (GT) | **2.86** | 0.08 | 6.74 | 4.39 | 9.36 | 4.31 | 6.69 | 5.96 | 6.88 | 0.00 |
| `E14.5_F1` (GT) | **2.90** | 0.03 | 6.83 | 4.47 | 9.27 | 4.40 | 6.45 | 5.86 | 6.85 | 0.00 |
| `E16.5_M1` (GT) | **3.51** | 0.15 | 6.31 | 4.04 | 9.53 | 4.45 | 6.85 | 6.24 | 6.95 | 0.00 |
| `E16.5_F1` (GT) | **3.04** | 0.11 | 6.49 | 4.20 | 9.56 | 4.77 | 7.06 | 5.79 | 6.76 | 0.00 |
| `E18.5_M1` (GT) | **3.44** | 0.04 | 6.01 | 3.60 | 9.01 | 3.62 | 7.02 | 5.88 | 6.75 | 0.00 |
| `E18.5_M2` (GT) | **3.19** | 0.24 | 6.41 | 4.24 | 8.69 | 4.14 | 6.84 | 5.61 | 6.57 | 0.00 |
| `E18.5_F1` (GT) | **4.44** | 0.09 | 6.13 | 4.09 | 9.67 | 4.46 | 6.83 | 6.10 | 6.62 | 0.59 |
| `E18.5_F2` (GT) | **3.52** | 0.21 | 6.55 | 4.36 | 9.46 | 5.04 | 7.25 | 5.91 | 6.70 | 0.00 |
| **Digit Tip (`GSE143888 12dpa`)** | **`0.00`** | `0.00` | `5.04` | `3.32` | `8.17` | `6.14` | `6.43` | `4.27` | `5.75` | `0.00` |

- **Urethral-plate `Shh` restriction:** In embryonic genital tubercle, `Shh` is secreted exclusively by the narrow midline endodermal urethral plate (~10–15% of total epithelium), yielding pooled `epithelium:Shh = 2.86–4.44` (`> 20–80x` higher than `mesenchyme:Shh = 0.03–0.24` and completely absent `0.00` in digit tips).
- **Cohn (2011) `Fgf8` divergence confirmed:** `epithelium:Fgf8` is near zero (`0.00–0.59`) throughout E14.5–E18.5, confirming our `R9` divergent ortholog warning (`cohn2011`).
- **5/9 Paracrine Axes Now Empirically Calibrated (`[mammal]`):**
  - `epithelium_shh_ptch1` (`GSE174712`, `min_ligand: 0.35`, `min_coupling: 0.55`, passes **8/8** real GT samples, rejects **100%** of digit tips & autocrine mimics).
  - `mesenchyme_vegfa_kdr` (`GSE174712`, Stage 4 angiogenic coupling `0.96–0.97`).
  - `mesenchyme_fgf10_fgfr2` & `schwann_pdgfa_pdgfra` independently replicate `GSE143888` inside genital tubercle.
  - `mesenchyme_ngf_ntrk1` independently replicates `schwann_nerve:NTRK1 = 0.00`, confirming `Ntrk1` transcription resides in distant DRG sensory somata.

### 2. Stage 5 Either-Sex Maturation: Why `AR` mRNA Alone Is a Goodhart Trap
| Mesenchyme Sample | `Ar` | `Srd5a2` | `Esr1` | `Pgr` | `Mafb` | `Igf1` | `cc_mean` | `En1` |
|---|---|---|---|---|---|---|---|---|
| `E14.5_M1` (bipotential) | 7.60 | 1.66 | 2.65 | 0.85 | 6.19 | 6.25 | 7.60 | 1.32 |
| `E14.5_F1` (bipotential) | 7.79 | 1.53 | 2.93 | 1.29 | 5.56 | 5.93 | 7.50 | 1.99 |
| `E16.5_M1` (early diff.) | 8.04 | 1.68 | 3.18 | 0.75 | **6.42** | 6.70 | 6.91 | 1.20 |
| `E16.5_F1` (early diff.) | 8.40 | 1.26 | 3.74 | 0.99 | 4.99 | 6.26 | 6.94 | 1.72 |
| **`E18.5_M1` (male cal.)** | **7.88** | **3.21** | **2.63** | **0.54** | **5.45** | **7.69** | **7.01** | 0.94 |
| **`E18.5_M2` (male holdout)** | **7.86** | **3.06** | **2.12** | **0.48** | **4.97** | **7.06** | **7.10** | 1.51 |
| **`E18.5_F1` (female cal.)** | **8.71** | **2.87** | **4.55** | **0.94** | 5.43 | **7.04** | **5.78** | 1.28 |
| **`E18.5_F2` (female holdout)** | **8.89** | **3.16** | **4.52** | **1.01** | 5.73 | **7.37** | **5.98** | 1.93 |

1. **Both sexes express high `Ar` (`7.86–8.89`) and `Srd5a2` (`2.87–3.21`) at E18.5** (consistent with female genital competence to masculinize under exogenous DHT). Checking `AR`/`SRD5A2` mRNA alone cannot detect unliganded AR (e.g., CAIS) or opposite-sex state.
2. **Genome-wide autosomal differential scan** (excluding XY/XX karyotype genes `Xist`, `Ddx3y`, `Kdm5d`, `Eif2s3y`, `Uty` so karyotype never Goodharts hormone execution) identified **`Esr1`** as the **#1 most sexually dimorphic autosomal gene in the entire 31,053-gene mouse genome** at E18.5 (`4.55/4.52` in females vs. `2.63/2.12` in males; `+2.16 log2FC` ≈ 4.5×). Active androgen signaling represses `Esr1` and `Pgr` (`0.48–0.54` vs. `0.94–1.01`) while sustaining higher proliferative outgrowth (`cc_mean = 7.01–7.10` vs. `5.78–5.98`).
3. **Bipotential `E14.5` & early `E16.5` separation:** `Srd5a2` rises ~3× between E14.5/E16.5 (`1.26–1.68`) and E18.5 (`2.87–3.21`), cleanly rejecting immature bipotential tissue from Stage 5 maturation.

### 3. Fetal vs. Adult Telomerase (`TERT`) Honesty (`R9`)
Embryonic mouse genital mesenchyme (`GSE174712`) expresses physiological fetal `Tert = 2.27–3.10`, whereas **all 51,503 adult regenerating mouse digit-tip cells** (`GSE143888` + `GSE135985`) and *Acomys* ear wounds (`GSE224879`) remain strictly `TERT`-silent (`0.00–0.81`). Rather than loosening adult malignancy safety ceilings, `epimorph` introduces explicit `TissueAge::{Adult, EmbryonicReference}` (`--age adult|embryonic`, defaulting to strict `Adult: TERT <= 1.0`).
