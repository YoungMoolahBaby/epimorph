# Phase 7 Technical Specification — Real Negative-Control Oncology, *Acomys* Stage 1, and 56dpa Stage 6 Calibration

**Status:** Implemented & verified across 4 real NCBI GEO datasets.

## Datasets Added in Phase 7
1. **`GSE99671`** (fresh-frozen **human osteosarcoma tumors `*T`** vs. **paired normal bone `*N`**, 36 real human samples): real malignant mesenchymal negative-control stress test for Stage 2 blastema.
2. **`GSE224879`** (***Acomys cahirinus* scarless ear regeneration**, 17 replicates: `7× 24h` acute wound + `10× d15` scarless regeneration): real mammalian Stage 1 scarless permissive wound calibration.
3. **`GSE135985` `Terminated_56dpa`** (`GSM4038981`, 4,602 cells; 2,208 mesenchymal cells): real completed mammalian Stage 6 homeostatic termination vs. active `Regen_10dpa` and premature `NonRegen_10dpa` P2 scar arrest.

## Phase 7 Anti-Goodhart Exit Criteria
1. **0.0% false positive rate on real human osteosarcoma (`GSE99671`, 0/18 tumors pass)** — including verifying that real human osteosarcoma tumors express massive `PRRX1` (`8.5–10.4`) + proliferation (`cc = 6.4–7.8`) that would fool a naive `PRRX1`+mitosis classifier, while being caught cleanly by `MSX1` (`<= 3.72` vs. `>= 7.0`), `CellCycleConfounded` (`OSHN011T`, `cc = 7.81`), and `LIN28A`/`EN1` guards.
2. **Real *Acomys* scarless wound separation (`GSE224879` vs. `GSE135985 NonRegen_10dpa`):** `Acomys_24h_mean` and `Acomys_d15_mean` PASS `evaluate_calibrated_permissive_wound` (`Tgfb3 > Tgfb1` by `+1.9 to +2.3 log2FC`, `Il1b`/`Cxcl1`/`Cxcl2`/`Nos2` resolving to `0.00`, `Mrc1 >= 6.5`, `Krt17 >= 7.2`, `Tp63 >= 6.6`, zero `Cdkn2a`/`Lin28a`/`Nanog`/`Tert`), while real `Mus` P2 fibrotic scar (`NonRegen_10dpa`), chronic-ulcer, and macrophage-ablation mimics are REJECTED.
3. **Real Stage 6 termination separation (`GSE135985 Terminated_56dpa`):** `Terminated_56dpa` mesenchyme PASSES `evaluate_calibrated_termination` (mitotic core drops `6.34 → 2.16`, quiescence `CDKN1A`/`BTG2`/`GADD45A` rises to `7.45`, `HOXA13 = 5.16`/`HOXD13 = 6.34` retained, inflammation resolved), while active `Regen_10dpa` blastema, premature `NonRegen_10dpa` P2 scar arrest, and `CDKN2A` SASP-overdrive mimics are REJECTED.
