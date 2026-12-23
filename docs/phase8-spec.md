# Phase 8 Specification — Real Embryonic Genital Tubercle Atlas (`GSE174712`)

## Motivation
Phases 6–7.5 empirically calibrated **Stage 1** (*Acomys* `GSE224879`), **Stage 2** (`GSE143888` + `GSE135985`), and **Stage 6** (`GSE135985 Terminated_56dpa`), and verified `0/18` false positives on real human osteosarcoma (`GSE99671`). However, mouse digit tips express **`Shh = 0.0`** and **`Srd5a2 = 0.0`**, confirming organ specificity and leaving **Stage 3 (Genital Tubercle `SHH` Patterning)** and **Stage 5 (Either-Sex Hormonal Maturation: `AR/SRD5A2/MAFB` vs. `ESR1`)** uncalibrated on real genital tissue.

Phase 8 acquires and analyzes real single-cell RNA-seq of **male and female mouse embryonic external genitalia** from **NCBI GEO `GSE174712`** (Amato & Yao 2021, *PNAS*, PMID `34155146`), spanning bipotential patterning (`E14.5`) through sexual differentiation (`E16.5` and `E18.5` penis vs. clitoris, including independent biological replicates for holdout testing).

## Scientific & Engineering Objectives
1. **Zero-dependency streaming extraction (`D:\epimorph-data\GSE174712\` → `fixtures/geo/GSE174712/`):**
   - Process 8 real 10x Cell Ranger v3 samples: `E14.5_M1`, `E14.5_F1`, `E16.5_M1`, `E16.5_F1`, `E18.5_M1`, `E18.5_M2`, `E18.5_F1`, `E18.5_F2`.
   - Generate compact panel-only whole-tissue longitudinal TSV and marker-stratified compartment TSVs (`mesenchyme`, `epithelium`, `macrophage`, `endothelium`, `schwann_nerve`) computed over exact genome-wide UMI counts.
2. **Organ-Specific Stage 3 Verification (`SHH <-> PTCH1/GLI1/WNT5A/HOX13`):**
   - Verify real epithelial `Shh` organizer expression and mesenchymal `Ptch1`/`Gli1`/`Wnt5a`/`Hoxa13`/`Hoxd13` coupling in `GSE174712` vs. absence (`Shh = 0.0`) in digit tips (`GSE143888`, `GSE135985`).
   - Upgrade empirically passing Stage 3 paracrine axis (`epithelium_shh_ptch1`) to `quantification: Evidence::Mammal` (`R9`).
   - Implement `evaluate_calibrated_patterning` (CLI: `calibrated-patterning`) catching flat/missing `SHH` (digit-tip negative control), deaf mesenchyme (`PTCH1`/`GLI1` absent), lost `HOX13` positional identity, mesenchymal `EN1` scar, and pluripotency/telomerase escape.
3. **Either-Sex Stage 5 Hormonal Maturation Verification (`Androgen` vs. `Estrogen`):**
   - Quantify real dimorphic divergence across `E14.5 -> E16.5 -> E18.5` Male vs. Female genital mesenchyme (`Ar`, `Srd5a2`, `Mafb`, `Igf1` vs. `Esr1`, `Esr2`, `Pgr`).
   - Implement `evaluate_calibrated_maturation` (`HormonalAxis::{Androgen, Estrogen}`, CLI: `calibrated-maturation --axis androgen|estrogen`) calibrated on replicate 1 and validated on unseen biological replicate 2 (`E18.5_M2`, `E18.5_F2`), enforcing strict cross-axis separation (male fails female gate; female fails male gate; digit tips and human osteosarcoma fail both).

## Exit Criteria (`R8`, `R9`)
- Real `GSE174712` embryonic genital tubercle passes Stage 3 `epithelium_shh_ptch1` paracrine verification and `calibrated-patterning`, while digit tips (`GSE143888`/`GSE135985`) and osteosarcoma (`GSE99671`) fail.
- Real `E18.5` Male (`M1`, holdout `M2`) passes `calibrated-maturation --axis androgen` and fails `--axis estrogen`.
- Real `E18.5` Female (`F1`, holdout `F2`) passes `calibrated-maturation --axis estrogen` and fails `--axis androgen`.
- `0/18` human osteosarcoma tumors (`GSE99671`, even with `LIN28A` masked) pass Stage 3 patterning or either Stage 5 maturation gate.
- All `R9` provenance labels remain strictly honest (mouse embryonic kinetics stay `[mammal]`, adult human translation stays `[hypothesis]`).
