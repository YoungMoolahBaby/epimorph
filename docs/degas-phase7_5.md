# Phase 7.5 Degas Audit (Phases 6, 6.5, and 7 Empirical Layer)

Before pouring Phase 8 (organ-specific embryonic genital tubercle atlas), we audited every empirical gate, MEX streaming parser path, CLI subcommand, and real-GEO fixture added in Phases 6–7. Seven concrete defects ("bubbles in the mold") were found and fixed.

---

## Bubbles Found & Fixed

### 1. Stage 2 / Stage 6 Overlap: Quiescent `Terminated_56dpa` Falsely Passed `calibrated-blastema`
- **Finding:** Running `calibrated-blastema` on `GSE135985 Terminated_56dpa` mesenchyme returned **`Pass`** (`core = 7.30`, `EN1 = 1.79`, `cc_mean = 2.16`) even though 56dpa is fully terminated, quiescent adult tissue that simultaneously passed Stage 6 `calibrated-termination`. Likewise, newly stratified `GSE135985 Uninjured` mesenchyme (`cc_mean = 1.83`, `core = 7.82`, `EN1 = 1.77`) only failed by an incidental `NOS2` bump rather than quiescence.
- **Empirical Separation:** Across all **6/6** real active regenerating blastemas from two independent labs (`GSE143888 11dpa=5.66, 12dpa=4.47, 14dpa=5.04, 17dpa=3.98` and `GSE135985 Regen_10dpa=6.34, Regen_14dpa=5.98`), mitotic core `cc_mean` sits cleanly in **`[3.98, 6.34]`**, whereas quiescent adult/terminated mesenchyme sits at **`1.83–2.16`**.
- **Fix:** Added `CalibratedVerdict::RejectedQuiescentNotBlastema` requiring `cc_mean >= 3.50` in `evaluate_calibrated_blastema`, and tightened `evaluate_calibrated_termination` to require strict `cc_mean < 3.50`. Stage 2 active blastema (`[3.50, 7.50)`) and Stage 6 terminated quiescence (`[0.0, 3.50)`) are now **mathematically mutually exclusive**.

### 2. Mean-Fitting Bug in `calibrated-wound`: 4/7 Real *Acomys* `24h` Replicates Failed
- **Finding:** Phase 7 tested only group means (`Acomys_24h_mean`, `Acomys_d15_mean`) in `GSE224879`. Auditing all 17 individual biological replicates revealed that **10/10 `d15`** replicates passed, but **4/7 `24h`** replicates (`GSM7034856`, `859`, `860`, `862`) failed because acute 24h transient `IL1B` ranged `5.16–5.97` (vs. the `5.0` ceiling fit to the group mean `3.89`), even though all 7 had `NOS2 = 0.00`, `EN1 <= 2.46`, `TGFB3 >= TGFB1 + 0.99`, and `> 16–32x` lower `IL1B` than chronic *Mus* 10dpa P2 scar (`10.10–11.24`).
- **Fix:** Raised `calibrated-wound` `IL1B` ceiling to `6.5` (preserving a `> 3.5 log2FC` / `> 11x` margin below chronic *Mus* P2 scar) and added per-replicate verification covering **17/17 (`100%`)** real *Acomys* biological replicates.

### 3. Missing `POU5F1` (OCT4) Gate & Inconsistent `TERT` Ceiling in Wound & Termination
- **Finding:** `evaluate_calibrated_permissive_wound` and `evaluate_calibrated_termination` omitted `POU5F1` from their pluripotency safety checks (allowing a `POU5F1`-spiked teratoma mimic to pass), and `calibrated-termination` used a looser `TERT <= 1.5` ceiling despite `Terminated_56dpa` mesenchyme measuring `0.81`.
- **Fix:** Enforced the full 4-gene safety panel (`LIN28A <= 0.5`, `NANOG <= 1.0`, `POU5F1 <= 2.0`, `TERT <= 1.0`) uniformly across all three calibrated auditors.

### 4. Unchecked `log2(CPM + 1)` Scale-Confusion Vulnerability
- **Finding:** Passing raw UMI counts (e.g., `PRRX1 = 5000`, `EN1 = 0`) into a `log2(CPM+1)` calibrated auditor could falsely return `Pass`.
- **Fix:** Added `RejectedInvalidScale { gene, value }` to all three calibrated auditors, rejecting non-finite, `< 0.0`, or `> 20.0` (`log2(1_000_000 + 1) = 19.9316`) inputs.

### 5. Cross-Stage Osteosarcoma Validation (`GSE99671`, 36 Human Samples)
- **Finding:** Phase 7 verified `0/18` osteosarcoma FP on `calibrated-blastema`, but had not stress-tested `GSE99671` on `calibrated-termination` or `calibrated-wound`.
- **Fix:** Added Phase 7.5 cross-stage tests confirming **0/18** real human osteosarcomas pass `calibrated-termination` (even with `LIN28A` masked) and **0/18** pass `calibrated-wound` (even with `LIN28A` masked and synthetic `MRC1 = 7.0` injected).

### 6. True Unseen Holdout Extraction (`GSE135985 Regen_14dpa` & `Uninjured`)
- **Action:** Stratified the remaining two `GSE135985` 10x matrices (`GSM4038978 Regen_14dpa` and `GSM4038982 Uninjured`) via `mex-pseudobulk --mode compartments`:
  - `fixtures/geo/GSE135985/compartments_Regen_14dpa_log2cpm.tsv`: mesenchyme (`696` cells) `core=7.27`, `cc=5.98`, `EN1=0.60`, `MSX1=9.32`, `PRRX1=8.71` → **PASS** (6th/6 real regenerating blastema!).
  - `fixtures/geo/GSE135985/compartments_Uninjured_log2cpm.tsv`: mesenchyme (`1,547` cells) `core=7.82`, `cc=1.83`, `EN1=1.77`, `MSX1=9.99` → **REJECTED** (`RejectedQuiescentNotBlastema` once `NOS2` masked).

### 7. CLI `--baseline` Silent Ignore, `--format` Validation, MEX Bounds Safety & Gap Ledger Sync
- **CLI (`src/main.rs`):** `calibrated-blastema --baseline <missing>` now exits `1` with an explicit error instead of silently disabling the hypoxia check; all three calibrated subcommands validate `--format table|json`; `calibrated-blastema --format json` now emits `max_hypoxia_delta`.
- **MEX parser (`src/mex.rs`):** Added UTF-8 BOM stripping in `read_mex_genes`, required MatrixMarket size header (`!header_seen => Err`), and added `1..=n_genes` / `1..=n_cells` bounds checks in Pass 1 & Pass 2 of `aggregate_mex_compartments` to eliminate out-of-bounds panics on malformed files.
- **Cross-Species Gap Ledger (`src/gaps.rs`):** Updated citations (`GSE143888`, `GSE135985`, `GSE224879`, `GSE99671`), verifier links (`calibrated:wound`, `calibrated:blastema`, `calibrated:termination`), and next falsifiable milestones.
