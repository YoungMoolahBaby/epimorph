# Phase 9 Specification — Real Longitudinal Kinetics Fitting & Simulator Alignment (`R8`, `R9`)

## Motivation
By Phase 8.5, all five transcriptomic stage gates (Stages 1, 2, 3, 5 either-sex, and 6) and 5/9 paracrine axes are empirically calibrated (`quantification: [mammal]`) across **6 independent real NCBI GEO datasets** (`172,311+` classified single cells + `53` bulk samples). However, the daily state-transition dynamics in the GRN simulator ([src/program.rs](../src/program.rs)) have not yet been quantitatively compared against the real longitudinal slopes measured across our GEO time courses.

Phase 9 builds a deterministic, zero-dependency **longitudinal kinetics engine** (`src/kinetics.rs`, CLI: `epimorph kinetics`) that:
1. Extracts exact empirical per-day rates (`log2(CPM+1)/day` and normalized `[0,1]/day`) directly from our real longitudinal GEO trajectories:
   - **Stage 1 Wound Resolution:** `GSE224879` (*Acomys* `24h` → `d15`, Δt = 14 days) — `IL1B` clearance, `CXCL1`/`CXCL2` neutrophil resolution, `TGFB3` upregulation, `EN1` suppression.
   - **Stage 2 Blastema Rise & Fibrotic Bifurcation:** `GSE143888` (`UA → 11 → 12 → 14 → 17dpa`) + `GSE135985` (`Uninjured → Regen_10dpa → Regen_14dpa` vs. matched `NonRegen_10dpa` P2 fibrotic scar) — `cc_mean` proliferation wave, `Mmp9` ECM remodeling surge, `En1` suppression vs. scar bifurcation.
   - **Stage 5 Either-Sex Maturation Divergence:** `GSE174712` (`E14.5 → E16.5 → E18.5`, Δt = 4 days) — `Srd5a2` steroidogenic induction, male `Esr1` repression vs. female `Esr1` activation (`#1` autosomal dimorphic gene).
   - **Stage 6 Homeostatic Termination:** `GSE135985` (`Regen_14dpa → Terminated_56dpa`, Δt = 42 days) — mitotic shutoff (`cc_mean`), quiescence induction (`Cdkn1a`/`Btg2`/`Gadd45a`), and positional `Hoxa13`/`Hoxd13` retention.
2. Evaluates **simulator-to-empirical trajectory alignment** (`audit_simulator_kinetics`): checks whether the simulated 6-stage GRN trace (`run(&program::reference(), Tissue::stump())`) reproduces all empirical phase-ordering and sign constraints (inflammation clears before blastema peak; fibrosis drops below scar bifurcation; proliferation peaks during blastema/outgrowth and returns below baseline in termination; hormonal maturation peaks in Stage 5; positional polarity persists into Stage 6) while keeping **adult-human kinetic scaling explicitly tagged `[hypothesis]`** (`R9` honesty).

## Phase 9 Goodhart Gate (`R8`)
- **Scrambled / anti-correlated trajectory killer:** A simulator program or perturbed trace that violates empirical temporal sign ordering (e.g., rising fibrosis during blastema, proliferation peaking in Stage 6, or missing blastema-to-termination deceleration) MUST fail `audit_simulator_kinetics` (`KineticsVerdict::RejectedTrajectoryMismatch`).
- **R9 Provenance Honesty:** Empirical mouse/*Acomys* rates are strictly tagged `[mammal]`; adult human daily duration scaling stays strictly `[hypothesis]`.
