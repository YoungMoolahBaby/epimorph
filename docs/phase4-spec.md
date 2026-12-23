# Phase 4 Technical Specification — Parameter Uncertainty, Sensitivity & Safety-Envelope Sweeps

**Status:** Implemented & verified (63/63 tests passing across `tests/program.rs`, `tests/phase1.rs`, `tests/phase2.rs`, `tests/phase3.rs`, and `tests/phase4.rs`).
**Depends on:** Layer 3.5 hardened Phase 3 (rotation-invariant spatial geometry & paracrine verifier).

---

## 1. Objective

Turn the coupled daily GRN simulator from a single point-estimate trajectory (`program::reference()`) into an
**uncertainty-aware safety-envelope and global sensitivity engine** (`src/sweep.rs`, `epimorph sweep`) that:
1. Quantifies whether the reference program succeeds across broad biological parameter uncertainty or is merely a
   razor-thin point-tuned trajectory (**anti-overfitting Goodhart gate**).
2. Separates **non-catastrophic failures** (`Blocked`, `Stalled`, `Goodharted`) from **catastrophic safety aborts**
   (`Aborted` on oncogenic instability, teratoma escape, or necrosis).
3. Ranks every `[hypothesis]` kinetic rate and coupling strength by its empirical impact on **failure risk** and
   **peak genomic instability**, prioritizing which biological unknowns matter most experimentally.

---

## 2. Pre-Implementation Degassing (3 Traps Caught Before Coding)

| # | Trap | Why It Breaks Scientific Rigor / Goodharts the Model | Spec Defense |
|---|------|------------------------------------------------------|--------------|
| 1 | **Point-tuned simulator illusion** | A single nominal trajectory passing in 95 days hides fragility if perturbing `[hypothesis]` rates by ±30% causes widespread failure. | Enforce an explicit `EnvelopeVerdict`: requires both `pass_rate >= min_pass_rate` AND `abort_rate <= max_abort_rate`; otherwise flags `EnvelopeVerdict::FragileEnvelope` with the dominant failure mode and top sensitivity driver. |
| 2 | **Catastrophic aborts hidden inside pass rate** | A `90%` pass rate with `10%` oncogenic/teratoma aborts is clinically unacceptable even though `90%` looks high. | Track `abort_rate` independently with a strict ceiling (`max_abort_rate`, default `0.02`), separate from `goodharted_rate`, `stalled_rate`, and `blocked_rate`. |
| 3 | **Flaky / non-reproducible Monte Carlo tests** | Unseeded random sampling makes CI flaky and misses corners of high-dimensional parameter space. | Use deterministic seeded **SplitMix64 + stratified Latin-Hypercube Sampling (LHS)** in pure Rust (zero external crates). |

---

## 3. Architecture & Modules

### A. `src/sweep.rs` — Stratified LHS Safety-Envelope & Global Sensitivity Engine
- **Uncertain `[hypothesis]` parameter axes (`SWEEP_PARAMS`, 14 biologically distinct axes):**
  1. `s1_fibrosis_clearance` (Stage 1 `Fibrosis` clearance rate)
  2. `s1_wound_epidermis_rate` (Stage 1 `WoundEpidermis` establishment rate)
  3. `s1_reparative_immune_rate` (Stage 1 `ProRegenerativeImmune` polarization rate)
  4. `s2_blastema_rate` (Stage 2 `Blastema` induction rate)
  5. `s2_proliferation_target` (Stage 2 `Proliferation` attractor)
  6. `s2_lineage_fidelity_target` (Stage 2 `LineageFidelity` maintenance target)
  7. `s3_polarity_rate` (Stage 3 `PositionalPolarity` self-organization rate)
  8. `s4_outgrowth_size_rate` (Stage 4 `Size` expansion rate)
  9. `s4_vascular_rate` (Stage 4 `VascularPerfusion` angiogenic rate)
  10. `s5_hormonal_rate` (Stage 5 `HormonalMaturation` rate)
  11. `s6_termination_rate` (Stage 6 `Proliferation`/`Blastema` shutoff rate)
  12. `coupling_replication_stress` (Endogenous `ReplicationStress` base + fidelity penalty scale)
  13. `coupling_fibrosis_repression` (Endogenous `Fibrosis -> Blastema/WoundEpidermis` Hill strength)
  14. `coupling_hypoxia_decay` (Endogenous `SupplyDeficitDecay` hypoxia viability loss)
- **LHS Perturbation Model:**
  - Each parameter multiplier is sampled across `[1.0 - uncertainty, 1.0 + uncertainty]` (clamped strictly to valid physical bounds, e.g., targets in `0..=1`, rates `> 0`) using stratified Latin-Hypercube intervals shuffled deterministically with SplitMix64.
- **Global Sensitivity Ranking (`ParameterSensitivity`):**
  - Computes Spearman rank correlation of each parameter's sampled multiplier against:
    - `corr_failure` (binary failure `0/1`),
    - `corr_genomic_instability` (peak/final `GenomicInstability`), and
    - `corr_total_days` (duration among completed runs).
  - Sorted descending by `max(|corr_failure|, |corr_genomic_instability|)` to spotlight the highest-leverage biological unknowns.
- **Anti-Fragility Gate (`EnvelopeVerdict`):**
  - `Robust { pass_rate, abort_rate }`
  - `FragileEnvelope { pass_rate, min_pass_rate, abort_rate, max_abort_rate, dominant_failure }`

### B. CLI Subcommand (`epimorph sweep`)
- `epimorph sweep [--samples 200] [--uncertainty 0.35] [--seed 42] [--min-pass 0.80] [--max-abort 0.02] [--format table|json]`
- Prints outcome distribution (`Complete`, `Goodharted`, `Stalled`, `Blocked`, `Aborted`, `Incomplete`), duration quantiles (`p10`, `p50`, `p90`), peak genomic instability quantiles, top sensitivity drivers, and `EnvelopeVerdict`.
- Exits `0` if `Robust`, `2` if `FragileEnvelope`, `1` on usage error.

---

## 4. Phase 4 Red-Team Goodhart Exit Criteria

Phase 4 is done when all of the following pass in `cargo test`:
1. **Determinism & LHS stratification:** Same seed produces bit-identical `SweepReport`; every LHS parameter spans all `N` strata evenly.
2. **Baseline robustness check:** `program::reference()` under moderate ±25% biological uncertainty passes as `EnvelopeVerdict::Robust` with `0%` catastrophic safety aborts.
3. **Anti-fragility Goodhart gate:** A deliberately razor-thin, point-tuned program (passes nominal `run()` cleanly, but has `audit_grace_days = 1` or hairline `Proliferation = 0.87` near the `0.90` ceiling) **passes single-run simulation yet is caught and rejected as `EnvelopeVerdict::FragileEnvelope`** by `run_sweep`!
4. **Sensitivity attribution accuracy:** When replication-stress rate is stressed across a wide uncertainty range, `coupling_replication_stress` and `s2_proliferation_target` / `s2_lineage_fidelity_target` rank at the top of `corr_genomic_instability`.
5. **End-to-end CLI test:** `epimorph sweep --format json` runs cleanly and emits structured outcome & sensitivity JSON.
