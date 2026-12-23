# Phase 5 Technical Specification — Cross-Species Regenerative Gap Ledger

**Status:** Implemented & verified.
**Depends on:** Layer 4.5 hardened Phase 4 (LHS sweep + stump innervation variability).

---

## 1. Objective

Close the loop between comparative regenerative biology and the executable Rust verification suite by creating a
**machine-verifiable Cross-Species Regenerative Gap Ledger** (`src/gaps.rs`, `docs/cross-species.md`, `epimorph gaps`)
that maps every stage capability across **Axolotl → *Acomys* → *Mus* → Adult Human**, tying each gap directly to:
1. Its exact current empirical ceiling per clade,
2. The `epimorph` software verifier(s) that audit it (`signature`, `regulon`, `chromatin`, `spatial`, `paracrine`, `sweep`),
3. The specific Goodhart trap if someone tries to shortcut that gap, and
4. The concrete falsifiable bioinformatics or preclinical milestone required to upgrade it.

---

## 2. Pre-Implementation Degassing (2 Meta-Goodhart Traps Caught Before Coding)

| # | Trap | Defense |
|---|------|---------|
| 1 | **Prose drift from code (`R9` inconsistency)** | Keep the ledger as typed Rust data (`src/gaps.rs`) checked by automated tests against `program::reference()`: no capability marked `Human == NativeAdult` may correspond to an unproven `[hypothesis]` mechanism in the simulator, and every stage (1–6) must be covered. |
| 2 | **Conflating pediatric/embryonic human biology with adult human competence** | Separate `CladeStatus::EmbryonicOrPediatricOnly` (e.g., human fetal genital tubercle *SHH*/*HOXA13*/*AR*/*ESR1* patterning, pediatric fingertip regrowth) from `CladeStatus::NativeAdult` and `CladeStatus::AbsentOrEpigeneticallyLocked`. |

---

## 3. Deliverables & Exit Criteria

- `src/gaps.rs`: Typed `CladeStatus`, `GapEntry`, `CROSS_SPECIES_LEDGER` (12 capabilities spanning Stages 1–6 + longitudinal monitoring), summary counters (`blocker_count`, `by_stage`).
- `docs/cross-species.md`: Human-readable comparative synthesis table + milestone map.
- `epimorph gaps [--stage <1..6>] [--blockers-only] [--format table|json]` CLI subcommand.
- `tests/phase5.rs`: Automated integrity tests verifying stage coverage, non-empty citations, zero wishful-thinking inflation (`R9` consistency with `program::reference()`), and CLI end-to-end execution.
