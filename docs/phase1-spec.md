# Phase 1 Technical Specification — Multi-Omics Ingestion, Normalization & CLI Auditor

**Status:** Implemented & verified (38/38 tests passing across `tests/program.rs` and `tests/phase1.rs`).
**Depends on:** Layer 0.5 hardened foundation (`1f856b5`, 28/28 tests passing).

---

## 1. Objective

Turn `epimorph` from an in-memory signature library into a **reproducible bioinformatics CLI auditor** capable of
ingesting real single-sample and multi-sample pseudobulk RNA-seq matrices (human or mouse), normalizing them
without scale Goodharting, mapping cross-species orthologs transparently, auditing every sample against Stage 1–6
Goodhart gates, and reporting the codebase's remaining `[hypothesis]` debt.

---

## 2. Pre-Implementation Degassing (5 Traps Caught Before Coding)

| # | Trap | Why It Breaks Real Biology / Goodharts the Gate | Spec Defense |
|---|------|-------------------------------------------------|--------------|
| 1 | **Mouse has no `Cxcl8` gene** | `SASP_SENESCENCE_EXCLUSION` contains `CXCL8`; naive uppercasing causes every real mouse GEO dataset (`GSE135985`, `GSE143888`) to fail coverage. | Explicit typed ortholog table (`OneToOne`, `FunctionalHomolog`, `DivergentRegulatoryRole`, `Absent`). For `--species mouse`, map `Cxcl1`/`Cxcl2` as explicit functional homologs of `CXCL8` with a logged substitution warning. |
| 2 | **Subset-CPM / dead-tissue rescaling** | Computing CPM or min-max over only the ~25 panel genes lets a dead tissue (`counts = 1, 2, 3`) stretch to `1.0` or lets dropping one high-count gene inflate all others. | Require explicit `--scale` (`pre-scaled`, `raw-counts`, `log2-cpm`). In `raw-counts` mode, reject inputs with `< 500` total background genes unless `--library-size <N>` is explicitly passed. Never min-max stretch small subsets. |
| 3 | **TF vs. structural abundance mismatch** | Developmental TFs (`SHH`, `HOXA13`, `MAFB`, `NANOG`) naturally sit 10–100× lower in CPM than ECM/cytoskeletal genes (`COL1A1`, `ACTA2`, `KRT17`, `LDHA`). A single global `log2(CPM)` cap makes TFs permanently "low" and ECM permanently "high". | Define **gene-class saturation scales** (`TranscriptionFactor`, `SignalingLigandReceptor`, `StructuralEcmMetabolic`) tagged `quantification: Hypothesis`, AND support optional **matched-baseline fold-change mode** (`--baseline <sample>`) where `log2FC` cancels gene-specific baseline abundance. |
| 4 | **Duplicate gene symbols in GEO exports** | Real Ensembl→HGNC/MGI exports frequently contain duplicate symbols (isoforms/paralogs). Silent `BTreeMap::insert` last-row-wins introduces non-deterministic bias. | Explicit collision policy: `sum` for `raw-counts`, `max` for `log2-cpm`/`pre-scaled`, always emitted in an audit warning list. |
| 5 | **Fake "real GEO" fixtures** | Hand-crafted synthetic test files labeled as GEO data violate `R9` and circularly validate our own thresholds. | Strictly separate `fixtures/synthetic/` (explicit `# PROVENANCE: synthetic-literature-derived` header) from real GEO exports; never claim synthetic fixtures validate empirical cutoffs. |

---

## 3. Architecture & Modules

### A. `src/orthologs.rs` — Explicit Cross-Species Ortholog Registry
- `pub enum Species { Human, Mouse }`
- `pub enum OrthologRelation`:
  - `OneToOne { mouse: &'static str, human: &'static str }`
  - `FunctionalHomolog { mouse: &'static [&'static str], human: &'static str, note: &'static str, provenance: Provenance }`
  - `DivergentWarning { mouse: &'static str, human: &'static str, note: &'static str, provenance: Provenance }`
- `map_to_human(species: Species, raw: &BTreeMap<String, f64>, agg: CollisionPolicy) -> MappedProfile`
  - Returns normalized HGNC map + `warnings: Vec<OrthologWarning>` (e.g., when `Cxcl1`/`Cxcl2` substitutes for `CXCL8` in mouse, or when `Fgf8` is present with Cohn 2011 divergence note).
  - Never silently drops or invents unmapped panel genes.

### B. `src/normalize.rs` — Scale-Invariant Normalization & Background Checks
- `pub enum InputScale`:
  - `PreScaled01` — values already in `0.0..=1.0` (existing contract; rejects values outside `0..=1` instead of silently clamping!).
  - `RawCounts { min_background_genes: usize, explicit_library_size: Option<f64> }` — verifies background gene count (default `>= 500`) OR explicit library size, computes `CPM = count / lib_size * 1e6`, then `log2(CPM + 1.0)`, then maps via gene-class saturation scale.
  - `Log2Cpm` — input is already `log2(CPM + 1.0)`, mapped via gene-class saturation scale.
- `pub enum GeneClass`:
  - `TranscriptionFactor` (e.g., `EN1`, `PRRX1`, `MSX1`, `MSX2`, `LEF1`, `POU5F1`, `NANOG`, `HOXA13`, `HOXD13`, `AR`, `MAFB`, `ESR1`, `ESR2`, `PGR`, `SNAI1`, `TWIST1`, `MYC`, `GLI1`, `DLX5`, `TP63`, `DDIT3`) — default saturation ceiling `log2(CPM + 1) = 6.0` (`[hypothesis]`).
  - `SignalingLigandReceptor` (e.g., `TGFB1`, `TGFB3`, `SHH`, `PTCH1`, `WNT5A`, `PDGFRA`, `AXIN2`, `IGF1`, `IGF1R`, `IL6`, `IL10`, `TNF`, `IL1B`, `CXCL1`, `CXCL8`, `DKK1`, `SFRP1`, `SRD5A2`, `MRC1`, `ARG1`, `NOS2`) — default saturation ceiling `7.5` (`[hypothesis]`).
  - `StructuralEcmCellCycle` (e.g., `COL1A1`, `ACTA2`, `CCN2`, `SERPINE1`, `POSTN`, `KRT17`, `MMP9`, `MMP3`, `MKI67`, `TOP2A`, `CDK1`, `PCNA`, `BIRC5`, `CDKN1A`, `CDKN2A`, `BTG2`, `GADD45A`, `LDHA`, `BNIP3`, `SLC2A1`, `BBC3`, `LIN28A`, `DNMT3B`, `CCND1`) — default saturation ceiling `10.0` (`[hypothesis]`).
- **Property guaranteed:** Multiplying every raw count in a library by `10×` or `0.1×` leaves `CPM`, `log2(CPM + 1)`, normalized panel scores, and `SignatureVerdict` **bit-for-bit invariant** (up to float precision).

### C. `src/matrix.rs` — Single- & Multi-Sample TSV/CSV Matrix Reader
- Supports both:
  1. 2-column single-sample format (`gene,value`), and
  2. Multi-sample matrix format (`gene\tsample_a\tsample_b\t...`), with optional `SPATIAL_POLARITY` row.
- Detects and reports duplicate gene rows using explicit `CollisionPolicy` (`Sum` for raw counts, `Max` for log/pre-scaled) rather than silent overwrite.
- Validates numeric cleanliness (rejects `NaN`, `Inf`, negative raw counts).

### D. `src/main.rs` — Zero-Dependency CLI Subcommands
1. `epimorph simulate` (default when run with no args for backward compatibility):
   - Runs `program::reference()` from `Tissue::stump()`, prints daily table + dual-axis `R9` provenance summary.
2. `epimorph audit <path> --stage <wound|blastema|patterning|maturation-androgen|maturation-estrogen|termination> [--species human|mouse] [--scale pre-scaled|raw-counts|log2-cpm] [--library-size <N>] [--format table|json]`
   - Audits every sample column in `<path>`, printing per-sample: `sample`, `naive`, `identity`, `cell_cycle`, `exclusions`, `warnings` (ortholog substitutions / collisions), and `verdict`.
   - Exits `0` if all audited samples pass, non-zero (`2`) if any sample is rejected (useful in CI / bioinformatics pipelines), `1` on usage/parse errors.
3. `epimorph provenance`
   - Prints the complete dual-axis `R9` provenance debt ledger across:
     - `program::reference()` (couplings, effects, holdout audits),
     - `signature` gene panels,
     - `normalize` gene-class saturation ceilings, and
     - `orthologs` functional substitutions.

### E. `fixtures/synthetic/` — Documented Multi-Sample Benchmark Fixtures
All clearly tagged `# PROVENANCE: synthetic-literature-derived (NOT raw GEO export)`:
- `mouse_blastema_benchmark.tsv` (`raw-counts` with 500+ synthetic housekeeping/background genes): columns `uninjured_stump`, `d14_blastema_p3`, `fibrotic_scar`, `sarcoma_cc_hijack`, `nanog_spike_teratoma`, `zero_wnt_partial`.
- `human_wound_and_termination.tsv` (`log2-cpm`): columns `scarless_permissive_wound`, `chronic_ulcer`, `macrophage_ablated`, `homeostatic_termination`, `sasp_senescent_stop`.

---

## 4. Phase 1 Red-Team Goodhart Test Suite (Exit Criteria)

Phase 1 is **not done** until all of the following pass in `cargo test`:
1. **Scale invariance (`10×` / `0.1×`):** Scaling every raw count in a negative-control (`sarcoma`, `fibrotic_scar`, `uninjured_stump`) or positive-control (`d14_blastema_p3`) library by `10×` or `0.1×` produces identical scores and never flips a verdict.
2. **Subset-CPM rejection:** Feeding a 25-gene `raw-counts` file without `--library-size` is rejected (`InsufficientBackgroundGenes`), preventing dead-tissue/subset inflation.
3. **Mouse `Cxcl8` functional-homolog handling:** Auditing a real-schema mouse termination profile (no `Cxcl8` column, with `Cxcl1`/`Cxcl2` present) passes when quiescent, rejects when `Cxcl1`/`Cxcl2` + `Cdkn2a`/`Il6` SASP spikes, and emits an explicit ortholog-substitution warning.
4. **Duplicate gene row detection:** Duplicate rows in a CSV/TSV are aggregated deterministically according to `InputScale` and emit an explicit collision warning (never silent overwrite).
5. **Out-of-range / NaN / negative count rejection:** Negative counts, `NaN`/`Inf`, and values `> 1.0` in `pre-scaled` mode return explicit parse/validation errors instead of silent clamping.
6. **Multi-sample benchmark separation:** Running the full multi-sample synthetic benchmark matrices passes positive controls (`d14_blastema_p3`, `scarless_permissive_wound`, `homeostatic_termination`) and rejects every negative control (`sarcoma_cc_hijack`, `fibrotic_scar`, `nanog_spike_teratoma`, `zero_wnt_partial`, `chronic_ulcer`, `macrophage_ablated`, `sasp_senescent_stop`) with the exact expected `SignatureVerdict`.
7. **CLI end-to-end tests:** `epimorph simulate`, `epimorph audit` (table + JSON), and `epimorph provenance` verified via automated tests.
