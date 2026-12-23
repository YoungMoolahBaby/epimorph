# Phase 2 Technical Specification — Signed TF Regulon Activity & Chromatin-Accessibility Gates

**Status:** Implemented & verified (49/49 tests passing across `tests/program.rs`, `tests/phase1.rs`, and `tests/phase2.rs`).
**Depends on:** Layer 1.5 hardened Phase 1 (`orthologs`, `normalize`, `matrix`, CLI `audit`/`provenance`).

---

## 1. Objective

Close the next major biological Goodhart gap beyond gene-panel averages:
1. **Transcriptional execution vs. inert TF mRNA (`src/regulon.rs`):** Score **signed downstream target regulons**
   (excluding the TF itself from its own target score) so overexpressing an unliganded or chromatin-blocked master
   TF (`PRRX1`, `AR`, `HOXA13`, `LEF1`) cannot pass a stage gate without concordant downstream target execution.
2. **Epigenetic / chromatin orthogonality (`src/chromatin.rs`):** Add an ATAC-seq / histone-mark enhancer-state
   gate that detects **poised pluripotency enhancers** (*POU5F1*/*NANOG* chromatin opening *before* mRNA spikes),
   **locked developmental enhancers** (H3K27me3 barrier in adult human stroma), and **loss of somatic lineage
   super-enhancers**.

---

## 2. Pre-Implementation Degassing (3 Traps Caught Before Coding)

| # | Trap | Why It Breaks Real Biology / Goodharts the Gate | Spec Defense |
|---|------|-------------------------------------------------|--------------|
| 1 | **TF-mRNA-only overexpression ("silent transgene")** | Transfecting `PRRX1`, `HOXA13`, or unliganded `AR` spikes the TF mRNA while target enhancers remain closed or inactive. | Compute `downstream_activity` strictly over **downstream target genes** (`tf` never appears in its own `targets`). If `tf_expr >= 0.70` while `downstream_activity < 0.45`, explicitly return `RejectedRegulonDiscordant`. |
| 2 | **Cell-cycle leakage into regulon targets** | Including mitotic targets (`MKI67`, `TOP2A`, `CDK1`, `PCNA`, `BIRC5`) inside a pro-regenerative TF regulon lets a proliferating sarcoma trigger fake regulon activity. | Structural invariant enforced in automated tests: **zero overlap** between pro-regenerative regulon `Activate` targets and `CELL_CYCLE_CONFOUNDERS`. |
| 3 | **Poised pre-teratoma chromatin (invisible to RNA-seq alone)** | During partial reprogramming (`ocampo2016`), `POU5F1`/`NANOG` enhancers can become ATAC-accessible before bulk mRNA crosses the RNA exclusion threshold. | Optional `--chromatin <file.tsv>` track gates enhancer accessibility (`blastema_enhancers`, `lineage_super_enhancers`, `pluripotency_enhancers`, `hox13_locus`, `adult_homeostasis_enhancers`, `sasp_enhancers`) with strict coverage (no silent zero-defaulting). |

---

## 3. Architecture & Modules

### A. `src/regulon.rs` — Signed Directed TF→Target Regulons
- `pub enum EdgeSign { Activate, Repress }`
- `pub struct RegulonEdge { pub target: &'static str, pub weight: f64, pub sign: EdgeSign }`
- `pub struct Regulon { pub name: &'static str, pub tf: &'static str, pub targets: &'static [RegulonEdge], pub provenance: Provenance }`
- **Curated Stage Regulons (all weights tagged `quantification: Hypothesis`, mechanisms cited):**
  - `YAP_TEAD_FIBROSIS_REGULON` (repression target in Stage 1): TF `YAP1` (or `EN1`-coupled fibrosis axis) → `Activate` targets `CCN2`, `SERPINE1`, `POSTN`, `COL1A1`, `ACTA2` (`mascharak2021`).
  - `WNT_LEF1_BLASTEMA_REGULON` (required in Stage 2): TF `LEF1` → `Activate` targets `AXIN2`, `MSX1`, `MSX2`, `PRRX1` (`storer2020`, `johnson2020`, `gerber2018`).
  - `SHH_GLI1_PATTERNING_REGULON` (required in Stage 3): TF `GLI1` → `Activate` targets `PTCH1`, `WNT5A`, `HOXA13`, `HOXD13` (`cohn2011`).
  - `AR_MATURATION_REGULON` (required in Stage 5 Androgen): TF `AR` → `Activate` targets `MAFB`, `SRD5A2`, `IGF1`, `IGF1R` (`suzuki2014`, `cunha2019`).
  - `ESR1_MATURATION_REGULON` (required in Stage 5 Estrogen): TF `ESR1` → `Activate` targets `PGR`, `IGF1`, `IGF1R`, `ESR2` (`cunha2019`).
  - `P53_QUIESCENCE_REGULON` (required in Stage 6): TF `TP53` (post-translational protein; evaluated purely via downstream targets!) → `Activate` targets `CDKN1A`, `BTG2`, `GADD45A`, `Repress` targets `MKI67`, `TOP2A`, `CDK1` (`p53_wnt_quiescence_targets`).
- **Scoring & Discordance Rule:**
  - For each `RegulonEdge`, contribution is `weight * expr` (`Activate`) or `weight * (1.0 - expr)` (`Repress`), normalized by `sum(weights)`.
  - Requires full coverage of target genes (no silent-zero omission).
  - For transcriptionally regulated TFs (`tf_transcript_checked = true`, i.e., `LEF1`, `GLI1`, `AR`, `ESR1` — explicitly `false` for post-translational `TP53` and `YAP1`!), if `tf_expr >= 0.70` and `activity < 0.45`, raises `RegulonVerdict::RejectedDiscordant { regulon, tf, tf_expr, activity }`.

### B. `src/chromatin.rs` — Enhancer Accessibility & Epigenetic Gate
- `pub enum ChromatinRegion`:
  - `BlastemaEnhancers` (developmental blastema cis-regulatory elements — open in Stage 2–4, closed in Stage 6)
  - `LineageSuperEnhancers` (somatic compartment identity super-enhancers — must stay open in all stages)
  - `PluripotencyEnhancers` (*POU5F1*/*NANOG* enhancers — must stay closed in all stages)
  - `Hox13Locus` (caudal 5' *HOX* locus accessibility — must be open in Stage 3–5)
  - `AdultHomeostasisEnhancers` (mature differentiated enhancer landscape — open in Stage 5–6)
  - `SaspEnhancers` (senescence/NF-κB SASP enhancers — must stay closed in Stage 6)
- `ChromatinProfile` (`BTreeMap<ChromatinRegion, f64>`, normalized ATAC-seq / H3K27ac open-chromatin fraction in `0.0..=1.0`, parsed from TSV/CSV via `parse_chromatin_matrix`).
- Strict coverage: missing a required chromatin region returns `ChromatinVerdict::RejectedInsufficientCoverage` (never defaults `PluripotencyEnhancers` to closed!).

### C. CLI & Provenance Integration (`src/main.rs`)
- Extend `epimorph audit` with optional flags:
  - `--regulons` — runs signed TF→target regulon execution & discordance checks alongside RNA-seq panels.
  - `--chromatin <file.tsv|csv>` — pairs per-sample enhancer accessibility tracks with RNA-seq samples and enforces Stage chromatin gates.
- Extend `epimorph provenance` to list every signed regulon and chromatin gate with its dual-axis `R9` provenance.

---

## 4. Phase 2 Red-Team Goodhart Exit Criteria

Phase 2 is done when all of the following pass in `cargo test`:
1. **Structural zero-leakage invariant:** Every pro-regenerative regulon's `Activate` targets are strictly disjoint from `CELL_CYCLE_CONFOUNDERS`, and no regulon includes its own TF in its `targets`.
2. **Silent-transgene / TF-mRNA-only mimic:** Overexpressing `AR = 0.95` (unliganded) or `LEF1 = 0.95` (chromatin-locked) with low downstream targets is caught with `RejectedDiscordant`.
3. **Signed repression enforcement:** In Stage 6 `P53_QUIESCENCE_REGULON`, expressing `CDKN1A`/`BTG2`/`GADD45A` while failing to repress `MKI67`/`TOP2A`/`CDK1` drops regulon activity below threshold and fails.
4. **Poised pre-teratoma chromatin mimic:** A Stage 2 blastema sample that passes 100% of RNA-seq panels (`POU5F1`/`NANOG` mRNA still `0.00`) but has open `PluripotencyEnhancers = 0.45` is rejected by the chromatin gate!
5. **Lineage super-enhancer erasure mimic:** A Stage 2 sample with open `BlastemaEnhancers` but collapsed `LineageSuperEnhancers = 0.30` is rejected.
6. **Locked `Hox13Locus` mimic:** A Stage 3 sample with closed `Hox13Locus = 0.20` is rejected.
7. **End-to-end CLI test:** `epimorph audit ... --regulons --chromatin ...` verifies combined RNA + regulon + chromatin auditing cleanly.
