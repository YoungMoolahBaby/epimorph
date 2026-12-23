# Phase 3 Technical Specification — Spatial Gradient Geometry & Paracrine L–R Verification

**Status:** Implemented & verified (58/58 tests passing across `tests/program.rs`, `tests/phase1.rs`, `tests/phase2.rs`, and `tests/phase3.rs`).
**Depends on:** Layer 2.5 hardened Phase 2 (`regulon`, `chromatin`, essential target guards).

---

## 1. Objective

Replace scalar `SPATIAL_POLARITY` inputs and bulk-only co-expression assumptions with two genuinely geometric,
multi-compartment bioinformatics engines:
1. **Spot-level Spatial Transcriptomics Geometry (`src/spatial.rs`):** Compute scale-invariant spatial
   autocorrelation (Moran's *I*), proximal–distal Spearman gradient monotonicity, epithelial organizer domain
   localization (*SHH*), and mesenchymal responder distance-decay (*PTCH1*/*GLI1*) directly from `(x, y)` spot
   coordinates.
2. **Multi-Compartment Ligand–Receptor Paracrine Verification (`src/paracrine.rs`):** Audit directed
   sender→receiver signaling across distinct tissue compartments (`epithelium`, `mesenchyme`, `schwann_nerve`,
   `endothelium`, `macrophage`), rejecting bulk/autocrine and deaf-receiver mimics.

---

## 2. Pre-Implementation Degassing (4 Traps Caught Before Coding)

| # | Trap | Why It Breaks Real Biology / Goodharts the Gate | Spec Defense |
|---|------|-------------------------------------------------|--------------|
| 1 | **Coordinate-unit dependence in Moran's *I*** | Using a fixed bandwidth (e.g. `sigma = 50.0`) breaks when one Visium export uses microns and another uses millimeters or pixel coordinates. | Compute kernel bandwidth adaptively as `sigma = 1.5 * median_nearest_neighbor_distance`, making Moran's *I* **100% invariant to uniform coordinate scaling and rigid translations/rotations**. |
| 2 | **Flat-field `0/0` NaN in Moran's *I*** | Uniform ectopic overexpression (`all spots = 0.90`) has zero spatial variance, causing `0/0` division by zero. | Explicitly guard variance `< 1e-6` → `SpatialVerdict::RejectedFlatField` before dividing. |
| 3 | **Right domains, wrong geometry** | Putting `SHH` in epithelium and `PTCH1` in mesenchyme passes domain-enrichment checks even if `PTCH1` peaks *far away* from the `SHH` organizer or is randomly scattered. | Require negative Spearman correlation (`rho_decay <= -0.55`) between mesenchymal `PTCH1`/`GLI1` and Euclidean distance to the nearest `SHH`+ epithelial organizer spot. |
| 4 | **Wrong-compartment / autocrine L–R gaming** | Bulk co-expression of `PDGFA` + `PDGFRA` or `SHH` + `PTCH1` can arise from autocrine fibroblasts while the nerve/Schwann or epithelial organizer compartment is silent. | Score directed `(sender_compartment: ligand) -> (receiver_compartment: receptor)` strictly in the designated compartments, enforcing `ligand >= min_ligand`, `receptor >= min_receptor`, and geometric coupling `sqrt(ligand * receptor) >= min_coupling`. |

---

## 3. Architecture & Modules

### A. `src/spatial.rs` — Spot-Level Spatial Transcriptomics Auditor
- **Input format (TSV/CSV):** `spot_id`, `x`, `y`, `compartment` (`epithelium` | `mesenchyme` | `other`), followed by normalized gene columns (`SHH`, `PTCH1`, `GLI1`, `WNT5A`, `HOXA13`, `HOXD13`).
- **Metrics computed for Stage 3 Patterning:**
  1. **Adaptive k-nearest-neighbor (`k=4`) Gaussian Moran's *I*** (`sigma = median_nn_dist`) on smooth tissue-wide morphogens (`WNT5A`, `HOXA13`, `HOXD13`) and within-mesenchyme responders (`PTCH1`, `GLI1`) — avoiding sharp basement-membrane step distortion across the epithelial monolayer while rejecting flat fields and spatially shuffled spots (`I >= 0.45`).
  2. **Proximal–Distal Spearman $\rho$** along the P–D axis (`x`) for `HOXA13`, `HOXD13`, `WNT5A` (requires `rho_pd >= 0.65`).
  3. **Epithelial Organizer Localization:** `mean(SHH | epithelium) - mean(SHH | mesenchyme) >= 0.40`.
  4. **Organizer→Responder Distance Decay:** For every mesenchymal spot, compute Euclidean distance to the nearest `SHH >= 0.50` epithelial organizer spot; require Spearman `rho(dist, PTCH1) <= -0.55` and `rho(dist, GLI1) <= -0.55`.
- Also derives a verified scalar `derived_spatial_polarity` in `0.0..=1.0` directly from these geometric checks so it can feed Stage 3 cleanly without trusting a hand-typed scalar.

### B. `src/paracrine.rs` — Multi-Compartment Ligand–Receptor Auditor
- **Input format (TSV/CSV):** Standard gene × compartment matrix (`gene\tepithelium\tmesenchyme\tschwann_nerve\tendothelium\tmacrophage`), parsed via `matrix::parse_matrix` + `orthologs::map_to_human` + `normalize::normalize_mapped_sample`.
- **Curated Directed Paracrine Axes (dual-axis `R9` provenance):**
  - Stage 1 (`wound`): `epithelium:WNT5A -> mesenchyme:ROR2`, `macrophage:TGFB3 -> mesenchyme:TGFBR2` (`tomasso_acomys`, `simkin2017`)
  - Stage 2 (`blastema`): `schwann_nerve:PDGFA -> mesenchyme:PDGFRA`, `schwann_nerve:OSM -> mesenchyme:OSMR`, `schwann_nerve:NRG1 -> mesenchyme:ERBB3` (`johnston2016`)
  - Stage 3 (`patterning`): `epithelium:SHH -> mesenchyme:PTCH1`, `mesenchyme:FGF10 -> epithelium:FGFR2` (`cohn2011`)
  - Stage 4 (`outgrowth`): `mesenchyme:VEGFA -> endothelium:KDR`, `mesenchyme:NGF -> schwann_nerve:NTRK1` (`o2_diffusion_limit_200um`, `murugan2022`)
- Strict coverage: missing required compartment or gene fails with `ParacrineVerdict::RejectedInsufficientCoverage`.

### C. CLI Subcommands (`src/main.rs`)
- `epimorph spatial <spots.tsv|csv> [--format table|json]` — runs Stage 3 spatial geometry audit and prints Moran's *I*, P–D Spearman $\rho$, organizer localization, distance-decay $\rho$, and verdict.
- `epimorph paracrine <compartments.tsv|csv> --stage <wound|blastema|patterning|outgrowth> [--species human|mouse] [--scale pre-scaled|raw-counts|log2-cpm] [--format table|json]` — audits multi-compartment L–R signaling.
- `epimorph provenance` — extended to include all paracrine axes and spatial geometry thresholds.

---

## 4. Phase 3 Red-Team Goodhart Exit Criteria

Phase 3 is done when all of the following pass in `cargo test`:
1. **Spot-permutation killer:** Taking a passing Stage 3 spatial transcriptomics grid and permuting `(x, y)` coordinates across spots (preserving exact bulk means, variances, and distributions!) **fails** with `RejectedSpatialAutocorrelation` / `RejectedGradientCollapse`.
2. **Coordinate-scale invariance:** Multiplying all `(x, y)` coordinates by `1000×` (mm → µm) and translating by `(+500, -200)` produces identical Moran's *I*, Spearman $\rho$, and `Pass` verdict.
3. **Flat ectopic overexpression mimic:** Uniform `0.90` expression across all spots triggers `RejectedFlatField` (no `NaN`).
4. **Inverted / mislocalized responder mimic:** Epithelial `SHH` high at `y=0`, but mesenchymal `PTCH1`/`GLI1` peaking *far* from the organizer fails organizer-to-responder distance decay.
5. **Uncoupled / deaf-receiver paracrine mimic:** High Schwann `PDGFA`/`OSM`/`NRG1` with near-zero mesenchymal `PDGFRA`/`OSMR`/`ERBB3` fails Stage 2 paracrine audit.
6. **Wrong-compartment (autocrine) mimic:** Putting `PDGFA`/`OSM`/`NRG1` in `mesenchyme` while `schwann_nerve` is silent fails Stage 2 paracrine audit.
7. **End-to-end CLI tests:** `epimorph spatial` and `epimorph paracrine` pass on positive synthetic fixtures and exit `2` on adversarial mimics.
