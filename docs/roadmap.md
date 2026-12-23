# Build Plan & Specifications Roadmap

This document is the phased engineering and scientific roadmap for `epimorph`, focused on **molecular biology,
bioinformatics, and Goodhart-gated verification** (`R8`, `R9`).

Every phase ends with an explicit **Phase Goodhart Gate**: a concrete adversarial test proving the new
capability cannot be gamed by a degenerate biological or statistical mimic.

---

## Guiding Constraints

1. **Goodhart-gated from day one (`R8`).** No score, classifier, or stage gate is merged without a red-team
   mimic that tries to fool it and is verified to fail.
2. **Evidence-typed everywhere (`R9`).** Measured empirical quantities carry citations and species tags;
   unmeasured adult-human kinetics stay explicitly tagged `[hypothesis]` until grounded in data.
3. **Zero-dependency core crate where practical.** Keep the Rust verification core fast, deterministic,
   inspectable, and scriptable against outputs from standard bioinformatics pipelines (Scanpy/AnnData, Seurat,
   pySCENIC, CellChat/NicheNet).

---

## Phase 0 — Goodhart-Gated Foundation *(Complete)*

- **Specs:** `R1`–`R9` ([spec.md](file:///C:/dev/epimorph/docs/spec.md)), anti-Goodhart framework
  ([goodhart.md](file:///C:/dev/epimorph/docs/goodhart.md)), cited molecular GRN ([grn.md](file:///C:/dev/epimorph/docs/grn.md)),
  curated public dataset registry ([datasets.md](file:///C:/dev/epimorph/docs/datasets.md)), updated stages and
  open problems.
- **Code:** 15-module coupled daily GRN executor ([src/lib.rs](file:///C:/dev/epimorph/src/lib.rs),
  [src/program.rs](file:///C:/dev/epimorph/src/program.rs)), HGNC gene-panel & cell-cycle-confounder auditor
  ([src/signature.rs](file:///C:/dev/epimorph/src/signature.rs)), and 20 passing integration + red-team tests
  ([tests/program.rs](file:///C:/dev/epimorph/tests/program.rs)).

---

## Phase 1 — Real Multi-Omics Ingestion, Normalization & CLI Auditor *(Complete — see [phase1-spec.md](file:///C:/dev/epimorph/docs/phase1-spec.md))*

**Goal:** Run the Goodhart-gated bioinformatics auditor directly on real public pseudobulk expression matrices
(from GEO / CELLxGENE), rather than only synthetic in-memory vectors.

### Specifications
- **CLI interface (`src/main.rs`):**
  - `epimorph simulate` — run the coupled daily GRN simulator and print the trace + `R9` provenance audit.
  - `epimorph audit <file.tsv|csv> --stage <stage> [--species human|mouse]` — audit one or more expression
    profiles (single-sample 2-column or multi-sample gene×sample matrix) and emit a structured report.
  - `epimorph provenance` — list every `[hypothesis]` parameter/edge in the codebase as an explicit scientific
    debt ledger.
- **Scale-invariant normalization (`src/normalize.rs`):**
  - Support raw counts / CPM / `log1p(CPM)` / within-sample rank-percentile normalization so differences in
    sequencing depth or library scaling cannot trivially trip or bypass thresholds.
- **Cross-species ortholog mapping (`src/orthologs.rs` + `data/`):**
  - Explicit Mouse (MGI) → Human (HGNC) gene mapping for all panel genes (e.g., `Prrx1` → `PRRX1`, `Mafb` →
    `MAFB`), with explicit warnings for non-1:1 orthologs and known regulatory divergences (e.g., `FGF8` in
    genital tubercle vs. limb AER, `cohn2011`).
- **Curated benchmark fixtures (`fixtures/`):**
  - Lightweight, documented pseudobulk benchmark profiles derived from `GSE135985` / `GSE143888` (mouse P3
    digit-tip blastema), `GSE224879` (*Acomys* scarless vs. *Mus* fibrotic wound), plus negative controls
    (uninjured adult stroma, fibrotic scar, and hyperproliferating sarcoma/tumor controls).

### Phase 1 Goodhart Gate
- Real blastema & scarless-wound fixtures must pass their stage gates **after masking all cell-cycle confounder
  genes**, while tumor/sarcoma controls, fibrotic scars, and uninjured controls must be rejected with explicit
  mimic diagnoses.
- Scaling a negative-control library by `10×` or `0.1×` must never flip a `Rejected` verdict to `Pass`.

---

## Phase 2 — TF Regulon Activity & Chromatin-Accessibility Gates *(Complete — see [phase2-spec.md](file:///C:/dev/epimorph/docs/phase2-spec.md))*

**Goal:** Move beyond unweighted marker panel averages (which can be gamed by ectopic expression of 1–2 marker
genes) to **directed TF regulon activity** and **chromatin-state verification**.

### Specifications
- **Signed TF→target regulons (`src/regulon.rs`, `data/regulons/`):**
  - Represent key regulators (*YAP1*/TEAD, *SMAD2/3*, *PRRX1*, *MSX1*, *LEF1*/β-catenin, *GLI1/2/3*, *HOXA13*,
    *AR*/*MAFB*, *TP53*, *NFKB1*/SASP) as weighted, signed target-gene sets with literature/database provenance.
  - Score regulon activity by downstream target concordance (weighted mean / rank enrichment) rather than TF
    transcript abundance alone.
- **Chromatin / enhancer gate (`ChromatinProfile`):**
  - Optional ATAC-seq / histone-mark summary input per stage checking:
    - Stage 2: regenerative/developmental enhancers accessible (`H3K27ac`↑ / `H3K27me3`↓), somatic lineage
      super-enhancers retained, and pluripotency enhancers (*POU5F1*/*NANOG*) kept closed.
    - Stage 3: caudal 5' *HOX* locus (*HOXA13*/*HOXD13*) active and un-silenced.

### Phase 2 Goodhart Gate
- **TF-mRNA-only mimic:** Overexpressing a master TF transcript (e.g., `PRRX1 = 1.0` or `AR = 1.0`) without
  concordant downstream target activation or with closed target chromatin must fail (`RejectedRegulonDiscordant`).

---

## Phase 3 — Spatial Gradient Analysis & Ligand–Receptor Paracrine Verification *(Complete — see [phase3-spec.md](file:///C:/dev/epimorph/docs/phase3-spec.md))*

**Goal:** Replace scalar `spatial_polarity` with genuine **spatial transcriptomics geometry checks** and
**multi-compartment ligand–receptor (L–R) coupling audits**.

### Specifications
- **Spatial module (`src/spatial.rs`):**
  - Ingest spot-level spatial coordinates `(x, y)` + gene expression.
  - Compute proximal–distal gradient monotonicity, spatial autocorrelation (Moran's *I*), and domain separation
    between epithelial organizer (*SHH*) and mesenchymal responders (*PTCH1*/*GLI1*/*WNT5A*/*HOXA13*).
- **Compartment L–R audit (`src/paracrine.rs`):**
  - Verify coupled sender→receiver signaling across compartments rather than bulk averages:
    - Stage 1: wound epidermis ↔ dermal stroma (*WNT5A*, *TGFB3*)
    - Stage 2: nerve/Schwann precursor ↔ blastema mesenchyme (*PDGFA*→*PDGFRA*, *OSM*→*OSMR*, *NRG1*→*ERBB2/3*)
    - Stage 3: urethral plate epithelium ↔ mesenchyme (*SHH*→*PTCH1*, *FGF10*→*FGFR2*)
    - Stage 4: endothelium ↔ stroma ↔ peripheral nerve (*VEGFA*→*KDR*, *NGF*→*NTRK1*)

### Phase 3 Goodhart Gate
- **Spot-permutation invariance killer:** Randomly permuting spot `(x, y)` coordinates of a passing Stage 3
  spatial dataset (preserving exact bulk means and variances while destroying spatial organization) must fail
  Stage 3 patterning every time.
- **Uncoupled-compartment mimic:** High ligand in bulk with zero receptor expression in the target compartment
  must fail the paracrine audit.

---

## Phase 4 — Empirical Calibration, Parameter Uncertainty & Safety-Envelope Sweeps *(Complete — see [phase4-spec.md](file:///C:/dev/epimorph/docs/phase4-spec.md))*

**Goal:** Ground kinetic rates where longitudinal data exist, and map the **robust safety envelope** across
remaining `[hypothesis]` uncertainties.

### Specifications
- **Uncertainty-bounded parameters:** Replace point-estimate `[hypothesis]` rates in
  [src/program.rs](file:///C:/dev/epimorph/src/program.rs) with `(min, nominal, max)` intervals derived from
  longitudinal data (`GSE143888` time course, *Acomys* wound healing days, human peripheral nerve elongation
  ~1–3 mm/day, human fetal gestational timelines).
- **Monte Carlo / Latin-hypercube sweep runner (`epimorph sweep`):**
  - Sample parameter space and classify outcomes (`Complete`, `Blocked`, `Goodharted`, `Stalled`, `Aborted`).
  - Rank `[hypothesis]` parameters by global sensitivity (which unknowns most strongly govern genomic
    instability, teratoma escape, ischemic necrosis, or fibrotic relapse).

### Phase 4 Goodhart Gate
- **Anti-overfitting / fragility check:** A program that passes only at a narrow nominal point while failing
  under small perturbations of `[hypothesis]` rates is explicitly flagged as a fragile envelope rather than
  reported as a solved trajectory.

---

## Phase 5 — Cross-Species Regenerative Gap Ledger (Axolotl → Mouse → Human) *(Complete — see [phase5-spec.md](file:///C:/dev/epimorph/docs/phase5-spec.md) & [cross-species.md](file:///C:/dev/epimorph/docs/cross-species.md))*

**Goal:** Maintain a machine-readable, cited comparative ledger documenting exactly which regulatory edges are
conserved, attenuated, or epigenetically locked in adult human tissue.

### Specifications
- Structured comparative table (`docs/cross-species.md` + `data/cross_species.toml`) linking each open problem
  in [open-problems.md](file:///C:/dev/epimorph/docs/open-problems.md) to:
  1. Conserved vs. divergent regulons across axolotl (`GSE106269`), *Acomys* (`GSE224879`), *Mus* (`GSE135985`,
     `GSE143888`), and human (`rinn2006`, fetal urogenital atlases),
  2. Current empirical ceiling, and
  3. The falsifiable bioinformatics or preclinical milestone required to upgrade an edge from `[hypothesis]` to
     measured status.

---

## Immediate Next Sprint (Starting Phase 1)

1. Add CLI subcommands (`simulate`, `audit`, `provenance`) to [src/main.rs](file:///C:/dev/epimorph/src/main.rs).
2. Add within-sample normalization (`src/normalize.rs`) and Mouse→Human ortholog mapping (`src/orthologs.rs`).
3. Add documented pseudobulk benchmark fixtures and scale-invariance / negative-control Goodhart tests.
