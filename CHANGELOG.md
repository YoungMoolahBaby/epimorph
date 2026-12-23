# Changelog

All notable changes to `epimorph` are documented in this file.

## [1.0.0] — 2026-12-23

First public, degassed release of `epimorph`: a zero-dependency Rust specification, coupled 17-module GRN simulator, and Goodhart-gated (`R8`), dual-provenance (`R9`) bioinformatics verification engine for controlled, scar-free in-place organ regeneration.

### Architecture & Verification Engines (Phases 0–5)
- **GRN Simulator (`src/lib.rs`, `src/program.rs`):** 17-module coupled daily state executor with dual-axis `R9` provenance (`mechanism` vs. `quantification`), Day-0 safety invariants, Hill fibrotic repression, nerve-dependent blastema decay, perfusion-deficit hypoxia, replication-stress instability, and orthogonal holdout audits (`R8`).
- **Transcriptional & Regulon Auditors (`src/signature.rs`, `src/regulon.rs`, `src/chromatin.rs`):** HGNC transcriptional gene panels (strict coverage, cell-cycle confounder rejection, peak-gene exclusion ceilings, pathway breadth floors, either-sex maturation axes), signed TF→target regulons catching silent-transgene/unliganded-TF mimics, and enhancer ATAC/H3K27ac chromatin gates catching poised pre-teratoma enhancers.
- **Spatial & Paracrine Verifiers (`src/spatial.rs`, `src/paracrine.rs`):** Rotation- and scale-invariant 2D PCA / tie-inclusive kNN Moran's *I* spatial transcriptomics geometry engine, plus 9 directed multi-compartment ligand→receptor paracrine axes across Stages 1–4.
- **Safety Envelope & Cross-Species Ledger (`src/sweep.rs`, `src/gaps.rs`):** Deterministic SplitMix64 Latin-Hypercube safety-envelope sweep & global Spearman sensitivity ranking across 15 axes, plus machine-verifiable cross-species regenerative gap ledger (`Axolotl → Acomys → Mus → Adult Human`).
- **Bioinformatics Ingestion (`src/matrix.rs`, `src/orthologs.rs`, `src/normalize.rs`, `src/mex.rs`):** UTF-8 BOM & R-quoted CSV/TSV matrix parser, explicit Mouse→Human ortholog registry (`Cxcl1/Cxcl2 → CXCL8`, `Fgf8` Cohn 2011 warning), scale-invariant normalization, and zero-dependency streaming 10x Cell Ranger MEX whole-tissue & orthogonal marker-stratified compartment aggregator.

### Real Multi-Omics Empirical Calibration (Phases 6–9, 6 Independent NCBI GEO Datasets)
Calibrated across **172,311+ classified single cells + 53 bulk RNA-seq samples** (compact ~4–21 KB fixtures in `fixtures/geo/`):
- **`GSE143888`** (Johnson et al. 2020, 40,190 mouse digit-tip cells): Stage 2 blastema calibration, mesenchymal vs. epithelial `En1` compartment discovery, and paracrine validation (`schwann_pdgfa_pdgfra`, `wound_epidermis_wnt5a_ror2`, `mesenchyme_fgf10_fgfr2`).
- **`GSE135985`** (Storer et al. 2020, 11,313 cells across `Uninjured`, `Regen_10dpa`, `Regen_14dpa`, matched P2 fibrotic scar `NonRegen_10dpa`, and `Terminated_56dpa`): cross-lab Stage 2 blastema vs. P2 scar separation (`En1`, `Tnf`/`Il1b`/`Nos2`) and Stage 6 non-senescent `56dpa` termination gate (mathematically disjoint from Stage 2 at `cc_mean = 3.50`).
- **`GSE224879`** (17 *Acomys cahirinus* scarless ear regeneration replicates): Stage 1 `calibrated-wound` gate (`TGFB3 > TGFB1`, `17/17` biological replicates passing, rejecting *Mus* P2 scar).
- **`GSE99671`** (36 fresh-frozen human osteosarcomas & paired normal bone): **0/18 (`0.0%` FP)** across Stages 1, 2, 3, 5, and 6 — even with `LIN28A` adversarially masked.
- **`GSE174712`** (Amato & Yao 2021, 81,767 mouse embryonic male & female genital tubercle cells across `E14.5–E18.5`) & **`GSE175498`** (Armfield & Cohn 2021, 39,041 independent Martin Cohn lab E14.5 cells): organ-specific Stage 3 `calibrated-patterning` (`epithelium:SHH → mesenchyme:PTCH1/GLI1/WNT5A/HOX13`, `10/10` genital tubercles passing vs. `0` digit tips), Stage 5 either-sex `calibrated-maturation` (cell-cycle-independent autosomal `ESR1`/`PGR`/`MAFB`/`SRD5A2` with zero karyotype leakage, holdout-validated on independent `E18.5` replicates), and **5/9** paracrine axes upgraded to `[mammal]` (`epithelium_shh_ptch1`, `mesenchyme_vegfa_kdr`).
- **Longitudinal Kinetics Alignment (`src/kinetics.rs`, CLI: `epimorph kinetics`):** Extracts 12 empirical `[mammal]` daily slopes across 4 longitudinal GEO time courses and audits GRN simulator temporal sign alignment while keeping adult-human timescale translation explicitly tagged `[hypothesis]`.

### Verification
- **93/93** automated integration, bioinformatics, real-GEO, cross-lab holdout, CLI, and adversarial red-team Goodhart tests passing with zero compiler warnings and zero external crate dependencies.
