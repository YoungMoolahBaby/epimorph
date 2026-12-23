# Contributing to `epimorph`

`epimorph` is an open, Goodhart-gated (`R8`), evidence-typed (`R9`) specification and bioinformatics verification engine for controlled, scar-free organ regeneration. Contributions from computational biologists, developmental biologists, and Rust engineers are warmly welcome.

## Core Design Principles (Non-Negotiable)

Every pull request must preserve four foundational invariants:

1. **Goodhart-Gated Verification (`R8`):**
   - Never add a new positive gate, score, or classifier without an explicit **adversarial red-team mimic test** proving degenerate biological states (e.g., cell-cycle-confounded sarcoma, fibrotic scar, unliganded TF/receptor, karyotype leakage, flat uniform morphogen blob, senescent SASP arrest, or scale-confusion raw counts) are rejected.
   - Never weaken an existing adversarial red-team test to make a new dataset pass; instead investigate the biology (e.g., compartment specificity, fetal vs. adult `TissueAge`, or cross-lab normalization).
2. **Strict Dual-Axis Evidence Provenance (`R9`):**
   - Every biological claim, threshold, and kinetic parameter distinguishes **mechanism** vs. **quantification** using `[human]`, `[mammal]`, `[vertebrate]`, or `[hypothesis]`.
   - Never label mouse or *Acomys* numbers as `[human]`, and never label synthetic fixtures as real GEO data.
3. **Zero-Dependency Core Crate:**
   - Keep `Cargo.toml` free of external crate dependencies so the verification core remains fast, deterministic, auditable, and easy to call from Scanpy/AnnData, Seurat, or shell pipelines.
4. **Compact Fixtures Only (No Large Raw Archives in Git):**
   - Raw 10x MEX matrices, `.tar.gz`, `.h5ad`, or `.bam` files belong in an external cache outside the repository.
   - Commit only compact, provenance-headed panel TSVs (typically `< 30 KB`) under `fixtures/geo/<GSE_ACCESSION>/`, along with exact genome-wide normalization notes and cell/UMI counts.

## High-Value v1.x Research Frontiers

If you are looking for impactful places to build on v1.0:

1. **Real Spatial Transcriptomics Calibration (`src/spatial.rs`):**
   - Ingest public Visium / Slide-seq coordinates + expression from embryonic genital tubercle, limb bud, or regenerating digit tip to upgrade `SPATIAL_GEOMETRY_PROVENANCE` quantification from `[hypothesis]` to `[mammal]`.
2. **Real Chromatin / ATAC-seq Calibration (`src/chromatin.rs`):**
   - Calibrate enhancer accessibility gates (`BLASTEMA_ENHANCERS`, `LINEAGE_SUPER_ENHANCERS`, `PLURIPOTENCY_ENHANCERS`, `HOX13_LOCUS`, `SASP_ENHANCERS`) on real public ATAC-seq / H3K27ac peak matrices.
3. **Human Fetal Genital & Soft-Tissue Sarcoma Cohorts:**
   - Validate Stage 3/5 gates on human fetal external genitalia scRNA-seq (`[human]`) and expand negative-control stress testing beyond human osteosarcoma (`GSE99671`) to human fibrosarcoma, synovial sarcoma, and keloid dermal scars.
4. **Upstream Pipeline Adapters:**
   - Companion Python/R scripts (outside the zero-dependency Rust core) exporting Scanpy `AnnData` or Seurat objects directly into `epimorph` TSV inputs.

## Development Workflow

```bash
cargo test
cargo doc --no-deps
cargo run -- provenance
cargo run -- kinetics
```

All PRs should pass `cargo test` with zero warnings and update `docs/` and `src/gaps.rs` when an empirical milestone is retired.
