# epimorph

A **Goodhart-gated, evidence-typed molecular & bioinformatics specification** of in-place organ regeneration,
paired with a coupled GRN/state executor and gene-signature auditor in Rust.

**Status: speculative.** No part of this can be performed on a human today. Nothing here is medical advice or a
laboratory protocol. The repository exists to state the molecular, bioinformatics, and safety requirements
precisely — and to block degenerate biological mimics from passing naive proxies.

## The target

> Regrow the organ in place, from the patient's own cells, by re-running the developmental program that built it
> originally, to the adult form the genome specifies, connected to the patient's own nerves and blood supply, and
> then stop.

The technical name is *controlled, scar-free epimorphic regeneration*. The reference organ is the external
genitalia, because the embryonic patterning of the genital tubercle (*SHH*, *WNT5A*, *HOXA13*/*HOXD13*,
*AR*/*MAFB*) is well mapped and shares core modules — while revealing crucial divergences (`FGF8`, Cohn 2011) —
with the regenerating vertebrate limb.

## Documentation

- [docs/spec.md](file:///C:/dev/epimorph/docs/spec.md) — Requirements `R1`–`R9`, including `R8` (Goodhart-gated
  orthogonal verification) and `R9` (evidence provenance).
- [docs/goodhart.md](file:///C:/dev/epimorph/docs/goodhart.md) — Anti-Goodhart architecture: control-proxy vs.
  holdout-audit splits, cell-cycle-regressed transcriptomic scoring, and the red-team mimic catalog.
- [docs/grn.md](file:///C:/dev/epimorph/docs/grn.md) — Cited molecular pathways, HGNC gene circuits, endogenous
  couplings, and reference key across Stages 1–6.
- [docs/stages.md](file:///C:/dev/epimorph/docs/stages.md) — Stage-by-stage entry gates, control proxies,
  orthogonal holdout audits, and rejected mimics.
- [docs/datasets.md](file:///C:/dev/epimorph/docs/datasets.md) — Curated public multi-omics dataset registry
  (`GSE135985`, `GSE143888`, `GSE106269`, `GSE224879`, `GSE224433`, Rinn 2006, fetal urogenital atlases) and
  bioinformatics validation protocol.
- [docs/open-problems.md](file:///C:/dev/epimorph/docs/open-problems.md) — Ranked biological and bioinformatics
  bottlenecks.
- [docs/cross-species.md](file:///C:/dev/epimorph/docs/cross-species.md) — Comparative regenerative gap ledger
  across Axolotl → *Acomys* → *Mus* → Adult Human with falsifiable milestones.
- [docs/calibration-gse143888.md](file:///C:/dev/epimorph/docs/calibration-gse143888.md),
  [docs/calibration-cross-geo.md](file:///C:/dev/epimorph/docs/calibration-cross-geo.md),
  [docs/calibration-phase7.md](file:///C:/dev/epimorph/docs/calibration-phase7.md),
  [docs/degas-phase7_5.md](file:///C:/dev/epimorph/docs/degas-phase7_5.md),
  [docs/calibration-phase8.md](file:///C:/dev/epimorph/docs/calibration-phase8.md), &
  [docs/degas-phase8_5.md](file:///C:/dev/epimorph/docs/degas-phase8_5.md) — Empirical calibration across
  **6 independent real NCBI GEO datasets** (**172,311+ classified single cells + 53 bulk RNA-seq samples**):
  `GSE143888` (40,190 mouse digit-tip cells), `GSE135985` (11,313 cells including matched P2 scar & `56dpa`
  termination), `GSE174712` (81,767 mouse embryonic male & female genital tubercle cells across `E14.5–E18.5`),
  `GSE175498` (39,041 independent Martin Cohn lab E14.5 genital tubercle cells), `GSE99671` (36 human
  osteosarcoma tumors & paired normal bone: `0/18` false positives across Stages 1, 2, 3, 5, and 6), and
  `GSE224879` (17 *Acomys* scarless ear regeneration replicates).
- [docs/roadmap.md](file:///C:/dev/epimorph/docs/roadmap.md) — Phased build plan and specifications (Phases 0–8,
  all implemented, degassed, and Goodhart-gated).

## The Goodhart-gated program

| # | Stage | Control exit proxy | Orthogonal holdout audit (`R8`) | Rejected mimic |
|---|-------|--------------------|---------------------------------|----------------|
| 1 | Permissive wound | Fibrosis suppressed (*EN1*/YAP/*TGFB1*) | Signaling wound epidermis (*KRT17*/*DLX5*) + viability | Chronic non-healing ulcer |
| 2 | Blastema | Lineage-restricted progenitors (*PRRX1*/*MSX1*) | Pluripotency repressed (*POU5F1*/*NANOG*), lineage fidelity, genomic stability, cell-cycle-regressed identity | Teratoma drift; sarcoma/dysplasia |
| 3 | Patterning | Bulk morphogens (*SHH*/*WNT5A*/*HOXA13*) | Spatial gradient polarity | Uniform ectopic "flat blob" |
| 4 | Outgrowth | Juvenile size reached | Microvascular perfusion, innervation, viability | Edematous / ischemic mass |
| 5 | Maturation | Adult size reached | *AR*/*MAFB* hormonal maturation, low fibrosis, vascular + neural continuity | Fibrotic / non-functional hypertrophy |
| 6 | Termination | Proliferation & progenitors at baseline | Low senescence/SASP (*CDKN2A*/*IL6*), intact viability & form | Senescent (SASP) or necrotic "false stop" |

A stage may not start until the previous stage's control proxies **and** orthogonal holdout audits pass. Safety
invariants (`Proliferation`, `Pluripotency`, `GenomicInstability`, `Viability`) are checked on every simulated day.

## The code

A dependency-free Rust crate:

- [src/lib.rs](file:///C:/dev/epimorph/src/lib.rs) — 17-module tissue state, dual-axis `Evidence`/`Provenance`
  types, coupled biological feedbacks (inflammation, Hill fibrotic repression, nerve-support blastema decay,
  perfusion-deficit hypoxia, replication-stress instability, SASP feedback), and the Goodhart-gated executor.
- [src/program.rs](file:///C:/dev/epimorph/src/program.rs) — The cited, dual-provenance six-stage reference program.
- [src/signature.rs](file:///C:/dev/epimorph/src/signature.rs) — Transcriptional HGNC gene-panel auditor with
  strict coverage checks, cell-cycle confounder detection, mean + peak-gene exclusions, pathway breadth floors,
  either-sex maturation axes, and spatial-gradient checks.
- [src/regulon.rs](file:///C:/dev/epimorph/src/regulon.rs) — Signed directed TF→target regulon activity &
  TF-vs-target discordance engine (rejects silent-transgene / unliganded-TF mimics).
- [src/chromatin.rs](file:///C:/dev/epimorph/src/chromatin.rs) — Enhancer ATAC/H3K27ac chromatin-accessibility
  gate (catches poised pre-teratoma pluripotency enhancers, erased lineage super-enhancers, locked *HOX13*).
- [src/spatial.rs](file:///C:/dev/epimorph/src/spatial.rs) — Spot-level `(x, y)` spatial transcriptomics geometry
  engine (scale-invariant kNN Moran's *I*, P–D Spearman monotonicity, epithelial *SHH* organizer enrichment, and
  mesenchymal *PTCH1*/*GLI1* distance-decay coupling).
- [src/paracrine.rs](file:///C:/dev/epimorph/src/paracrine.rs) — Multi-compartment directed ligand→receptor
  paracrine verifier across Stages 1–4 (rejects deaf-receiver and wrong-compartment autocrine mimics).
- [src/sweep.rs](file:///C:/dev/epimorph/src/sweep.rs) — Deterministic SplitMix64 Latin-Hypercube safety-envelope
  sweep & global Spearman sensitivity engine across 15 uncertain axes (catches point-tuned fragile trajectories).
- [src/gaps.rs](file:///C:/dev/epimorph/src/gaps.rs) — Machine-verifiable cross-species regenerative gap ledger
  (`Axolotl → Acomys → Mus → Adult Human`) enforcing `R9` consistency against simulator hypothesis debt.
- [src/orthologs.rs](file:///C:/dev/epimorph/src/orthologs.rs) — Explicit Mouse→Human ortholog registry
  (`OneToOne`, `FunctionalHomolog` for `Cxcl1`/`Cxcl2` → `CXCL8`, `DivergentWarning` for `Fgf8`).
- [src/normalize.rs](file:///C:/dev/epimorph/src/normalize.rs) — Scale-invariant normalization (`pre-scaled`,
  `raw-counts` with background-gene and library-size guards, `log2-cpm`) + matched-baseline `log2FC`.
- [src/matrix.rs](file:///C:/dev/epimorph/src/matrix.rs) — Single- and multi-sample CSV/TSV reader (UTF-8 BOM
  and R-quoted CSV safe, case-insensitive duplicate-gene collision aggregation + warnings).
- [src/mex.rs](file:///C:/dev/epimorph/src/mex.rs) — Zero-dependency streaming 10x Cell Ranger MEX (`genes.tsv` +
  `matrix.mtx`) whole-tissue and orthogonal marker-stratified compartment pseudobulk aggregator.
- [src/calibrated.rs](file:///C:/dev/epimorph/src/calibrated.rs) — Real-GEO empirically calibrated (`[mammal]`)
  Stage 1 *Acomys* wound (`GSE224879`), Stage 2 blastema (`GSE143888;GSE135985;GSE99671`), Stage 3 genital
  tubercle `SHH` patterning (`GSE174712`), Stage 5 either-sex hormonal maturation (`GSE174712`, autosomal
  `ESR1`/`PGR`/`MAFB`/`SRD5A2`), and Stage 6 `56dpa` termination (`GSE135985`) auditors.
- [src/main.rs](file:///C:/dev/epimorph/src/main.rs) — CLI (`simulate`, `sweep`, `audit`, `calibrated-wound`,
  `calibrated-blastema`, `calibrated-patterning`, `calibrated-maturation`, `calibrated-termination`, `spatial`,
  `paracrine`, `gaps`, `mex-pseudobulk`, `provenance`).
- [tests/program.rs](file:///C:/dev/epimorph/tests/program.rs) & `tests/phase1..8_5.rs` — 90 integration,
  bioinformatics, spatial, paracrine, envelope-sweep, gap-ledger, 6-dataset real-GEO, CLI, and red-team Goodhart
  tests.

```bash
cargo run -- simulate
cargo run -- sweep --samples 200 --uncertainty 0.25
cargo run -- audit fixtures/synthetic/mouse_blastema_benchmark.tsv --stage blastema --species mouse --scale raw-counts --baseline uninjured_stump --regulons --chromatin fixtures/synthetic/mouse_blastema_chromatin.tsv
cargo run -- spatial fixtures/synthetic/stage3_spatial_grid.tsv
cargo run -- paracrine fixtures/synthetic/compartment_paracrine_matrix.tsv --stage blastema
cargo run -- gaps
cargo run -- provenance
cargo test
```

## Evidence tags (`R9`)

Every biological claim in `docs/` and every edge/audit in `src/` carries one of:

- `[human]` observed in humans
- `[mammal]` shown in a non-human mammal
- `[vertebrate]` shown in amphibians or fish
- `[hypothesis]` not demonstrated (all continuous human kinetic rates remain explicitly tagged `[hypothesis]`)

## License

MIT.
