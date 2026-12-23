# epimorph

A **Goodhart-gated (`R8`), evidence-typed (`R9`) molecular specification, 17-module GRN simulator, and multi-omics bioinformatics verification engine** for controlled, scar-free in-place organ regeneration — written in zero-dependency Rust and empirically calibrated across **6 independent real NCBI GEO datasets** (**172,311+ classified single cells + 53 bulk RNA-seq samples**).

**Status: v1.0.0 (speculative research foundation).** No part of this can be performed on a human today. Nothing here is medical advice or a laboratory protocol. The repository exists to state the molecular, bioinformatics, and safety requirements precisely, benchmark them against real public genomics data, and block degenerate biological mimics (cancer, teratoma, fibrotic scar, unliganded receptors, karyotype leakage, flat morphogen blobs, senescent SASP arrest) from passing naive proxies.

## The target

> Regrow the organ in place, from the patient's own cells, by re-running the developmental program that built it originally, to the adult form the genome specifies, connected to the patient's own nerves and blood supply, and then stop.

The technical name is *controlled, scar-free epimorphic regeneration*. The reference organ is the external genitalia (of either sex), because embryonic patterning of the genital tubercle (*SHH*, *WNT5A*, *FGF10*, *HOXA13*/*HOXD13*, and sexually dimorphic *AR*/*SRD5A2*/*MAFB* vs. *ESR1*/*PGR*) is well mapped and shares core modules — while revealing crucial organ divergences (`FGF8`, Cohn 2011) — with the regenerating vertebrate limb.

## Quickstart

Requires only a standard Rust toolchain (`rustc` / `cargo`, edition 2021, zero external dependencies):

```bash
# Run the full 93-test suite (real GEO cohorts, cross-lab holdouts, CLI, and adversarial red-team mimics)
cargo test

# Run the coupled 17-module GRN simulator & R9 dual-axis provenance report
cargo run -- simulate
cargo run -- provenance

# Run Latin-Hypercube safety-envelope sweep & global Spearman sensitivity ranking (15 axes)
cargo run -- sweep --samples 200 --uncertainty 0.25

# Audit real NCBI GEO cohorts directly out of the box:
cargo run -- calibrated-wound fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv --species mouse
cargo run -- calibrated-blastema fixtures/geo/GSE135985/compartments_Regen_14dpa_log2cpm.tsv --species mouse
cargo run -- calibrated-blastema fixtures/geo/GSE99671/human_osteosarcoma_vs_normal_log2cpm.tsv --species human
cargo run -- calibrated-patterning fixtures/geo/GSE175498/compartments_E14.5_Cohn_Male_log2cpm.tsv --species mouse --age embryonic
cargo run -- calibrated-maturation fixtures/geo/GSE174712/compartments_E18.5_M2_log2cpm.tsv --axis androgen --species mouse --age embryonic
cargo run -- calibrated-maturation fixtures/geo/GSE174712/compartments_E18.5_F2_log2cpm.tsv --axis estrogen --species mouse --age embryonic
cargo run -- calibrated-termination fixtures/geo/GSE135985/compartments_Terminated_56dpa_log2cpm.tsv --species mouse

# Run empirical longitudinal kinetics alignment, paracrine L-R, spatial geometry, and cross-species gap ledger:
cargo run -- kinetics
cargo run -- paracrine fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv --stage patterning --species mouse --scale log2-cpm
cargo run -- spatial fixtures/synthetic/stage3_spatial_grid.tsv
cargo run -- gaps
```

## Real NCBI GEO Empirical Benchmarks (`fixtures/geo/`)

| GEO Accession | Study & Biology | Scale | Calibrated Stage / Role | Key Empirical Result |
|---|---|---|---|---|
| `GSE224879` | *Acomys cahirinus* scarless ear regeneration (`24h`, `d15`) | 17 bulk RNA-seq replicates | Stage 1 `calibrated-wound` | **17/17** replicates pass (`TGFB3 > TGFB1`, `IL1B` clears `3.89→0.16`, `NOS2=0`); *Mus* P2 scar rejected |
| `GSE143888` | Johnson et al. (2020) mouse P3 digit tip (`UA`, `11–17dpa`) | 40,190 single cells | Stage 2 `calibrated-blastema`, paracrine | `En1` suppression is mesenchyme-specific (`0.35–1.87` vs. `7.8–8.4` epithelium); `Shh=0`, `Srd5a2=0` |
| `GSE135985` | Storer et al. (2020) P3 regen vs. P2 scar & `56dpa` termination | 11,313 single cells | Stage 2 & Stage 6 `calibrated-termination` | **6/6** active blastemas (`cc=3.98–6.34`) strictly disjoint from quiescent `56dpa` (`cc=2.16`) & P2 scar (`En1=3.90`) |
| `GSE99671` | Human fresh-frozen osteosarcoma tumors & paired normal bone | 36 human bone samples | Adversarial cancer negative control | **0/18 (`0.0%` FP)** across Stages 1, 2, 3, 5, and 6 — even with `LIN28A` adversarially masked |
| `GSE174712` | Amato & Yao (2021) mouse embryonic male/female genital tubercle (`E14.5–E18.5`) | 81,767 single cells | Stage 3 `calibrated-patterning`, Stage 5 `calibrated-maturation` | Epithelial `Shh` organizer (`2.86–4.44`); `#1` autosomal dimorphic gene `Esr1` separates `E18.5` holdout replicates (`M2`/`F2`) with zero karyotype leakage |
| `GSE175498` | Armfield & Cohn (2021) independent Cohn lab `E14.5` genital tubercle | 39,041 classified cells | Cross-lab Stage 3 & paracrine validation | Replicates polarized `epithelium:Shh` (`5.94`/`5.84`, ~48× polarity), `epithelium_shh_ptch1` & `mesenchyme_vegfa_kdr` (**5/9** paracrine axes `[mammal]`) |

## The Goodhart-gated program

| # | Stage | Control exit proxy | Orthogonal holdout audit (`R8`) | Rejected mimic |
|---|---|---|---|---|
| 1 | Permissive wound | Fibrosis suppressed (*EN1*/YAP/*TGFB1*) | Signaling wound epidermis (*KRT17*/*TP63*), *MRC1* macrophages, *TGFB3*>*TGFB1* | Chronic ulcer; macrophage ablation; P2 fibrotic scar |
| 2 | Blastema | Lineage-restricted progenitors (*PRRX1*/*MSX1*) | Cell-cycle-regressed identity, active proliferation window (`3.50–7.50`), pluripotency/TERT silenced, mesenchymal *EN1* low | Human osteosarcoma (`0/18` FP); teratoma; quiescent adult tissue |
| 3 | Patterning | Bulk morphogens (*SHH*/*WNT5A*/*HOXA13*) | Epithelial *SHH* polarity, mesenchymal *PTCH1*/*GLI1* reception, spot-level spatial geometry | Flat ectopic blob; wrong-organ digit tip (`SHH=0`) |
| 4 | Outgrowth | Juvenile size reached | Microvascular perfusion (*VEGFA*→*KDR*), innervation, low hypoxia delta | Edematous / ischemic unperfused mass |
| 5 | Maturation | Adult size reached | Cell-cycle-independent autosomal *AR*/*SRD5A2*/*MAFB* vs. *ESR1*/*PGR* execution, low inflammation | Unliganded AR (CAIS); bipotential E14.5; karyotype leakage |
| 6 | Termination | Proliferation at baseline (`cc < 3.50`) | *CDKN1A*/*BTG2*/*GADD45A* quiescence, low *CDKN2A*/SASP, *HOXA13*/*HOXD13* retained | Senescent SASP arrest; persistent proliferation; scar arrest |

A stage may not start until the previous stage's control proxies **and** orthogonal holdout audits pass. Safety invariants (`Proliferation`, `Pluripotency`, `GenomicInstability`, `Viability`) are checked on every simulated day.

## Documentation

- [docs/spec.md](docs/spec.md) — Requirements `R1`–`R9`, including `R8` (Goodhart-gated orthogonal verification) and `R9` (dual-axis evidence provenance).
- [docs/goodhart.md](docs/goodhart.md) — Anti-Goodhart architecture, control-proxy vs. holdout-audit splits, and the red-team mimic catalog.
- [docs/grn.md](docs/grn.md) — Cited molecular pathways, HGNC gene circuits, endogenous couplings, and reference key across Stages 1–6.
- [docs/stages.md](docs/stages.md) — Stage-by-stage entry gates, control proxies, orthogonal holdout audits, and rejected mimics.
- [docs/datasets.md](docs/datasets.md) — Curated public multi-omics dataset registry and bioinformatics validation protocol.
- [docs/cross-species.md](docs/cross-species.md) & [docs/open-problems.md](docs/open-problems.md) — Comparative regenerative gap ledger (`Axolotl → Acomys → Mus → Adult Human`) and ranked bottlenecks.
- **Empirical Calibration & Degas Reports:**
  - [docs/calibration-gse143888.md](docs/calibration-gse143888.md) · [docs/calibration-cross-geo.md](docs/calibration-cross-geo.md) · [docs/calibration-phase7.md](docs/calibration-phase7.md) · [docs/degas-phase7_5.md](docs/degas-phase7_5.md) · [docs/calibration-phase8.md](docs/calibration-phase8.md) · [docs/degas-phase8_5.md](docs/degas-phase8_5.md) · [docs/phase9-spec.md](docs/phase9-spec.md)
- [docs/roadmap.md](docs/roadmap.md), [CHANGELOG.md](CHANGELOG.md), & [CONTRIBUTING.md](CONTRIBUTING.md) — Architecture history, release notes, and v1.x contribution guide.

## Crate Layout

- [src/lib.rs](src/lib.rs) & [src/program.rs](src/program.rs) — 17-module tissue state, dual-axis `Evidence`/`Provenance`, coupled feedbacks, and the 6-stage reference program.
- [src/signature.rs](src/signature.rs), [src/regulon.rs](src/regulon.rs), & [src/chromatin.rs](src/chromatin.rs) — Transcriptional panels, signed TF→target regulon discordance engine, and ATAC/H3K27ac chromatin gates.
- [src/spatial.rs](src/spatial.rs) & [src/paracrine.rs](src/paracrine.rs) — Rotation/scale-invariant spatial transcriptomics geometry and 9 multi-compartment paracrine L–R axes (5/9 empirically `[mammal]`).
- [src/calibrated.rs](src/calibrated.rs) & [src/kinetics.rs](src/kinetics.rs) — Real-GEO calibrated stage auditors (Stages 1, 2, 3, 5 either-sex, and 6) and longitudinal kinetics fitter / simulator alignment verifier.
- [src/sweep.rs](src/sweep.rs) & [src/gaps.rs](src/gaps.rs) — Deterministic SplitMix64 LHS safety-envelope sweep (15 axes) and cross-species gap ledger.
- [src/orthologs.rs](src/orthologs.rs), [src/normalize.rs](src/normalize.rs), [src/matrix.rs](src/matrix.rs), & [src/mex.rs](src/mex.rs) — Mouse→Human ortholog registry, scale-invariant normalization, CSV/TSV parser, and zero-dependency streaming 10x Cell Ranger MEX compartment aggregator.
- [src/main.rs](src/main.rs) — Full CLI (`simulate`, `sweep`, `audit`, `calibrated-wound`, `calibrated-blastema`, `calibrated-patterning`, `calibrated-maturation`, `calibrated-termination`, `spatial`, `paracrine`, `gaps`, `kinetics`, `mex-pseudobulk`, `provenance`).
- `tests/` — **93** integration, bioinformatics, spatial, paracrine, envelope-sweep, gap-ledger, 6-dataset real-GEO, kinetics, CLI, and adversarial Goodhart tests.

## Open v1.x Frontiers for Contributors

1. **Real Spatial Transcriptomics (Visium / Slide-seq)** to calibrate `src/spatial.rs` from `[hypothesis]` to `[mammal]`.
2. **Real ATAC-seq / H3K27ac Chromatin Data** to calibrate `src/chromatin.rs` enhancer accessibility thresholds.
3. **Human Fetal Genital & Soft-Tissue Sarcoma Cohorts** to extend `[mammal]` organ gates toward `[human]` and stress-test against fibrosarcoma / keloid scar controls.

## Evidence tags (`R9`)

Every biological claim in `docs/` and every edge/audit in `src/` carries one of:

- `[human]` observed in humans
- `[mammal]` shown in a non-human mammal
- `[vertebrate]` shown in amphibians or fish
- `[hypothesis]` not demonstrated (all continuous adult-human kinetic scaling remains explicitly tagged `[hypothesis]`)

## License

[MIT](LICENSE).
