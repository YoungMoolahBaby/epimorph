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
- [docs/roadmap.md](file:///C:/dev/epimorph/docs/roadmap.md) — Phased build plan and specifications (Phases 0–5),
  each with an explicit Goodhart gate.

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

- [src/lib.rs](file:///C:/dev/epimorph/src/lib.rs) — 15-module tissue state, `Evidence`/`Provenance` types,
  coupled biological feedbacks (Hill repression, perfusion-deficit hypoxia, replication-stress instability, SASP
  feedback), and the Goodhart-gated executor (`Failure::Goodharted`, `Blocked`, `Stalled`, `Aborted`, `Incomplete`).
- [src/program.rs](file:///C:/dev/epimorph/src/program.rs) — The cited, evidence-typed six-stage reference program.
- [src/signature.rs](file:///C:/dev/epimorph/src/signature.rs) — Bioinformatics HGNC gene-panel auditor with
  CSV/TSV ingestion, cell-cycle confounder detection, exclusion panels, and spatial-gradient checks.
- [src/main.rs](file:///C:/dev/epimorph/src/main.rs) — Runs the reference program, prints the daily trace,
  evidence provenance breakdown, and a live Goodhart bioinformatics check.
- [tests/program.rs](file:///C:/dev/epimorph/tests/program.rs) — Integration and red-team Goodhart test suite
  verifying every biological mimic is rejected.

```bash
cargo run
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
