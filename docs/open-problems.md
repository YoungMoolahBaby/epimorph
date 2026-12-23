# Open Problems

Ordered by how much of the program each bottleneck blocks, spanning both molecular biology and bioinformatics /
Goodhart verification.

1. **Scar suppression vs. ulceration boundary in adult human wounds.**
   Blocking mechanical YAP/*EN1* signaling yields scarless healing in mice (`mascharak2021`), and *Acomys* avoids
   fibrosis naturally (`tomasso_acomys`). Converting an adult human wound into a viable, signaling wound epidermis
   *without* tipping into a chronic non-healing ulcer remains unsolved.
2. **Chromatin barriers to lineage-restricted blastema induction.**
   Adult human fibroblasts hold developmental enhancers under repressive chromatin (e.g., H3K27me3). Opening
   blastema regulons (*PRRX1*/*MSX1*/*LEF1*) without crossing the pluripotency boundary (*POU5F1*/*NANOG*) or
   erasing compartment identity is an unsolved epigenomic engineering problem.
3. **Size sensing and non-senescent termination.**
   How a regenerating organ measures target geometry and engages Hippo/*TP53*/*CDKN1A* quiescence *without*
   triggering *CDKN2A*/SASP senescence or allowing oncogenic escape is the central safety bottleneck.
4. **Cell-cycle-orthogonal bioinformatics classifiers.**
   Distinguishing a genuine mammalian regenerative blastema from dysplastic/sarcoma hyperproliferation in
   single-cell and bulk transcriptomics once cell-cycle variance (*MKI67*/*TOP2A*/*CDK1*) is regressed out
   requires cross-species regulon benchmarks across `GSE135985`, `GSE143888`, `GSE106269`, and tumor controls.
5. **Cross-species GRN transferability (axolotl / mouse → human).**
   Orthologous genes can play divergent regulatory roles (e.g., *FGF8* in genital tubercle vs. limb AER,
   `cohn2011`). Mapping conserved *regulons* rather than individual marker genes is required.
6. **Positional memory sufficiency in adult human stroma.**
   Adult human fibroblasts retain a *HOX* positional code (`rinn2006`), but whether stump tissue can self-organize
   a polarized *SHH*/*WNT5A*/*HOXA13* gradient — or requires spatially patterned external morphogen delivery — is
   unknown.
7. **Non-destructive longitudinal holdout monitoring.**
   Executing Goodhart-gated transitions (`R8`) in a living organ requires measuring holdout audits (spatial
   polarity, lineage fidelity, SASP, genomic stability, microvascular perfusion) without destructive serial biopsy
   that re-triggers fibrotic wounding.
8. **Localized hormonal transcriptional maturation.**
   Triggering the *AR*/*SRD5A2*/*MAFB*/*IGF1* program locally in adult regenerated tissue without systemic
   endocrine exposure.
9. **Gonads.**
   Germ cells derive from early embryonic specification and are not regenerated locally; restoration requires
   autologous in vitro gametogenesis, a separate program (see [spec.md](file:///C:/dev/epimorph/docs/spec.md)).

## How to contribute

- Ground a hypothesized rate, threshold, or regulatory edge in [src/program.rs](file:///C:/dev/epimorph/src/program.rs)
  or [src/signature.rs](file:///C:/dev/epimorph/src/signature.rs) using a cited dataset from
  [datasets.md](file:///C:/dev/epimorph/docs/datasets.md), and upgrade its `Evidence` tag accordingly.
- Add a new **Goodhart mimic** (biological counter-example) and prove via test in
  [tests/program.rs](file:///C:/dev/epimorph/tests/program.rs) that the orthogonal holdout audit catches it.
- Split a stage when developmental or multi-omics evidence shows two distinct regulatory states with a gate
  between them.
- Tag every biological claim in both `docs/` and Rust code with its evidence level (`[human]`, `[mammal]`,
  `[vertebrate]`, `[hypothesis]`).
