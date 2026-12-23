# Goodhart Gating (`R8`)

> *When a measure becomes a target, it ceases to be a good measure.*

In regenerative biology and computational bioinformatics, Goodhart's Law is not an abstract statistical hazard —
it is a direct failure mode that turns a "passing" assay into necrosis, dysplasia, teratoma, or malignancy. If an
intervention or computational optimizer pushes a single biomarker or bulk score past a threshold, biology readily
finds degenerate states that satisfy the proxy while failing the underlying process.

`epimorph` enforces anti-Goodhart architecture from the start, in both its biological specification and its Rust
verification engine.

---

## 1. Six Failure Classes in Regenerative Bioinformatics

1. **Proxy collapse (degenerate marker satisfaction).**
   Driving *COL1A1* / *ACTA2* down satisfies a naive "low fibrosis" check, but can be achieved by tissue ischemia,
   chronic ulceration, or **complete immune/macrophage ablation** — which destroys the reparative myeloid niche
   required for blastema induction (`godwin2013`, `simkin2017`).
2. **Confounder hijack (cell-cycle dominance).**
   In bulk and single-cell transcriptomics, cell-cycle genes (*MKI67*, *TOP2A*, *CDK1*, *PCNA*, *BIRC5*) account
   for a large fraction of variance during blastema formation. A sarcoma or transformed fibroblast line can achieve
   a high naive correlation with an embryonic or blastema reference transcriptome simply by dividing rapidly.
3. **Spatial averaging (gradient collapse).**
   Mean bulk expression of *SHH*, *WNT5A*, and *HOXA13* can match developmental levels while spatial polarity is
   completely flat. Uniform ectopic overexpression produces an unpatterned mass rather than a structured organ.
4. **Pathological look-alike termination.**
   Low proliferation (*MKI67* near zero) plus cell-cycle arrest can represent either healthy adult homeostasis or
   widespread cellular senescence (with pro-inflammatory SASP: *CDKN2A*, *IL6*, *CXCL8*, *MMP3*) or necrosis.
5. **Selective reporting & panel-mean dilution (bioinformatics accounting traps).**
   - **Silent-zero omission:** Dropping exclusion genes (`POU5F1`, `NANOG`, `MYC`, `CDKN2A`) from an input file
     must never default them to `0.0` ("safe").
   - **Single-gene spike dilution:** A dangerous `NANOG` spike (`0.38`) averaged across 4 pluripotency genes
     (`0.095`) slips past a `0.10` mean ceiling unless single-gene maxima are gated too.
   - **Partial-pathway averaging:** Maxing out 4 of 6 blastema genes while leaving canonical Wnt (*LEF1*, *AXIN2*)
     at `0.00` slips past a mean gate unless gene breadth is enforced.
6. **Post-translational mRNA confusion & meta-Goodharting our own provenance.**
   - Measuring `YAP1`, `LATS1`/`LATS2`, `TP53`, or `CASP3` as raw RNA-seq markers mistakes post-translationally
     regulated proteins (phosphorylation, nuclear translocation, proteolytic cleavage) for transcriptional readouts.
   - Tagging a hypothesized kinetic rate (`0.22/day`) with the species tag of the underlying qualitative mechanism
     (`[mammal]`) inflates empirical coverage. Mechanism evidence and quantitative calibration must be tracked
     independently (`R9`).

---

## 2. Architectural Defenses Built Into `epimorph`

### A. Control Proxies vs. Orthogonal Holdout Audits
Every stage gate is split into two disjoint sets of conditions:

- **Control proxies (`exit_proxies`):** The primary signals directly driven by the stage's intervention.
- **Holdout audits (`holdout_audits`):** Mechanistically coupled, orthogonal biological readouts that are *not*
  directly optimized by the intervention — including positive functional coupling (signaling wound epidermis,
  reparative macrophage niche, spatial gradient polarity, microvascular perfusion) and negative exclusion
  signatures (no pluripotency escape, no lineage collapse, no SASP/senescence, no genomic instability).

When control proxies pass while any holdout audit fails past grace tolerance (tracked cumulatively so oscillating
mimics cannot reset the counter), the executor raises `Failure::Goodharted`. Global safety invariants are checked
from **day 0** onward so pathological initial states can never slip through.

### B. Strict Transcriptomic Panel Auditing (`src/signature.rs`)
Every RNA-seq panel uses **transcriptional readouts** (e.g., YAP/TEAD target *CCN2* rather than *YAP1* mRNA;
p53 targets *CDKN1A*/*BTG2* rather than *TP53* mRNA; HIF-1α/stress targets *LDHA*/*BNIP3*/*SLC2A1*/*DDIT3*/*BBC3*
rather than zymogen *CASP3* mRNA) and enforces:
1. **Strict gene coverage:** Missing required identity, confounder, or exclusion genes fail with
   `RejectedInsufficientCoverage`.
2. **Cell-cycle variance separation:** Naive score passing via *MKI67*/*TOP2A*/*CDK1*/*PCNA*/*BIRC5* while
   regressed identity fails triggers `RejectedCellCycleConfounded`.
3. **Two-part exclusion gates:** Both panel mean (`<= mean_ceiling`) **and** peak single gene
   (`<= max_gene_ceiling`) are enforced.
4. **Identity breadth gates:** Both panel mean (`>= min_mean`) **and** fraction of panel genes above floor
   (`>= min_breadth`) are enforced.
5. **Spatial polarity check:** Stage 3 patterning rejects high bulk morphogens without orthogonal spatial polarity.

### C. Dual-Axis Evidence Provenance (`R9`)
Every `Effect`, `Coupling`, `HoldoutAudit`, and `GenePanel` carries:
- `mechanism: Evidence` — empirical support for the qualitative biological edge or marker relationship.
- `quantification: Evidence` — empirical support for the exact numeric rate, threshold, or cutoff.

Both axes are printed on every run so hypothesized rates cannot hide behind empirical mechanism citations.

---

## 3. Red-Team Mimic Catalog (Tested Adversarially in `tests/program.rs`)

| Stage / Layer | Biological or Bioinformatics Mimic | Naive Proxy It Fools | Orthogonal Gate That Catches It |
|---------------|------------------------------------|----------------------|---------------------------------|
| Day 0 | **Necrotic or malignant initial stump** | Immediate stage exit | Day-0 global invariant check (`Failure::Aborted`) |
| 1. Permissive wound | **Chronic non-healing ulcer** | Low fibrosis (`<= 0.15`) | Signaling wound epidermis (`>= 0.65`) & viability (`>= 0.80`) |
| 1. Permissive wound | **Complete immune/macrophage ablation** | Low fibrosis & low chronic inflammation | Reparative macrophage niche (`ProRegenerativeImmune >= 0.60`) |
| 2. Blastema | **Teratoma / sub-abort pluripotency drift** | High blastema (`>= 0.60`) | Pluripotency audit (`<= 0.05`) & global abort (`<= 0.10`) |
| 2. Blastema | **Dysplastic / sarcoma-like lineage loss** | High blastema + proliferation | Lineage fidelity (`>= 0.75`) & genomic stability (`<= 0.15`) |
| 2. Blastema | **Mid-stage denervation** | Passed Stage 2 entry nerve check | Continuous nerve-dependence coupling causes blastema regression |
| 3. Patterning | **Uniform ectopic overexpression ("flat blob")** | High bulk morphogens (`>= 0.75`) | Spatial gradient polarity (`>= 0.85`) |
| 4. Outgrowth | **Edematous / ischemic unperfused mass** | Juvenile size (`>= 0.40`) | Vascular perfusion (`>= 0.75`) & hypoxia-coupled viability |
| 4. Outgrowth | **Acellular / zero-proliferation synthetic growth** | Stage 4 growth intervention | Multiplicative biological dependency on `Blastema` & `Proliferation` |
| 5. Maturation | **Fibrotic / non-functional hypertrophy** | Adult size (`>= 0.95`) | Sex-hormone program (`HormonalMaturation >= 0.80`) & vascular/neural audits |
| 6. Termination | **Senescent (SASP) or necrotic "false stop"** | Low proliferation (`<= 0.10`) | Low SASP (`<= 0.15`) & retained viability (`>= 0.85`) |
| Bioinformatics | **Cell-cycle-confounded sarcoma transcriptome** | High naive blastema mean | Cell-cycle-regressed identity check (`RejectedCellCycleConfounded`) |
| Bioinformatics | **Selective-reporting CSV (omitted safety genes)** | Default-zero exclusion mean | Coverage enforcement (`RejectedInsufficientCoverage`) |
| Bioinformatics | **Single-gene `NANOG` spike diluted by panel mean** | Pluripotency panel mean `<= 0.10` | Single-gene ceiling (`max_gene <= 0.20`) |
| Bioinformatics | **Zero-Wnt partial-panel blastema** | Blastema panel mean `>= 0.60` | Pathway breadth floor (`active_fraction >= 0.75`) |
