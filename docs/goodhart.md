# Goodhart Gating (`R8`)

> *When a measure becomes a target, it ceases to be a good measure.*

In regenerative biology and computational bioinformatics, Goodhart's Law is not an abstract statistical hazard —
it is a direct failure mode that turns a "passing" assay into necrosis, dysplasia, teratoma, or malignancy. If an
intervention or computational optimizer pushes a single biomarker or bulk score past a threshold, biology readily
finds degenerate states that satisfy the proxy while failing the underlying process.

`epimorph` enforces anti-Goodhart architecture from the start, in both its biological specification and its Rust
verification engine.

---

## 1. Four Failure Classes in Regenerative Bioinformatics

1. **Proxy collapse (degenerate marker satisfaction).**
   Driving *COL1A1* / *ACTA2* down satisfies a naive "low fibrosis" check, but can be achieved by tissue ischemia,
   chronic ulceration, or immune ablation — destroying regenerative competence rather than enabling it.
2. **Confounder hijack (cell-cycle dominance).**
   In bulk and single-cell transcriptomics, cell-cycle genes (*MKI67*, *TOP2A*, *CDK1*, *PCNA*, *BIRC5*) account
   for a large fraction of variance during blastema formation. A sarcoma or transformed fibroblast line can achieve
   a high naive correlation with an embryonic or blastema reference transcriptome simply by dividing rapidly.
3. **Spatial averaging (gradient collapse).**
   Mean bulk expression of *SHH*, *WNT5A*, and *HOXA13* can match developmental levels while spatial polarity is
   completely flat. Uniform ectopic overexpression produces an unpatterned mass rather than a structured organ.
4. **Pathological look-alike termination.**
   Low proliferation (*MKI67* near zero) plus cell-cycle inhibitors (*CDKN1A*, *CDKN2A*) can represent either
   healthy adult homeostasis or widespread cellular senescence (with pro-inflammatory SASP: *IL6*, *CXCL8*, *MMP3*)
   or apoptosis/necrosis.

---

## 2. Architectural Defenses Built Into `epimorph`

### A. Control Proxies vs. Orthogonal Holdout Audits
Every stage gate is split into two disjoint sets of conditions:

- **Control proxies (`exit`):** The primary signals directly driven by the stage's intervention (e.g., suppressing
  *EN1*/YAP fibrosis in Stage 1; inducing *PRRX1*/*MSX1* progenitors in Stage 2).
- **Holdout audits (`holdout_audit`):** Mechanistically coupled, orthogonal biological readouts that are *not*
  directly optimized by the intervention — including positive functional coupling (e.g., signaling wound epidermis
  viability, spatial gradient polarity, vascular perfusion matching metabolic mass) and negative exclusion
  signatures (no pluripotency escape, no lineage collapse, no SASP/senescence, no genomic instability).

When a stage's **control proxies pass** while any **holdout audit fails**, the executor does not report a generic
stall — it raises `Failure::Goodharted`, explicitly naming the bypassed proxy, the failed orthogonal audit, and
the matched biological mimic.

### B. Cell-Cycle-Orthogonal Expression Scoring
When scoring transcriptomic profiles (e.g., pseudobulk scRNA-seq gene panels in `src/signature.rs`), `epimorph`
explicitly partitions genes into:
- **Target identity / regulon genes** (stage-specific TFs and morphogens),
- **Confounder panel** (cell-cycle genes *MKI67*, *TOP2A*, *CDK1*, *PCNA*, *BIRC5*), and
- **Counter-signature / exclusion panels** (pluripotency *POU5F1*/*NANOG*/*LIN28A*, oncogenic/EMT *MYC*/*SNAI1*/*TWIST1*,
  SASP/senescence *CDKN2A*/*IL6*/*CXCL8*, fibrosis *COL1A1*/*ACTA2*/*EN1*, hypoxia/necrosis *VEGFA*-uncoupled *LDHA*/*BNIP3*).

A profile is flagged as **Goodhart-confounded** if:
1. Its naive score passes only because cell-cycle genes are elevated while cell-cycle-regressed identity genes fail, OR
2. Its target module score passes while an exclusion counter-signature exceeds its ceiling.

### C. Type-Enforced Evidence Provenance (`R9`)
A subtle meta-Goodhart failure in computational biology is **optimizing against your own toy simulator** and
mistaking clean simulation curves for biological truth. Every pathway edge, parameter, and gene module in
`epimorph` carries an explicit `Evidence` tag (`Human`, `Mammal`, `Vertebrate`, or `Hypothesis`) and citation key.
The simulator reports its own evidence breakdown on every run so hypothesized kinetics remain visible.

---

## 3. Red-Team Mimic Catalog (Tested Adversarially)

Every stage gate must reject at least one concrete biological mimic in the automated test suite
([tests/program.rs](file:///C:/dev/epimorph/tests/program.rs)):

| Stage | Biological Mimic | Naive Proxy It Fools | Orthogonal Holdout Audit That Catches It |
|-------|------------------|----------------------|------------------------------------------|
| 1. Permissive wound | **Chronic non-healing ulcer / necrotic stump** | Low fibrosis (`Fibrosis <= 0.15`) | Signaling wound epidermis (`WoundEpidermis >= 0.65`) & tissue viability (`Viability >= 0.80`) |
| 2. Blastema | **Teratoma / full-pluripotency drift** | High progenitor plasticity (`Blastema >= 0.60`) | Pluripotency exclusion (`Pluripotency <= 0.05`) & lineage fidelity (`LineageFidelity >= 0.75`) |
| 2. Blastema | **Dysplastic / sarcoma-like hyperproliferation** | High *PRRX1*/*MSX1* + high proliferation | Lineage fidelity (`LineageFidelity >= 0.75`), genomic stability (`GenomicInstability <= 0.15`), & cell-cycle-regressed expression score |
| 3. Patterning | **Uniform ectopic overexpression ("flat blob")** | High bulk morphogen expression (`MorphogenBulk >= 0.70`) | Spatial gradient polarity (`PositionalPolarity >= 0.80`) |
| 4. Outgrowth | **Edematous / ischemic mass** | Increased tissue volume (`Size >= 0.40`) | Vascular perfusion matching size (`VascularPerfusion >= 0.75`) & tissue viability (`Viability >= 0.80`) |
| 5. Maturation | **Fibrotic / non-functional hypertrophy** | Adult volume reached (`Size >= 0.95`) | Hormonal transcriptional program (`HormonalMaturation >= 0.80`), low fibrosis, vascular + neural continuity |
| 6. Termination | **Senescent (SASP) or necrotic "false stop"** | Low proliferation (`Proliferation <= 0.10`) & low progenitors | Low senescence/SASP (`SenescenceSasp <= 0.15`), retained viability (`Viability >= 0.85`), retained functional size |
| Cross-stage (Bioinformatics) | **Cell-cycle-confounded tumor transcriptome** | High naive blastema panel mean (*MKI67*/*TOP2A*-driven) | Cell-cycle-regressed identity check + oncogenic/pluripotency exclusion panel |
