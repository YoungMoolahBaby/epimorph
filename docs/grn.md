# Molecular Biology & Gene Regulatory Network (GRN) Architecture

This document maps each stage of the regeneration program to concrete molecular pathways, human HGNC gene
symbols, regulatory edges, and evidence-tagged literature citations. Where human adult kinetics or regulatory
competence are unknown, the gap is marked `[hypothesis]`.

> **RNA-seq vs. post-translational caveat:** Several central regulators in regeneration — notably **YAP1**
> (nuclear translocation vs. cytoplasmic phosphorylation), **LATS1/2** (kinase activity), **TP53** (MDM2
> stabilization), and **CASP3** (proteolytic cleavage) — are regulated primarily post-translationally rather than
> by raw mRNA abundance. Transcriptomic panels in [src/signature.rs](file:///C:/dev/epimorph/src/signature.rs)
> therefore use their **transcriptional readouts** (e.g., *CCN2* for YAP/TEAD+TGF-β output, *CDKN1A*/*BTG2* for
> p53 quiescence, *LDHA*/*BNIP3*/*SLC2A1*/*DDIT3*/*BBC3* for hypoxia/apoptotic stress) rather than raw mRNA of
> post-translationally gated proteins.

---

## 1. Evidence & Reference Key

| Key | Citation | Primary Finding | Tag |
|-----|----------|-----------------|-----|
| `mascharak2021` | Mascharak et al., *Science* 372(6540):eaba2374 (2021), DOI `10.1126/science.aba2374` | Blocking mechanical YAP signaling prevents *En1* activation in fibroblasts and converts scarring mouse wounds into scarless skin regeneration. | `[mammal]` |
| `tomasso_acomys` | Tomasso et al., *Acomys* ear/skin scRNA-seq (`GSE224879`, `GSE224433`) | Spiny mouse wounds preserve fetal-like ECM balance (*Col3a1*/*Col5a1* over profibrotic collagen) and transient reparative macrophage states. | `[mammal]` |
| `godwin2013` | Godwin, Pinto & Rosenthal, *PNAS* (2013), DOI `10.1073/pnas.1300290110` | Systemic macrophage depletion blocks salamander limb blastema formation and redirects wounds to fibrotic scarring. | `[vertebrate]` |
| `simkin2017` | Simkin, Muneoka et al., *Development* 144(21):3907–3916 (2017), DOI `10.1242/dev.150086` | Macrophages are required to coordinate adult mouse digit-tip blastema formation and bone/tissue regeneration. | `[mammal]` |
| `johnston2016` | Johnston et al., *Cell Stem Cell* (2016), DOI `10.1016/j.stem.2016.06.002` | Dedifferentiated Schwann cell precursors secrete paracrine factors (*Pdgfa*, *Osm*) required for mammalian digit-tip blastema expansion. | `[mammal]` |
| `storer2020` | Storer et al., *Developmental Cell* (2020), `GSE135985` | Mouse P3 digit-tip fibroblasts acquire a distinct mesenchymal precursor-like blastema transcriptional state during adult regeneration. | `[mammal]` |
| `johnson2020` | Johnson, Masias & Lehoczky, *Developmental Cell* (2020), `GSE143888` | Single-cell atlas (days 0, 11, 12, 14, 17 post-amputation) showing cellular heterogeneity and lineage restriction in mammalian digit-tip blastemas. | `[mammal]` |
| `gerber2018` | Gerber, Tanaka, Treutlein et al., *Science* (2018), `GSE106269` | Mature *Prrx1*+ connective-tissue subtypes dedifferentiate and converge into a multipotent embryonic-limb-bud-like blastema state in axolotl. | `[vertebrate]` |
| `ocampo2016` | Ocampo et al., *Cell* 167(7):1719–1733 (2016), DOI `10.1016/j.cell.2016.11.052` | Short-term cyclic OSKM expression ameliorates epigenetic aging hallmarks without erasing somatic identity or inducing teratomas; continuous expression produces teratomas. | `[mammal]` |
| `rinn2006` | Rinn et al., *PLoS Genetics* (2006) | Adult human fibroblasts across 43 anatomical sites stably maintain a 337-gene positional memory dominated by *HOX* genes along body axes. | `[human]` |
| `cohn2011` | Cohn, *Developmental Dynamics* (2011), DOI `10.1002/dvdy.22631` | *Shh* from the endodermal urethral plate epithelium drives genital tubercle outgrowth and patterning with *Wnt5a* and *Hoxa13*/*Hoxd13*; *Fgf8* roles diverge from the limb AER. | `[mammal]` |
| `murugan2022` | Murugan, Levin et al., *Science Advances* (2022), DOI `10.1126/sciadv.abj2164` | 24-hour multi-drug bioreactor exposure initiates months of non-scarred hindlimb regrowth and re-innervation in adult *Xenopus*. | `[vertebrate]` |
| `suzuki2014` | Suzuki et al., *PNAS* 111(46):16407–16412 (2014), DOI `10.1073/pnas.1413273111` | *Mafb* is a direct androgen-receptor (*AR*) target driving sexually dimorphic mesenchymal masculinization of the genital tubercle. | `[mammal]` |
| `cunha2019` | Cunha & Baskin, *Differentiation* (2019), DOI `10.1016/j.diff.2019.08.005`; (2020), DOI `10.1016/j.diff.2020.10.001` | Spatial and temporal ontogeny of *AR*, *ESR1*, and *ESR2* in developing human fetal penis and clitoris (8–21 weeks gestation). | `[human]` |

---

## 2. Stage-by-Stage Regulatory Circuits

### Stage 1 — Scar vs. Regenerative Wound & Immune Polarization Switch
- **Fibrotic attractor (must be suppressed):**
  - Mechanical tension drives nuclear YAP/TAZ activity and activates `EN1`+ scarring fibroblasts (`mascharak2021`, `[mammal]`).
  - `TGFB1` → SMAD2/3 drives transcriptional myofibroblast/ECM outputs: `ACTA2`, `COL1A1`, `CCN2` (CTGF, direct YAP/TEAD+TGF-β target), `SERPINE1`, and `POSTN`.
- **Immune bifurcation (reparative niche required; ablation fails!):**
  - Chronic pro-inflammatory signaling (`TNF`, `IL1B`, `NOS2`, `CXCL1`) drives fibrotic scarring and tissue injury.
  - Conversely, **macrophage ablation blocks regeneration** (`godwin2013` `[vertebrate]`, `simkin2017` `[mammal]`). A controlled, transient reparative macrophage niche (`MRC1`, `ARG1`, `IL10`, `TGFB3`) is required alongside a viable signaling wound epidermis (`KRT17`, `TP63`, `DLX5`, `MMP9`) (`tomasso_acomys`, `[mammal]`).
- **Anti-Goodhart exclusions:** Low `COL1A1`/`ACTA2` without viable wound epidermis yields a chronic ulcer; low chronic inflammation achieved by total immune ablation fails the reparative macrophage holdout audit.

### Stage 2 — Nerve-Supported, Lineage-Restricted Blastema
- **Continuous nerve & macrophage support:**
  - Regenerating axons and dedifferentiated Schwann cell precursors secrete paracrine mitogens (`PDGFA`, `OSM`, `NRG1`→`ERBB2`/`ERBB3`, `FGF2`) continuously required to sustain blastema expansion (`johnston2016`, `[mammal]`). Denervation mid-stage causes blastema regression.
- **Mesenchymal dedifferentiation & convergence:**
  - Adult connective-tissue fibroblasts converge toward a `PRRX1`+, `MSX1`+, `MSX2`+, `PDGFRA`+, `LEF1`+/ `AXIN2`+ (canonical Wnt) blastema precursor state (`gerber2018` `[vertebrate]`; `storer2020`, `johnson2020` `[mammal]`).
  - Breadth across both mesenchymal identity (*PRRX1*/*MSX1*/*MSX2*/*PDGFRA*) and canonical Wnt targets (*LEF1*/*AXIN2*) is enforced in transcriptomic auditing.
- **Hard boundary against pluripotency / dysplasia:**
  - Cyclic/bounded reprogramming avoids teratoma formation (`ocampo2016`, `[mammal]`). Core pluripotency TFs (`POU5F1`, `NANOG`, `LIN28A`, `DNMT3B`) must stay below both panel-mean and single-gene ceilings.
  - Somatic lineage fidelity stays intact and oncogenic/EMT drivers (`MYC`, `SNAI1`, `TWIST1`, `CCND1`) stay suppressed.

### Stage 3 — Positional Memory & Spatial Patterning Loop
- **Positional memory substrate:**
  - Adult human fibroblasts stably retain site-specific 5' *HOX* identity (`HOXA13`, `HOXD13`, plus caudal `TBX4`, `ISL1`) (`rinn2006`, `[human]`). Sufficiency for adult self-patterning remains `[hypothesis]`.
- **Genital tubercle organizer loop:**
  - Epithelial `SHH` activates mesenchymal `PTCH1`/`GLI1`/`GLI2`/`GLI3`, coordinating with `WNT5A`, `FGF10`/`FGFR2`, `BMP4`/`GREM1`, and `HOXA13`/`HOXD13` (`cohn2011`, `[mammal]`; *HOXA13* mutations cause Hand-Foot-Genital Syndrome, `[human]`). `FGF8` diverges from the limb AER (`cohn2011`).
- **Anti-Goodhart spatial requirement:**
  - Bulk morphogen abundance (`MorphogenBulk`) is strictly separated from spatial gradient polarity (`PositionalPolarity`).

### Stage 4 — Neuro-Vascular Coupled Outgrowth
- **Biological growth dependency:**
  - Tissue expansion physically depends on active `Blastema` progenitors and `Proliferation` — outgrowth cannot proceed acellularly.
- **Angiogenic & neurotrophic coupling:**
  - Capillary sprouting (`VEGFA`→`KDR`, `ANGPT1`→`TEK`, `DLL4`/`NOTCH1`) and axon guidance (`NGF`→`NTRK1`, `BDNF`, `GDNF`, `SEMA3A`/`NRP1`) must keep pace with the ~100–200 µm O₂ diffusion limit (`[human]`; `murugan2022` `[vertebrate]`).
  - Unperfused volume gain triggers hypoxia (`LDHA`, `BNIP3`, `SLC2A1`, `DDIT3`, `BBC3`) and viability loss.

### Stage 5 — Sex-Hormone Transcriptional Maturation (Either Sex)
- **Dual-axis developmental maturation (`cunha2019` `[human]`):**
  - **Androgen-directed axis:** `AR`, local `SRD5A2` (5α-reductase type 2), direct target `MAFB` (`suzuki2014` `[mammal]`), and `IGF1`/`IGF1R`.
  - **Estrogen-directed axis:** `ESR1`, `ESR2`, `PGR`, and `IGF1`/`IGF1R` (`cunha2019` `[human]` developmental ontogeny).
  - Replaying either localized hormonal growth program in adult regenerated tissue without systemic effects remains `[hypothesis]`.

### Stage 6 — Homeostatic Termination vs. Senescence Failure
- **Homeostatic termination:**
  - Hippo kinase activation (LATS1/2 phosphorylation excluding YAP1/TAZ from the nucleus, protein-level) and p53/RB quiescence manifest transcriptionally as `CDKN1A` (p21), `BTG2`, `GADD45A`, and Wnt shutoff (`DKK1`, `SFRP1`), returning cell cycle (`MKI67`/`TOP2A`) and blastema (`PRRX1`/*MSX1*) to baseline.
- **Anti-Goodhart exclusion:**
  - Arrest via `CDKN2A` (p16) + SASP (`IL6`, `CXCL8`, `MMP3`) or hypoxia/apoptotic stress (`LDHA`, `BNIP3`, `SLC2A1`, `DDIT3`, `BBC3`) is rejected.

---

## 3. Coupled Computational Dynamics Model (`src/lib.rs`, `src/program.rs`)

The Rust simulator tracks **17 biological state modules** at daily resolution (`dt = 1.0` day):
1. `Fibrosis`, 2. `ChronicInflammation`, 3. `ProRegenerativeImmune`, 4. `WoundEpidermis`, 5. `Viability`,
6. `Innervation`, 7. `Blastema`, 8. `Pluripotency`, 9. `LineageFidelity`, 10. `MorphogenBulk`,
11. `PositionalPolarity`, 12. `VascularPerfusion`, 13. `Size`, 14. `HormonalMaturation`,
15. `Proliferation`, 16. `SenescenceSasp`, 17. `GenomicInstability`.

### Endogenous Couplings & Biological Dependencies (Every Day)
- **Chronic inflammation → fibrosis & viability loss** (`tomasso_acomys`).
- **Fibrotic Hill repression** on `WoundEpidermis` and `Blastema` (`mascharak2021`).
- **Continuous nerve-dependence decay:** If `Innervation` falls below support threshold while `Blastema > 0`, `Blastema` regresses (`johnston2016`).
- **Macrophage-niche support:** Stage 2 `Blastema` induction requires active `ProRegenerativeImmune` AND `Innervation` (`godwin2013`, `simkin2017`, `johnston2016`).
- **Cellular growth dependency:** Stage 4 `Size` expansion is gated on `Blastema` and `Proliferation`; Stage 5 adult `Size` maturation is gated on `HormonalMaturation`.
- **Perfusion-deficit hypoxia:** `Size > VascularPerfusion + margin` decays `Viability`.
- **Replication-stress instability:** Sustained `Proliferation` accumulates `GenomicInstability`, sharply penalized by low `LineageFidelity` or rising `Pluripotency`.
- **SASP feedback:** Elevated `SenescenceSasp` erodes `Viability` and drives secondary `Fibrosis`.
- **Dual-axis provenance (`R9`):** Every edge separates `mechanism: Evidence` from `quantification: Evidence`. All continuous numeric rates remain tagged `quantification: Hypothesis`.
