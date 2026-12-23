# Molecular Biology & Gene Regulatory Network (GRN) Architecture

This document maps each stage of the regeneration program to concrete molecular pathways, human HGNC gene
symbols, regulatory edges, and evidence-tagged literature citations. Where human adult kinetics or regulatory
competence are unknown, the gap is marked `[hypothesis]`.

---

## 1. Evidence & Reference Key

| Key | Citation | Primary Finding | Tag |
|-----|----------|-----------------|-----|
| `mascharak2021` | Mascharak et al., *Science* 372(6540):eaba2374 (2021), DOI `10.1126/science.aba2374` | Blocking mechanical YAP signaling prevents *En1* activation in fibroblasts and converts scarring mouse wounds into scarless skin regeneration. | `[mammal]` |
| `tomasso_acomys` | Tomasso et al., *Acomys* ear/skin scRNA-seq (`GSE224879`, `GSE224433`) | Spiny mouse wounds preserve fetal-like ECM balance (*Col3a1*/*Col5a1* over profibrotic collagen) and transient pro-regenerative macrophage states. | `[mammal]` |
| `johnston2016` | Johnston et al., *Cell Stem Cell* (2016), DOI `10.1016/j.stem.2016.06.002` | Dedifferentiated Schwann cell precursors secrete paracrine factors (*Pdgfa*, *Osm*) required for mammalian digit-tip blastema expansion. | `[mammal]` |
| `storer2020` | Storer et al., *Developmental Cell* (2020), `GSE135985` | Mouse P3 digit-tip fibroblasts acquire a distinct mesenchymal precursor-like blastema transcriptional state during adult regeneration. | `[mammal]` |
| `johnson2020` | Johnson, Masias & Lehoczky, *Developmental Cell* (2020), `GSE143888` | Single-cell atlas (days 0, 11, 12, 14, 17 post-amputation) showing cellular heterogeneity and lineage restriction in mammalian digit-tip blastemas. | `[mammal]` |
| `gerber2018` | Gerber, Tanaka, Treutlein et al., *Science* (2018), `GSE106269` | Mature *Prrx1*+ connective-tissue subtypes dedifferentiate and converge into a multipotent embryonic-limb-bud-like blastema state in axolotl. | `[vertebrate]` |
| `ocampo2016` | Ocampo et al., *Cell* 167(7):1719–1733 (2016), DOI `10.1016/j.cell.2016.11.052` | Short-term cyclic OSKM expression ameliorates epigenetic aging hallmarks without erasing somatic identity or inducing teratomas; continuous expression produces teratomas. | `[mammal]` |
| `rinn2006` | Rinn et al., *PLoS Genetics* (2006) | Adult human fibroblasts across 43 anatomical sites stably maintain a 337-gene positional memory dominated by *HOX* genes along body axes. | `[human]` |
| `cohn2011` | Cohn, *Developmental Dynamics* (2011), DOI `10.1002/dvdy.22631` | *Shh* from the endodermal urethral plate epithelium drives genital tubercle outgrowth and patterning with *Wnt5a* and *Hoxa13*/*Hoxd13*; *Fgf8* roles diverge from the limb AER. | `[mammal]` |
| `murugan2022` | Murugan, Levin et al., *Science Advances* (2022), DOI `10.1126/sciadv.abj2164` | 24-hour multi-drug bioreactor exposure initiates months of non-scarred hindlimb regrowth and re-innervation in adult *Xenopus*. | `[vertebrate]` |
| `suzuki2014` | Suzuki et al., *PNAS* 111(46):16407–16412 (2014), DOI `10.1073/pnas.1413273111` | *Mafb* is a direct androgen-receptor (*AR*) target driving sexually dimorphic mesenchymal masculinization of the genital tubercle. | `[mammal]` |

---

## 2. Stage-by-Stage Regulatory Circuits

### Stage 1 — Scar vs. Regenerative Wound Fate Switch
- **Fibrotic attractor (must be suppressed):**
  - Mechanical tension activates nuclear `YAP1`/`WWTR1`, turning on `EN1`+ scarring fibroblasts (`mascharak2021`, `[mammal]`).
  - `TGFB1` → `SMAD2`/`SMAD3` drives `ACTA2` (α-SMA myofibroblasts), `COL1A1`, `CCN2` (CTGF), and `SERPINE1`.
- **Pro-regenerative attractor (must be established):**
  - Modulated, transient immune shift toward reparative macrophages (`MRC1`, `ARG1`, `IL10`, `TGFB3`) with reduced chronic `TNF`/`IL1B`/`NOS2` (`tomasso_acomys`, `[mammal]`).
  - Remodeling ECM balance (`MMP9`, `MMP13`, `COL3A1` over dense `COL1A1` crosslinking) beneath a signaling wound epidermis (`KRT17`, `TP63`, `DLX5`, `WNT5A`) `[vertebrate]` `[mammal]`.
- **Coupling:** High fibrosis actively suppresses wound-epidermis signaling and blocks blastema mesenchymal convergence.
- **Anti-Goodhart exclusion:** Suppressing `COL1A1`/`ACTA2` without establishing viable signaling wound epidermis (`KRT17`/`DLX5`) and tissue viability yields a chronic non-healing ulcer, not a permissive wound.

### Stage 2 — Nerve-Supported, Lineage-Restricted Blastema
- **Nerve & Schwann-cell paracrine input:**
  - Regenerating axons and dedifferentiated Schwann cell precursors secrete mitogens (`PDGFA`, `OSM`, `NRG1` → `ERBB2`/`ERBB3`, `FGF2`) required for mesenchymal progenitor expansion (`johnston2016`, `[mammal]`).
- **Mesenchymal dedifferentiation & convergence:**
  - Adult connective-tissue fibroblasts converge toward a `PRRX1`+, `MSX1`+, `MSX2`+, `PDGFRA`+, `LEF1`+ (canonical Wnt) blastema precursor state (`gerber2018`, `[vertebrate]`; `storer2020`, `johnson2020`, `[mammal]`).
  - Chromatin remodeling opens developmental enhancers (reducing repressive H3K27me3) without erasing somatic lineage super-enhancers (`[hypothesis]` in adult human non-digit tissue).
- **Hard boundary against pluripotency / dysplasia:**
  - Cyclic/bounded reprogramming avoids teratoma formation (`ocampo2016`, `[mammal]`). Core pluripotency TFs (`POU5F1`, `NANOG`, `LIN28A`, `DNMT3B`) must remain repressed.
  - Lineage fidelity markers (compartment identity outside cell-cycle genes) must remain high, and oncogenic/EMT drivers (`MYC` hyperactivation, `SNAI1`, `TWIST1`) plus genomic instability must stay below ceiling.

### Stage 3 — Positional Memory & Spatial Patterning Loop
- **Positional memory substrate:**
  - Adult human fibroblasts retain site-specific 5' *HOX* identity (`HOXA13`, `HOXD13`, plus pelvic/caudal identity `TBX4`, `ISL1`) (`rinn2006`, `[human]`). Whether this chromatin memory is sufficient to self-pattern a mammalian blastema without external morphogen gradients is untested (`[hypothesis]`).
- **Genital tubercle organizer loop:**
  - Epithelial `SHH` activates mesenchymal `PTCH1`/`GLI1`/`GLI2`/`GLI3`, coordinating with `WNT5A`, `FGF10`/`FGFR2`, `BMP4`/`GREM1`, and `HOXA13`/`HOXD13` (`cohn2011`, `[mammal]`; *HOXA13* mutations cause Hand-Foot-Genital Syndrome, `[human]`).
  - Unlike the limb apical ectodermal ridge (AER), `FGF8` plays a divergent/non-equivalent role in the genital tubercle (`cohn2011`, `[mammal]`) — a key reason not to copy-paste limb-bud signaling assumptions blindly.
- **Anti-Goodhart spatial requirement:**
  - Bulk abundance of `SHH`/`WNT5A`/`HOXA13` (`MorphogenBulk`) is explicitly separated from spatial gradient organization (`PositionalPolarity`). Uniform ectopic induction increases bulk expression without generating polarity and must fail the Stage 3 holdout audit.

### Stage 4 — Neuro-Vascular Coupled Outgrowth
- **Angiogenic & neurotrophic coupling:**
  - Outgrowth requires capillary sprouting (`VEGFA`→`KDR`, `ANGPT1`→`TEK`, `DLL4`/`NOTCH1`) and coordinated axon guidance (`NGF`→`NTRK1`, `BDNF`, `GDNF`, `SEMA3A`/`NRP1`) so oxygen diffusion (~100–200 µm limit, `[human]`) and innervation keep pace with tissue expansion (`murugan2022`, `[vertebrate]`).
- **Coupling & failure mode:**
  - If `Size` outpaces `VascularPerfusion`, hypoxia (`LDHA`, `BNIP3`) reduces `Viability`, catching edematous or ischemic masses before Stage 5.

### Stage 5 — Hormonal Transcriptional Maturation
- **Androgen / sex-hormone transcriptional program:**
  - `AR` and local `SRD5A2` (5α-reductase type 2) drive `MAFB` in mesenchymal compartments (`suzuki2014`, `[mammal]`; human developmental androgen dependence `[human]`) alongside `IGF1`/`IGF1R`-mediated maturation and differentiation of progenitors into adult tissue phenotypes.
  - Replaying a localized hormonal growth window in adult regenerated tissue without systemic effects remains `[hypothesis]`.

### Stage 6 — Hippo/p53 Termination vs. Senescence Failure
- **Homeostatic termination:**
  - Hippo kinase cascade (`STK3`/`STK4` → `LATS1`/`LATS2`) phosphorylates and excludes `YAP1`/`WWTR1` from the nucleus; `TP53`/`CDKN1A`/`RB1` and Wnt antagonists (`DKK1`, `SFRP1`) return proliferation (`MKI67`) and `PRRX1`+ progenitor fraction to adult baseline (`[vertebrate]` size-sensing mechanism still open; oncogenic pathways `[human]`).
- **Anti-Goodhart exclusion:**
  - Stopping proliferation via `CDKN2A` (p16) + SASP (`IL6`, `CXCL8`, `MMP3`) or apoptosis/necrosis is rejected by `SenescenceSasp` and `Viability` holdout audits.

---

## 3. Coupled Computational Dynamics Model (`src/lib.rs`, `src/program.rs`)

The Rust simulator moves from uncoupled exponential relaxation to a **real-time (days), coupled compartmental
state model** with 14 biological state variables:

1. `Fibrosis` (*EN1*/YAP/*TGFB1*/*COL1A1*)
2. `WoundEpidermis` (*KRT17*/*TP63*/*DLX5* signaling epithelium)
3. `Viability` (normoxic living tissue integrity vs. ulcer/necrosis)
4. `Innervation` (axon + Schwann-cell paracrine *NRG1*/*PDGFA*/*OSM* support)
5. `Blastema` (lineage-restricted *PRRX1*/*MSX1*/*PDGFRA* progenitors)
6. `Pluripotency` (teratoma escape *POU5F1*/*NANOG*/*LIN28A*)
7. `LineageFidelity` (preservation of somatic compartment identity)
8. `MorphogenBulk` (mean *SHH*/*WNT5A*/*HOXA13* signaling abundance)
9. `PositionalPolarity` (spatial gradient fidelity, orthogonal to bulk mean)
10. `VascularPerfusion` (*VEGFA*/*KDR*/*ANGPT1* microvascular supply)
11. `Size` (organ growth fraction relative to genome-specified adult target)
12. `HormonalMaturation` (*AR*/*SRD5A2*/*MAFB*/*IGF1* adult differentiation program)
13. `Proliferation` (cell-cycle activity *MKI67*/*TOP2A*)
14. `SenescenceSasp` (*CDKN2A* + *IL6*/*CXCL8*/*MMP3* pathological arrest)
15. `GenomicInstability` (cumulative oncogenic / CNV / replication-stress burden)

### Key Endogenous Couplings (Active Every Day, Across All Stages)
- **Fibrotic repression:** High `Fibrosis` dampens `WoundEpidermis` and `Blastema` induction.
- **Ischemia/hypoxia coupling:** When `Size` significantly exceeds `VascularPerfusion`, `Viability` decays (catching unperfused masses).
- **Replication-stress & oncogenic drift:** Sustained high `Proliferation` slowly accumulates `GenomicInstability`, accelerated if `LineageFidelity` drops or `Pluripotency` rises.
- **SASP feedback:** High `SenescenceSasp` erodes `Viability` and promotes fibrotic relapse.
- **Parameter honesty:** Every endogenous coupling and stage intervention carries an `Evidence` level (`Human`, `Mammal`, `Vertebrate`, or `Hypothesis`) and citation key. All continuous rate constants remain explicitly tagged `[hypothesis]` until fitted to human longitudinal multi-omics data.
