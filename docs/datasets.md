# Public Multi-Omics Datasets & Bioinformatics Roadmap

To replace hypothesized GRN parameters and gate thresholds with empirical biology, `epimorph` anchors each
stage to publicly deposited single-cell, spatial, and bulk genomics datasets.

---

## 1. Curated Public Dataset Registry

| Stage(s) | Biological System | Modality | Accession / Source | Primary Study | Bioinformatics Use in `epimorph` |
|----------|-------------------|----------|--------------------|---------------|----------------------------------|
| 1 | *Acomys cahirinus* vs. *Mus musculus* wound/ear regeneration | scRNA-seq | `GSE224879`, `GSE224433` | Tomasso et al. (`[mammal]`) | Differential fibroblast ECM modules (*Col3a1*/*Col5a1* vs. *Col1a1*/*Acta2*) and regenerative vs. fibrotic macrophage regulons. |
| 1 | Mouse dorsal wound YAP inhibition (*En1*-lineage) | scRNA-seq / bulk | Mascharak et al. (2021), DOI `10.1126/science.aba2374` (`[mammal]`) | Mascharak, Longaker et al. (*Science* 2021) | Quantify YAP-dependent vs. YAP-independent fibroblast transition trajectories and scarless wound-epidermis signatures. |
| 2 | Adult mouse P3 digit-tip blastema | scRNA-seq | `GSE135985` | Storer et al. (*Dev Cell* 2020) (`[mammal]`) | Define the mammalian mesenchymal precursor-like blastema gene signature (*Prrx1*, *Msx1*, *Pdgfra*) and separate it from cell-cycle genes. |
| 2, 4 | Adult mouse P3 digit-tip time course (days 0, 11, 12, 14, 17) | scRNA-seq | `GSE143888` | Johnson, Masias & Lehoczky (*Dev Cell* 2020) (`[mammal]`) | Measure lineage-restriction fidelity across time and verify nerve/Schwann-cell ligand–receptor pairs. |
| 2, 3 | Axolotl limb regeneration connective tissue (*Prrx1* lineage) | scRNA-seq + lineage tracing | `GSE106269` | Gerber, Tanaka, Treutlein et al. (*Science* 2018) (`[vertebrate]`) | Cross-species orthology mapping of mesenchymal convergence and embryonic-bud recapitulation vs. mammalian blastema gaps. |
| 3 | Adult human primary fibroblasts (43 anatomical sites) | Genome-wide expression | Rinn et al. (*PLoS Genetics* 2006) (`[human]`) | Rinn, Chang et al. | Establish the 337-gene human *HOX* positional memory reference (including caudal/pelvic *HOXA13*/*HOXD13* axes). |
| 3, 5 | Human fetal reproductive tract & external genitalia (1st–2nd trimester) | scRNA-seq / snRNA-seq / spatial | CELLxGENE Discover / NCBI GEO fetal urogenital atlases (`[human]`) | Human prenatal reproductive tract atlases | Reference target expression and spatial polarity of *SHH*, *HOXA13*, *WNT5A*, *AR*, and *MAFB* across epithelial and mesenchymal lineages. |
| 2, 6 | Mammalian partial reprogramming (cyclic OSKM) | Epigenomics / RNA-seq | Ocampo et al. (*Cell* 2016), DOI `10.1016/j.cell.2016.11.052` (`[mammal]`) | Ocampo, Belmonte et al. | Calibrate the boundary between epigenetic rejuvenation and pluripotency/teratoma escape (*POU5F1*/*NANOG*/*LIN28A*). |

---

## 2. Anti-Goodhart Bioinformatics Validation Protocol

Before any gene signature or threshold derived from the datasets above is promoted from `[hypothesis]` to
empirical status in `src/signature.rs` or `src/program.rs`, it must pass four bioinformatics checks:

1. **Cell-cycle variance decomposition:**
   Regress out or mask canonical cell-cycle modules (*MKI67*, *TOP2A*, *CDK1*, *PCNA*, *BIRC5*) when benchmarking
   Stage 2 blastema classifiers against negative-control tumor/sarcoma transcriptomes (e.g., TCGA sarcoma /
   transformed fibroblast panels). A valid blastema signature must retain separation after cell-cycle removal.
2. **Cross-species orthology & regulon transfer check:**
   Avoid naïve single-gene thresholding across species (axolotl → mouse → human). Compare **TF regulon activity**
   (e.g., pySCENIC / decoupleR target-gene enrichment) rather than raw expression of single markers, flagging
   divergent nodes (such as *FGF8* in genital tubercle vs. limb AER, `cohn2011`).
3. **Holdout gene-set separation:**
   Partition every stage's empirical marker set into a **control panel** (genes directly downstream of the
   intervention) and a **holdout audit panel** (downstream functional/structural genes not directly induced by
   the perturbation). Gate promotion requires concordance across both panels.
4. **Spatial & chromatin orthogonality:**
   For Stage 3 patterning, pair transcriptomics with spatial autocorrelation / proximal–distal gradient metrics
   (preventing bulk-mean Goodharting). For Stage 2 dedifferentiation, pair RNA-seq with ATAC-seq / H3K27me3
   accessibility at target developmental enhancers vs. somatic lineage super-enhancers.

---

## 3. Ingesting Expression Profiles in `epimorph`

The Rust crate's `epimorph::signature` module accepts normalized gene-expression maps (HGNC symbol → normalized
`0..=1` expression/activity score, e.g., from scaled pseudobulk scRNA-seq or regulon activity outputs) and
evaluates:
- Stage-specific **control module scores**,
- **Cell-cycle-orthogonal identity scores** (detecting cell-cycle-confounded mimics), and
- **Exclusion / safety counter-signatures** (pluripotency, oncogenic/EMT, fibrosis, SASP/senescence, hypoxia).

Future work can add direct CSV/TSV ingestion from AnnData/Seurat pseudobulk exports against these same gate definitions.
