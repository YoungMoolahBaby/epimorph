# Cross-Species Regenerative Gap Ledger (Axolotl → *Acomys* → *Mus* → Adult Human)

This ledger tracks the exact biological distance between regenerating vertebrates/mammals and non-regenerating
adult humans across every stage of `epimorph`. It mirrors the machine-checked registry in
[src/gaps.rs](file:///C:/dev/epimorph/src/gaps.rs) (`epimorph gaps`).

## Clade Status Legend
- **NativeAdult:** Occurs spontaneously in adult non-digit organs.
- **DemonstratedIntervention:** Achieved in adult mammals/vertebrates via targeted molecular or bioreactor intervention.
- **EmbryonicOrPediatricOnly:** Present in human embryogenesis or pediatric distal fingertip regrowth, not adult non-digit organs.
- **AttenuatedOrPartial:** Restricted to specialized niches (e.g., mouse P3 distal digit tip, adult fibroblast *HOX* memory) or partial kinetics.
- **AbsentOrEpigeneticallyLocked:** Not demonstrated in adult non-digit organs; blocked by fibrosis, repressive chromatin, or missing control circuits.

---

## Comparative Matrix

| Stage | Capability | Axolotl / *Xenopus* | *Acomys* (Spiny Mouse) | *Mus* (Lab Mouse) | Adult Human | `epimorph` Verifiers | Primary Goodhart Risk | Falsifiable Next Milestone |
|-------|------------|---------------------|------------------------|-------------------|-------------|----------------------|-----------------------|----------------------------|
| 1 | **Scar suppression (*EN1*/YAP/*TGFB1*)** | NativeAdult | NativeAdult (`GSE224879`) | DemonstratedIntervention (`mascharak2021`) | AbsentOrEpigeneticallyLocked | `signature`, `regulon` | Chronic ulcer / necrotic low-fibrosis mimic | Convert adult human ex-vivo skin wound transcriptome to *Acomys*-like *COL3A1*/non-*EN1* state without viability loss. |
| 1 | **Signaling wound epidermis (*KRT17*/*DLX5*)** | NativeAdult | NativeAdult | AttenuatedOrPartial (P3 digit tip) | EmbryonicOrPediatricOnly (pediatric fingertip) | `signature`, `paracrine` | Passive re-epithelialization without mesenchymal signaling | Demonstrate sustained *WNT5A*→*ROR2* epithelial-to-mesenchymal paracrine signaling in adult human wound models. |
| 1 | **Reparative macrophage niche (*MRC1*/*ARG1*)** | NativeAdult (`godwin2013`) | NativeAdult (`tomasso_acomys`) | AttenuatedOrPartial (`simkin2017`) | AttenuatedOrPartial | `signature`, `paracrine` | Total immune/macrophage ablation mimicking low inflammation | Show selective M1→reparative macrophage shift (`TGFB3`→`TGFBR2`) preserving myeloid blastema competence. |
| 2 | **Nerve/Schwann paracrine support (*PDGFA*/*OSM*/*NRG1*)** | NativeAdult | AttenuatedOrPartial | AttenuatedOrPartial (`johnston2016`) | AbsentOrEpigeneticallyLocked | `paracrine`, `program` | Autocrine fibroblast ligand expression masking denervation | Quantify human Schwann-cell *PDGFA*/*OSM*/*NRG1* secretion vs. proximal stump axon density in ex-vivo co-culture. |
| 2 | **Lineage-restricted blastema (*PRRX1*/*MSX1*/*LEF1*)** | NativeAdult (`GSE106269`) | AttenuatedOrPartial | AttenuatedOrPartial (`GSE135985`, `GSE143888`) | AbsentOrEpigeneticallyLocked | `signature`, `regulon`, `sweep` | Cell-cycle-confounded sarcoma/dysplasia mimic | Train cell-cycle-regressed cross-species blastema classifier separating `GSE135985`/`GSE143888` from TCGA sarcoma controls (`AUROC > 0.95`). |
| 2 | **Chromatin enhancer opening without pluripotency** | NativeAdult | Unknown | DemonstratedIntervention (`ocampo2016`) | AbsentOrEpigeneticallyLocked | `chromatin`, `signature` | Poised *POU5F1*/*NANOG* enhancers opening pre-teratoma | Demonstrate ATAC/H3K27ac opening at *PRRX1*/*MSX1* enhancers in adult human fibroblasts with `PLURIPOTENCY_ENHANCERS <= 0.15`. |
| 3 | **Positional *HOX13* memory (*HOXA13*/*HOXD13*)** | NativeAdult | Unknown | NativeAdult | AttenuatedOrPartial (`rinn2006`) | `chromatin`, `signature` | Retained bulk *HOX* transcripts without self-patterning competence | Test whether adult human genital-region fibroblasts retain accessible `HOX13_LOCUS` and respond to *SHH*/*WNT5A* cues. |
| 3 | **Polarized *SHH*↔*FGF10*/*WNT5A* patterning** | NativeAdult | AbsentOrEpigeneticallyLocked | EmbryonicOrPediatricOnly (`cohn2011`) | EmbryonicOrPediatricOnly | `spatial`, `paracrine`, `regulon` | Uniform ectopic overexpression ("flat blob") | Reconstruct polarized *SHH*→*PTCH1*/*GLI1* distance-decay (`rho <= -0.55`) and *HOXA13* gradient (`Moran's I >= 0.45`) in human organoids. |
| 4 | **Neuro-vascular coupled outgrowth (*VEGFA*/*NGF*)** | DemonstratedIntervention (`murugan2022`) | AttenuatedOrPartial | AttenuatedOrPartial (P3 digit tip) | AbsentOrEpigeneticallyLocked | `paracrine`, `program` | Edematous / ischemic unperfused tissue mass | Match microvascular perfusion (`VEGFA`→`KDR`) and axon elongation (~1–3 mm/day) to expansion rate without `LDHA`/`BNIP3` hypoxia. |
| 5 | **Localized sex-hormone maturation (*AR*/*MAFB* or *ESR1*)** | AbsentOrEpigeneticallyLocked | Unknown | EmbryonicOrPediatricOnly (`suzuki2014`) | EmbryonicOrPediatricOnly (`cunha2019`) | `signature`, `regulon` | Non-functional fibrotic hypertrophy or unliganded *AR*/*ESR1* mRNA | Demonstrate local *AR*→*MAFB* or *ESR1*→*PGR* transcriptional execution in adult engineered tissue without systemic exposure. |
| 6 | **Non-senescent size sensing & Hippo/p53 termination** | NativeAdult | NativeAdult (ear/skin) | AttenuatedOrPartial (P3 digit tip) | AbsentOrEpigeneticallyLocked | `signature`, `regulon`, `chromatin` | Senescent (*CDKN2A*/SASP) or necrotic "false termination" | Identify the size-sensing brake driving *CDKN1A*/*BTG2*/*DKK1* quiescence + blastema enhancer re-closure with `SASP <= 0.15`. |
| 1–6 | **Non-destructive longitudinal holdout monitoring** | Unknown | Unknown | Unknown | AbsentOrEpigeneticallyLocked | `audit`, `spatial`, `chromatin` | Serial biopsy re-wounding triggering fibrotic relapse | Validate non-destructive cfRNA/cfDNA/imaging proxies correlated with tissue-level holdout audits across stages. |
