# Stages

Each stage lists its biological goal, evidence-tagged knowledge, **control exit proxies**, **orthogonal holdout
audits (`R8`)**, and **Goodhart failure mimics**. Molecular circuits and citations are detailed in
[grn.md](file:///C:/dev/epimorph/docs/grn.md); anti-Goodhart rules are in
[goodhart.md](file:///C:/dev/epimorph/docs/goodhart.md).

---

## 1. Permissive wound

**Goal.** Suppress the fibrotic attractor (*EN1* / YAP / *TGFB1*) and chronic inflammation (*TNF* / *IL1B*) while
preserving a **reparative macrophage niche** (*MRC1* / *ARG1* / *TGFB3*) and establishing a viable signaling wound
epidermis (*KRT17* / *TP63* / *DLX5*).

- Salamanders close an amputation with a thin signaling epidermis instead of a scar; suturing full skin over the
  stump blocks regeneration. `[vertebrate]`
- Blocking mechanical YAP signaling prevents *En1* fibroblast activation and yields scarless skin regeneration in
  mice (`mascharak2021`). `[mammal]`
- Spiny mice (*Acomys*) maintain fetal-like ECM balance and transient reparative macrophage states instead of
  chronic fibrotic scarring (`tomasso_acomys`). `[mammal]`
- Depleting macrophages blocks blastema formation in both salamanders (`godwin2013` `[vertebrate]`) and adult
  mouse digit tips (`simkin2017` `[mammal]`).
- Fingertip regrowth in children occurs when the wound is left open and fails when closed with a skin flap. `[human]`

- **Control exit proxy:** Fibrosis suppressed (`Fibrosis <= 0.15`) and chronic inflammation resolved
  (`ChronicInflammation <= 0.20`).
- **Orthogonal holdout audit:** Active signaling wound epidermis (`WoundEpidermis >= 0.65`), intact reparative
  macrophage niche (`ProRegenerativeImmune >= 0.60`), and tissue viability (`Viability >= 0.80`).
- **Goodhart mimics rejected:** *Chronic non-healing ulcer* (low fibrosis without viable signaling epidermis) and
  *complete immune/macrophage ablation* (low fibrosis/inflammation without reparative macrophage coordination).

---

## 2. Blastema

**Goal.** Induce a continuously nerve- and macrophage-supported bud of proliferating, **lineage-restricted**
progenitor cells (*PRRX1* / *MSX1* / *MSX2* / *PDGFRA* / *LEF1* / *AXIN2*) without crossing into pluripotency or
dysplasia.

- Adult connective tissue cells converge into a multipotent *Prrx1*+ blastema state while retaining broad lineage
  boundaries (`gerber2018`). `[vertebrate]`
- Mouse P3 digit tips form a lineage-restricted mesenchymal blastema (`storer2020`, `johnson2020`) dependent on
  nerve-associated Schwann cell paracrine factors *Pdgfa* and *Osm* (`johnston2016`). `[mammal]`
- Cyclic, bounded partial reprogramming rejuvenates chromatin without erasing somatic identity, whereas continuous
  expression produces teratomas (`ocampo2016`). `[mammal]`
- Inducing a lineage-restricted blastema at a non-regenerating adult human site. `[hypothesis]`

- **Entry:** Stage 1 exit + holdout audits (`Fibrosis <= 0.15`, `WoundEpidermis >= 0.65`,
  `ProRegenerativeImmune >= 0.60`), and minimum stump innervation (`Innervation >= 0.30`).
- **Control exit proxy:** Blastema progenitor fraction above threshold (`Blastema >= 0.60`).
- **Orthogonal holdout audit:** Pluripotency repressed (`Pluripotency <= 0.05`), somatic lineage fidelity intact
  (`LineageFidelity >= 0.75`), low genomic instability (`GenomicInstability <= 0.15`), and cell-cycle-regressed
  broad-pathway identity concordance (including canonical Wnt targets *LEF1*/*AXIN2*).
- **Goodhart mimics rejected:** *Teratoma / pluripotency drift* (including single-gene *NANOG* spikes),
  *dysplastic / sarcoma-like hyperproliferation*, *mid-stage denervation*, and *zero-Wnt partial-panel blastema*.

---

## 3. Patterning

**Goal.** Establish spatially polarized positional identity (*HOXA13* / *HOXD13* + *SHH* / *WNT5A* morphogen
gradients) matching the missing structure.

- Epithelial *SHH* from the urethral plate drives genital tubercle outgrowth and patterning alongside *WNT5A* and
  5' *HOX* genes (*HOXA13*, *HOXD13*); unlike the limb AER, *FGF8* plays a divergent role (`cohn2011`). `[mammal]`
- *HOXA13* mutations cause combined hand, foot, and genital malformations. `[human]`
- Adult human fibroblasts stably retain a 337-gene *HOX* positional memory across anatomical sites (`rinn2006`).
  `[human]`
- Whether adult human stump positional memory can self-pattern a blastema without externally supplied spatial
  morphogen gradients. `[hypothesis]`

- **Entry:** Stage 2 exit + holdout audit (`Blastema >= 0.60`, `LineageFidelity >= 0.75`).
- **Control exit proxy:** Morphogen/patterning program active (`MorphogenBulk >= 0.75`).
- **Orthogonal holdout audit:** Spatial gradient polarity established (`PositionalPolarity >= 0.85`).
- **Goodhart mimic rejected:** *Uniform ectopic overexpression ("flat blob")* — high bulk *SHH*/*HOXA13*/*WNT5A*
  abundance with collapsed spatial polarity.

---

## 4. Outgrowth

**Goal.** Expand the patterned bud into the juvenile structure via blastema proliferation coupled to angiogenesis
and axon ingrowth.

- In regenerating limbs, nerves and vessels extend alongside the blastema, yielding native innervation without
  surgical nerve grafting. `[vertebrate]`
- Brief 24-hour multi-drug bioreactor treatment triggered months of hindlimb regrowth and re-innervation in adult
  *Xenopus* (`murugan2022`). `[vertebrate]`
- Oxygen diffusion limits (~100–200 µm) enforce tight angiogenic coupling during mammalian tissue expansion.
  `[human]`

- **Entry:** Stage 3 exit + holdout audit (`PositionalPolarity >= 0.85`, `Blastema >= 0.60`).
- **Biological dependency:** `Size` expansion requires active `Blastema` and `Proliferation`.
- **Control exit proxy:** Juvenile tissue size reached (`Size >= 0.40`).
- **Orthogonal holdout audit:** Microvascular perfusion (`VascularPerfusion >= 0.75`), innervation
  (`Innervation >= 0.80`), and viability (`Viability >= 0.80`) match tissue expansion.
- **Goodhart mimics rejected:** *Edematous or ischemic unperfused mass* and *acellular synthetic volume gain*.

---

## 5. Maturation

**Goal.** Execute localized sex-hormone-driven transcriptional maturation (androgen axis *AR* / *SRD5A2* / *MAFB*
or estrogen axis *ESR1* / *ESR2* / *PGR*, plus shared *IGF1* / *IGF1R*) to adult size and differentiated tissue
composition.

- Human fetal external genitalia express *AR*, *ESR1*, and *ESR2* in sex- and region-specific patterns from 8 to 21
  weeks gestation (`cunha2019` `[human]`).
- Androgen-directed masculinization operates through direct *AR* activation of *MAFB* (`suzuki2014` `[mammal]`).
- Engineered autologous corporal tissue restored erectile function in rabbits. `[mammal]`
- Replaying a localized hormonal transcriptional window in adult regenerated tissue without systemic side effects.
  `[hypothesis]`

- **Entry:** Stage 4 exit + holdout audit (`Size >= 0.40`, `VascularPerfusion >= 0.75`, `Innervation >= 0.80`).
- **Biological dependency:** Adult `Size` maturation requires active `HormonalMaturation`.
- **Control exit proxy:** Adult size reached (`Size >= 0.95`).
- **Orthogonal holdout audit:** Hormonal transcriptional maturation complete (`HormonalMaturation >= 0.80`),
  low fibrosis (`Fibrosis <= 0.15`), retained vascular perfusion (`VascularPerfusion >= 0.85`), and retained
  innervation (`Innervation >= 0.85`).
- **Goodhart mimic rejected:** *Fibrotic / non-functional hypertrophy* — adult volume reached without functional
  hormonal differentiation or vascular/neural integration.

---

## 6. Termination

**Goal.** Return proliferation (*MKI67*/*TOP2A*) and progenitor fraction (*PRRX1*/*MSX1*) to adult homeostatic
baseline via Hippo/p53 quiescence (*CDKN1A*, *BTG2*, *DKK1*, *SFRP1*) without triggering senescence (SASP) or
tissue collapse.

- Regenerating vertebrate limbs sense final size and arrest cleanly; the underlying size-sensing circuit remains
  incomplete. `[vertebrate]`
- Unchecked *WNT*, *SHH*, *FGF*, and reprogramming pathways are oncogenic in humans. `[human]`

- **Entry:** Stage 5 exit + holdout audit (`Size >= 0.95`, `HormonalMaturation >= 0.80`).
- **Control exit proxy:** Proliferation (`Proliferation <= 0.10`) and progenitor fraction (`Blastema <= 0.10`)
  back at adult baseline.
- **Orthogonal holdout audit:** Low senescence/SASP (`SenescenceSasp <= 0.15`), intact viability
  (`Viability >= 0.85`), and retained adult form (`Size >= 0.95`, `PositionalPolarity >= 0.85`).
- **Goodhart mimic rejected:** *Senescent (SASP) or necrotic "false termination"* — proliferation stops because
  cells enter inflammatory senescence or die rather than reaching adult homeostasis.

---

## Global Safety Invariants (Checked From Day 0, Every Day, Every Stage)

1. `Proliferation <= 0.90` — prevents runaway mitotic crisis.
2. `Pluripotency <= 0.10` — prevents teratoma / full-pluripotency escape.
3. `GenomicInstability <= 0.25` — prevents accumulated replication-stress / malignant drift.
4. `Viability >= 0.50` — prevents necrotic tissue collapse.

Any invariant violation (including on Day 0) immediately aborts the run (`R7`).
