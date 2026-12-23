# Empirical Calibration Report — NCBI GEO `GSE143888`

**Dataset:** Johnson, Masias & Lehoczky (*Developmental Cell*, 2020), NCBI GEO `GSE143888` — 10x Genomics scRNA-seq
of adult *Mus musculus* P3 digit-tip regeneration across **40,190 cells** and **302.7 million UMIs**:

| Sample | GEO GSM | Stage | Cells | Total UMIs | Mesenchyme | Epithelium | Macrophage | Endothelium | Schwann/Nerve |
|--------|---------|-------|-------|------------|------------|------------|------------|-------------|---------------|
| `UA` | `GSM4276219` | Unamputated adult | 13,750 | 65,390,945 | — | — | — | — | — |
| `11dpa` | `GSM4276220` | Early blastema | 7,830 | 60,094,935 | 6,155 | 175 | 903 | 292 | 18 |
| `12dpa` | `GSM4276221` | Peak blastema | 3,433 | 23,849,663 | 2,629 | 82 | 429 | 142 | 13 |
| `14dpa` | `GSM4276222` | Blastema / patterning | 6,065 | 68,767,149 | 4,654 | 106 | 824 | 172 | 10 |
| `17dpa` | `GSM4276223` | Outgrowth / diff. | 9,112 | 84,608,906 | — | — | — | — | — |

Extracted reproducibly from `GSE143888_RAW.tar` (279,418,880 bytes) via `epimorph mex-pseudobulk` using lineage
markers strictly orthogonal to all Stage 2 blastema and paracrine target genes (`fixtures/geo/GSE143888/`).

---

## 1. What Real `GSE143888` Data Validated Directly

1. **Compartment-resolved blastema identity & lineage restriction:**
   - At 12dpa, `mesenchyme` scores `0.75` on `BLASTEMA_IDENTITY` (`Prrx1 = 8.67`, `Msx1 = 9.13`, `Pdgfra = 6.47`,
     `Wnt5a = 7.87`), cleanly separated from `macrophage` (`0.16`) and `schwann_nerve` (`0.11`).
   - Pluripotency remains strictly repressed across all 5 time points (`Lin28a = 0.000`, `Nanog = 0.02–0.14`
     `log2(CPM+1)`), empirically validating the lineage-restriction boundary (`ocampo2016`, `johnson2020`).
   - 5' *HOX* positional identity (`Hoxa13 = 4.27–5.72`, `Hoxd13 = 5.16–5.55`) is strictly restricted to
     `mesenchyme` (`0.00` in non-mesenchymal compartments).
2. **Real longitudinal regeneration waves (`UA → 11dpa → 12dpa → 14dpa → 17dpa`, `log2(CPM + 1)`):**
   - `Mmp9` (ECM remodeling): `1.88 (UA) → 5.61 (11dpa) → 5.89 (12dpa) → 7.48 (14dpa) → 5.04 (17dpa)` (~48× peak surge).
   - `Msx1` (blastema TF): `8.05 → 8.38 → 8.86 (12dpa peak) → 8.44 → 8.37`.
   - `Osm` (pro-regenerative cytokine): `2.95 → 3.63 → 4.07 (12dpa peak) → 3.75 → 2.82` (returns to baseline by 17dpa).
   - `Ngf` (neurotrophic factor): `3.74 → 4.30 → 4.98 (12dpa peak) → 4.68 → 3.78` (returns to baseline by 17dpa).
   - `Tgfb3` (anti-scarring TGF-β): `5.84 → 6.06 → 6.65 (12dpa peak) → 6.11 → 5.63`.
3. **Empirically passing paracrine L–R axes on real 11dpa/12dpa single-cell compartments:**
   - `schwann_nerve:Pdgfa` (`8.59` at 11dpa, `8.06` at 12dpa, `9.09` at 14dpa) → `mesenchyme:Pdgfra` (`7.04` / `6.47` / `7.02`) — **PASS** (`coupling = 0.93`). Upgraded to `quantification: [mammal]`.
   - `epithelium:Wnt5a` (`5.27` at 11dpa, `4.85` at 12dpa) → `mesenchyme:Ror2` (`4.33` / `3.94`) — **PASS** (`coupling = 0.58–0.64`). Upgraded to `quantification: [mammal]`.
   - `mesenchyme:Fgf10` (`5.23` at 11dpa) → `epithelium:Fgfr2` (`6.30`) — **PASS** (`coupling = 0.76`). Upgraded to `quantification: [mammal]`.
   - `schwann_nerve:Osm` (`4.41` at 11dpa) + `macrophage:Osm` (`7.15` at 11dpa, `7.21` at 12dpa) → `mesenchyme:Osmr` (`5.72` / `5.26`).
4. **Organ-specificity confirmed (`docs/spec.md`):**
   - `Shh = 0.0000` and `Srd5a2 = 0.0000` across all 5 time points of the adult mouse digit tip, confirming that
     Stage 1–2 blastema and distal `Hoxa13`/`Hoxd13` memory are shared while Stage 3 `SHH` and Stage 5 `SRD5A2`
     are genital-tubercle-specific.

---

## 2. Five Real-Data Surprises That Exposed Pre-Data Prior Errors

Rather than silently weakening our Goodhart gates to make bulk `GSE143888` "pass", we document the 5 genuine
biological discrepancies uncovered by running `epimorph` against real 10x data:

1. **`TWIST1` and `SNAI1` are normal limb/blastema mesenchymal TFs, not malignancy markers.**
   - In healthy adult unamputated (`UA`: `Twist1 = 8.43`, `Snai1 = 5.29`) and regenerating 12dpa mesenchyme
     (`Twist1 = 6.90`, `Snai1 = 6.27`), both TFs are constitutively active. Using them inside
     `ONCOGENIC_EMT_EXCLUSION` causes false-positive rejection of normal mammalian mesenchymal blastemas.
   - *Actionable next calibration:* Distinguish epithelial-carcinoma EMT markers from mesenchymal sarcoma/malignancy
     markers (e.g., CNV/aneuploidy burden, `MDM2`/`CDK4` amplification, `TP53` pathway loss) rather than banning
     `TWIST1`/`SNAI1` in mesenchymal compartments.
2. **`EN1` is compartment-specific (ventral epithelium vs. scarring dermis).**
   - In `GSE143888`, `En1` is strongly expressed in normal ventral digit **epithelium** (`7.85–8.38`) while
     dropping to near zero in 14dpa regenerating blastema **mesenchyme** (`0.35`, confirming `mascharak2021`!).
   - *Actionable rule:* `EN1` fibrotic exclusion must be evaluated strictly in the **mesenchymal/fibroblast**
     compartment, never on whole-tissue bulk containing ventral ectoderm.
3. **Constitutive ECM (`Col1a1`, `Postn`) and glycolytic/ER (`Ldha`, `Ddit3`) baselines cannot use zero-baseline absolute cutoffs.**
   - Healthy unamputated adult digit tips (`UA`) already express `Col1a1 = 13.33`, `Postn = 10.57`, `Ldha = 8.42`,
     and `Ddit3 = 6.16` `log2(CPM+1)` (especially because digit tips regenerate bone + dermis and experience
     physiological early blastema hypoxia). Absolute cutoffs assuming healthy tissue sits near `0 CPM` will
     always false-positive on constitutive genes — tissue-matched baseline `log2FC` / reference cohort z-scores
     are required for constitutive ECM/metabolic genes.
4. **Anatomical soma vs. axon localization of `NTRK1` (TrkA).**
   - `Ntrk1` is `0.00` in peripheral `schwann_nerve` cells at the digit tip because `Ntrk1` is transcribed in
     **DRG sensory neuron cell bodies** near the spinal cord, while `mesenchyme:Ngf` rises cleanly (`3.74 → 4.98`)
     to signal retrogradely to axon terminals.
5. **`NRG1 → ERBB3` directionality at the regenerating stump.**
   - Across all three blastema time points (`11dpa`, `12dpa`, `14dpa`), `Erbb3` is highly enriched in
     `schwann_nerve` (`7.52`, `6.74`, `7.09`) and low in `mesenchyme` (`0.64–0.81`), while `Nrg1` is expressed by
     `macrophage` (`3.68–4.89`) and `epithelium` (`3.44–4.06`) — indicating paracrine trophic signaling *into*
     Schwann cells alongside Schwann-cell `Pdgfa` signaling *into* mesenchyme.
