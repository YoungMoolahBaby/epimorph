# Phase 6 Technical Specification — Real Public GEO Empirical Calibration (`GSE143888`)

**Status:** Implemented & verified against real NCBI GEO `GSE143888` (`40,190` cells, `302.7M` UMIs; see [calibration-gse143888.md](file:///C:/dev/epimorph/docs/calibration-gse143888.md)).
**Target Dataset:** NCBI GEO `GSE143888` — Johnson, Masias & Lehoczky (*Developmental Cell*, 2020): adult *Mus
musculus* P3 digit-tip regeneration 10x Genomics scRNA-seq across 5 time points:
- `GSM4276219` (`UA_BRI232`) — Unamputated adult control
- `GSM4276220` (`11dpa_BRI230`) — 11 days post-amputation (early blastema)
- `GSM4276221` (`12dpa_BRI074`) — 12 days post-amputation (peak blastema)
- `GSM4276222` (`14dpa_BRI206`) — 14 days post-amputation (blastema / early patterning)
- `GSM4276223` (`17dpa_BRI231`) — 17 days post-amputation (differentiation / outgrowth)

---

## 1. Pre-Implementation Degassing (Real-Data Goodhart Traps)

| # | Trap | Why It Happens on Real 10x scRNA-seq | Defense |
|---|------|--------------------------------------|---------|
| 1 | **Whole-tissue cellular dilution** | A whole mouse digit tip contains keratinocytes, endothelial cells, erythrocytes, osteoblasts, and macrophages. Summing all cells dilutes mesenchymal blastema genes (`Prrx1`, `Msx1`, `Lef1`, `Axin2`) by 3–5× while inflating epithelial `Krt17` or fibroblast `Col1a1`! | Compute **both** whole-tissue pseudobulk AND **marker-stratified compartment pseudobulk** (`mesenchyme`, `epithelium`, `macrophage`, `endothelium`, `schwann_nerve`) directly from individual cell barcodes in `matrix.mtx`. |
| 2 | **Threshold overfitting ("moving the goalposts")** | Lowering thresholds blindly until real data passes can accidentally open the door to sarcoma, teratoma, or fibrotic mimics. | **Hard Goodhart Lock:** Every one of the 66 existing red-team mimic tests (`tests/program.rs`, `tests/phase1..5.rs`) MUST continue to pass without weakening any safety exclusion! Any empirical mismatch between `GSE143888` and our prior assumptions is logged honestly in `docs/calibration-gse143888.md` as a real biological finding. |
| 3 | **Data provenance & repo bloat** | Raw 10x `GSE143888_RAW.tar` is 266 MB and belongs outside git (`D:\epimorph-data\`). | Keep raw GEO downloads strictly on `D:\epimorph-data\`; commit only compact, reproducible, aggregated TSVs under `fixtures/geo/GSE143888/` with explicit GEO accession, GSM IDs, cell counts, and reproducible extraction command (`epimorph mex-pseudobulk`). |
| 4 | **Duplicate gene symbols in Cell Ranger `genes.tsv`** | Mouse 10x `genes.tsv` maps Ensembl IDs (`ENSMUSG...`) to MGI symbols; occasional symbols repeat across paralogs. | Sum counts deterministically across duplicate MGI symbols per cell/sample and preserve full genome-wide background (`~28,000` genes) for unbiased CPM. |

---

## 2. Deliverables

- `src/mex.rs`: Zero-dependency streaming 10x Cell Ranger MEX (`genes.tsv` + `matrix.mtx`) aggregator supporting:
  1. Whole-sample pseudobulk summing (all cells), and
  2. Marker-stratified compartment pseudobulk (`mesenchyme`, `epithelium`, `macrophage`, `endothelium`, `schwann_nerve`) directly from cell-level UMI counts (with per-compartment cell counts reported in the TSV header).
- CLI subcommand `epimorph mex-pseudobulk`:
  - `epimorph mex-pseudobulk --mode whole --out <out.tsv> <name:genes.tsv:matrix.mtx> ...`
  - `epimorph mex-pseudobulk --mode compartments --out <out.tsv> <genes.tsv:matrix.mtx>`
- `fixtures/geo/GSE143888/`: Real NCBI GEO `GSE143888` whole-tissue time-course and compartment-stratified pseudobulk TSVs (filtered to panel + top/background genes or full compact TSVs with >= 1,000 genes + exact `total_library_counts` metadata).
- `docs/calibration-gse143888.md`: Full empirical audit report comparing our pre-data `[hypothesis]` priors against real `GSE143888` CPM / `log2(CPM + 1)` measurements across `UA → 11dpa → 12dpa → 14dpa → 17dpa` and cell compartments.
- `tests/phase6.rs`: Automated regression tests verifying real `GSE143888` ingestion, longitudinal blastema induction (`11/12/14dpa` vs `UA`), and compartment paracrine axes.
