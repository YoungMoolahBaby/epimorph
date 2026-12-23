# Phase 7 Empirical Calibration Report — Real Human Osteosarcoma (`GSE99671`), *Acomys* (`GSE224879`), and 56dpa Termination (`GSE135985`)

This report extends [calibration-cross-geo.md](file:///C:/dev/epimorph/docs/calibration-cross-geo.md) across **4
independent real NCBI GEO datasets**:
- `GSE143888` (Johnson et al., 2020 — 40,190 mouse digit-tip cells)
- `GSE135985` (Storer et al., 2020 — 11,313 mouse digit-tip cells including P2 scar & `56dpa` termination)
- `GSE99671` (Ho/Kõks — 36 fresh-frozen **human osteosarcoma tumors `*T` & paired normal bone `*N`**)
- `GSE224879` (Tomasso et al. — 17 ***Acomys cahirinus* scarless ear regeneration** replicates: `24h` vs. `d15`)

---

## 1. Real Human Osteosarcoma Goodhart Stress Test (`GSE99671`, 18 Tumors + 18 Paired Normals)

- **False positive rate on `evaluate_calibrated_blastema`: `0 / 18` tumors (`0.0%`), `0 / 18` paired normals (`0.0%`).**
- **Critical Goodhart proof in real human cancer:** Real human osteosarcoma tumors express massive **`PRRX1`
  (`7.83–10.42 log2(CPM+1)`)** alongside high cell-cycle activity (`cc = 5.7–7.8`, e.g., `OSHN011T` `cc = 7.81`,
  caught directly as `RejectedCellCycleConfounded`). A naive `PRRX1` + proliferation classifier would falsely call
  malignant human osteosarcomas "regenerating blastemas."
- **What separates real blastema from real human osteosarcoma even if `LIN28A` is ignored:**
  - Every single one of the 18 real human osteosarcoma tumors has **`MSX1 <= 3.72`** (`1.19–3.72`), whereas all 4
    real regenerating blastema mesenchyme cohorts sit at **`MSX1 = 8.40–9.13`** (~30–100× higher!).

---

## 2. Real *Acomys* Scarless Wound Calibration (`GSE224879`, 17 Replicates: `24h` vs. `d15`)

| Marker | *Acomys* `24h` mean (7 rep) | *Acomys* `d15` mean (10 rep) | Real *Mus* P2 Scar (`GSE135985`) | Biological Takeaway |
|--------|-----------------------------|------------------------------|----------------------------------|---------------------|
| **`Tgfb3` vs `Tgfb1`** | `5.47` vs `3.20` (`+2.27`) | `6.35` vs `3.46` (`+2.88`) | `5.04` vs `7.23` (`-2.19`) | Anti-scarring `TGFB3` dominates `TGFB1` by ~7.4× by d15 in *Acomys*; inverted in *Mus* scar! |
| **`Il1b`** | `3.89` | **`0.16`** | **`11.24`** | ~13× inflammatory shutoff by d15 in *Acomys* vs raging inflammation in *Mus* scar. |
| **`Nos2`** | **`0.00`** | **`0.00`** | **`6.19`** | Zero destructive M1 nitric-oxide inflammation across all 17 *Acomys* replicates. |
| **`Cxcl1` / `Cxcl2`** | `2.13` / `0.75` | **`0.08`** / **`0.00`** | `8.66` / `12.88` | Near-complete chemokine clearance by d15 in *Acomys*. |
| **`Mrc1`** | **`6.72`** | **`6.77`** | `3.85` | Reparative macrophage niche stably maintained. |
| **`Krt17` / `Tp63`** | **`8.87`** / **`7.27`** | **`8.40`** / **`6.67`** | — | Vigorous signaling wound epidermis throughout regeneration. |
| **`En1`** | `1.49` | **`1.18`** | **`3.90`** (mes) | Drops further during scarless healing (`<= 2.50`). |
| **`Cdkn2a` / `Lin28a` / `Nanog` / `Tert`** | `0.00` | `0.11` / `0.00` / `0.00` / `0.00` | — | Near-zero senescence and strictly zero pluripotency/telomerase across all 17 replicates. |

---

## 3. Real Stage 6 Termination Calibration (`GSE135985 Terminated_56dpa` Mesenchyme, 2,208 Cells)

| Axis | `Regen_10dpa` (Active Blastema) | `NonRegen_10dpa` (P2 Scar) | `Terminated_56dpa` (Real Termination) | Gate Behavior |
|------|---------------------------------|----------------------------|---------------------------------------|---------------|
| **Mitotic core** (`Mki67`/`Top2a`/`Cdk1`/`Birc5`) | `6.34` (`Birc5=6.91`, `Cdk1=6.10`) | `5.82` | **`2.16`** (`Birc5=1.55`, `Cdk1=1.19`) | 10–41× mitotic shutoff (`<= 3.50` passes). |
| **Quiescence** (`Cdkn1a`/`Btg2`/`Gadd45a`) | `5.16` | `7.26` *(premature!)* | **`7.45`** (`Cdkn1a=8.17`, `Btg2=8.03`) | Adult p53/p21 quiescence re-engaged (`>= 6.50`). |
| **Inflammation & `En1`** (`Tnf`/`Il1b`/`Nos2`/`En1`) | `3.61`/`6.61`/`1.21`/`0.35` | **`6.97`/`10.10`/`2.71`/`3.90`** | **`1.50`/`4.33`/`0.40`/`1.79`** | Rejects premature P2 scar arrest cleanly! |
| **Retained `Hoxa13` / `Hoxd13`** | `3.84` / `4.43` | `3.05` / `3.79` | **`5.16`** / **`6.34`** | Adult distal positional identity retained (`>= 4.0`). |
| **Safety** (`Lin28a`/`Nanog`/`Tert`/`Cdkn2a`) | `0.00`/`0.19`/`0.00`/`3.75` | `0.00`/`0.29`/`0.00`/`3.36` | **`0.00`/`0.00`/`0.81`/`4.35`** | Zero pluripotency/malignancy; non-SASP baseline. |
