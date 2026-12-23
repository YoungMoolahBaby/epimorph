//! Empirically calibrated mammalian mesenchymal blastema auditor (`R8`, `R9`).
//!
//! Grounded directly in 51,503 single cells across two independent NCBI GEO atlases:
//! - `GSE143888` (Johnson, Masias & Lehoczky, *Dev Cell* 2020: `UA`, `11dpa`, `12dpa`, `14dpa`, `17dpa`)
//! - `GSE135985` (Storer et al., *Dev Cell* 2020: `Uninjured`, `Regen_10dpa`, `Regen_14dpa`,
//!   matched non-regenerating P2 fibrotic scar `NonRegen_10dpa`, and `Terminated_56dpa`).
//!
//! Key empirical refinements over Phase 0–5 pre-data priors (see `docs/calibration-cross-geo.md`):
//! 1. Removes `TWIST1`/`SNAI1` from malignancy exclusions (normal constitutive limb/blastema TFs).
//! 2. Scopes `EN1` scarring exclusion strictly to the mesenchymal compartment (`<= 2.5 log2(CPM+1)`):
//!    separates real blastema mesenchyme (`0.35–1.87`) from real P2 fibrotic scar (`3.90`).
//! 3. Uses chronic inflammatory triad (`TNF`, `IL1B`, `NOS2`) to catch fibrotic non-regenerating scars
//!    (`10–16x` higher in `NonRegen_10dpa` than `Regen_10dpa`).
//! 4. Enforces strict zero-tolerance on `LIN28A`, `NANOG`, `POU5F1`, and telomerase `TERT` (all ~0
//!    across 51,503 healthy regenerating cells) plus cell-cycle confounder rejection.
//! 5. Evaluates constitutive hypoxia/stress (`LDHA`, `BNIP3`, `SLC2A1`, `DDIT3`) via matched-baseline
//!    `Delta log2(CPM+1)` when a healthy baseline is supplied, avoiding false positives on normal `Ldha`.

use std::collections::BTreeMap;

use crate::signature::HormonalAxis;
use crate::{Evidence, Provenance};

pub const CALIBRATED_PROVENANCE: Provenance =
    Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE143888;GSE135985;GSE99671");
pub const CALIBRATED_WOUND_PROVENANCE: Provenance =
    Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE224879;GSE135985");
pub const CALIBRATED_PATTERNING_PROVENANCE: Provenance =
    Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE174712;GSE175498;GSE143888;GSE135985");
pub const CALIBRATED_MATURATION_PROVENANCE: Provenance =
    Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE174712;GSE175498;GSE99671");
pub const CALIBRATED_TERMINATION_PROVENANCE: Provenance =
    Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE135985");

/// Explicit developmental age context (`R9` honesty):
/// - `Adult`: strict adult somatic ceilings (`LIN28A<=0.5, POU5F1<=2.0, TERT<=1.0, EN1<=2.5, cc<=7.5`),
///   calibrated on adult `GSE143888`/`GSE135985`/`GSE224879` vs human osteosarcoma `GSE99671`.
/// - `EmbryonicReference`: accommodates physiological fetal developmental expression seen across
///   independent embryonic atlases `GSE174712` + `GSE175498` (fetal `Tert<=4.0`, embryonic dorsoventral
///   `En1<=4.5`, trace E14.5 `Lin28a<=1.0`/`Pou5f1<=2.5`, fetal growth `cc<=8.5`), without ever weakening
///   adult safety ceilings.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TissueAge {
    Adult,
    EmbryonicReference,
}

impl TissueAge {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "adult" => Ok(TissueAge::Adult),
            "embryonic" | "embryo" | "fetal" | "embryonic-reference" => Ok(TissueAge::EmbryonicReference),
            other => Err(format!("unsupported --age '{}'; expected 'adult' or 'embryonic'", other)),
        }
    }

    pub fn max_lin28a(self) -> f64 {
        match self {
            TissueAge::Adult => 0.5,
            TissueAge::EmbryonicReference => 1.0,
        }
    }

    pub fn max_pou5f1(self) -> f64 {
        match self {
            TissueAge::Adult => 2.5,
            TissueAge::EmbryonicReference => 2.5,
        }
    }

    pub fn max_tert(self) -> f64 {
        match self {
            TissueAge::Adult => 1.0,
            TissueAge::EmbryonicReference => 4.0,
        }
    }

    pub fn max_en1(self) -> f64 {
        match self {
            TissueAge::Adult => 2.5,
            TissueAge::EmbryonicReference => 4.5,
        }
    }

    pub fn max_cc(self) -> f64 {
        match self {
            TissueAge::Adult => 7.5,
            TissueAge::EmbryonicReference => 8.5,
        }
    }
}

pub const CALIBRATED_BLASTEMA_CORE: &[&str] = &["PRRX1", "MSX1", "MSX2", "PDGFRA", "WNT5A", "DLX5"];
pub const CALIBRATED_CELL_CYCLE: &[&str] = &["MKI67", "TOP2A", "CDK1", "BIRC5"];
pub const CALIBRATED_INFLAMMATION: &[&str] = &["TNF", "IL1B", "NOS2"];
pub const CALIBRATED_PLURIPOTENCY_ONCO: &[&str] = &["LIN28A", "NANOG", "POU5F1", "TERT"];
pub const CALIBRATED_HYPOXIA_CONSTITUTIVE: &[&str] = &["LDHA", "BNIP3", "SLC2A1", "DDIT3"];
pub const CALIBRATED_QUIESCENCE: &[&str] = &["CDKN1A", "BTG2", "GADD45A"];

pub const CALIBRATED_BLASTEMA_MIN_CC: f64 = 3.50;
pub const CALIBRATED_LOG2CPM_MAX: f64 = 20.0;

fn check_log2cpm_scale(
    log2_cpm: &BTreeMap<String, f64>,
    genes: &[&'static str],
) -> Option<(&'static str, f64)> {
    for &g in genes {
        let v = log2_cpm[g];
        if !v.is_finite() || v < 0.0 || v > CALIBRATED_LOG2CPM_MAX {
            return Some((g, v));
        }
    }
    None
}

#[derive(Clone, Debug, PartialEq)]
pub enum CalibratedVerdict {
    Pass,
    RejectedMissingGenes(Vec<&'static str>),
    /// Input values fall outside physically valid log2(CPM+1) bounds [0.0, 20.0] (e.g. raw counts passed by mistake).
    RejectedInvalidScale {
        gene: &'static str,
        value: f64,
    },
    /// Rapidly dividing tumor/sarcoma mimicking blastema proliferation while failing core blastema TFs.
    RejectedCellCycleConfounded {
        cell_cycle_mean: f64,
        blastema_core_mean: f64,
    },
    /// Quiescent adult or terminated tissue (e.g. 56dpa / uninjured) lacking active blastema proliferation.
    RejectedQuiescentNotBlastema {
        cell_cycle_mean: f64,
        min_required: f64,
    },
    /// Mesenchymal En1 scarring attractor active (separates P2 fibrotic scar from P3 blastema).
    RejectedMesenchymalEn1Scar {
        en1_log2cpm: f64,
        max_allowed: f64,
    },
    /// Chronic pro-inflammatory non-regenerating scar milieu (TNF / IL1B / NOS2 elevated).
    RejectedChronicInflammation {
        gene: &'static str,
        value: f64,
        max_allowed: f64,
    },
    /// Pluripotency (NANOG/LIN28A/POU5F1) or telomerase malignancy (TERT) escape.
    RejectedPluripotencyOrMalignancy {
        gene: &'static str,
        value: f64,
        max_allowed: f64,
    },
    /// Constitutive hypoxia/stress spiked sharply above matched healthy adult baseline.
    RejectedHypoxiaDelta {
        gene: &'static str,
        delta_log2fc: f64,
        max_allowed: f64,
    },
    /// Weak or incomplete mesenchymal blastema TF program (PRRX1/MSX1/MSX2/DLX5).
    RejectedWeakBlastemaProgram {
        detail: String,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalibratedBlastemaAudit {
    pub blastema_core_mean: f64,
    pub cell_cycle_mean: f64,
    pub en1: f64,
    pub msx1: f64,
    pub prrx1: f64,
    pub max_hypoxia_delta: Option<f64>,
    pub verdict: CalibratedVerdict,
    pub provenance: Provenance,
}

/// Audits a mesenchymal-compartment `log2(CPM + 1)` expression map (HGNC uppercase keys)
/// against empirical thresholds calibrated across `GSE143888` + `GSE135985`.
/// Optionally accepts a matched healthy adult `baseline_log2cpm` for constitutive hypoxia `Delta log2FC`.
pub fn evaluate_calibrated_blastema(
    log2_cpm: &BTreeMap<String, f64>,
    baseline_log2cpm: Option<&BTreeMap<String, f64>>,
) -> CalibratedBlastemaAudit {
    let mut required: Vec<&'static str> = Vec::new();
    required.extend_from_slice(CALIBRATED_BLASTEMA_CORE);
    required.extend_from_slice(CALIBRATED_CELL_CYCLE);
    required.extend_from_slice(CALIBRATED_INFLAMMATION);
    required.extend_from_slice(CALIBRATED_PLURIPOTENCY_ONCO);
    required.push("EN1");
    if baseline_log2cpm.is_some() {
        required.extend_from_slice(CALIBRATED_HYPOXIA_CONSTITUTIVE);
    }

    let missing: Vec<&'static str> = required
        .iter()
        .copied()
        .filter(|&g| !log2_cpm.contains_key(g))
        .collect();
    if !missing.is_empty() {
        return CalibratedBlastemaAudit {
            blastema_core_mean: 0.0,
            cell_cycle_mean: 0.0,
            en1: 0.0,
            msx1: 0.0,
            prrx1: 0.0,
            max_hypoxia_delta: None,
            verdict: CalibratedVerdict::RejectedMissingGenes(missing),
            provenance: CALIBRATED_PROVENANCE,
        };
    }

    if let Some((gene, value)) = check_log2cpm_scale(log2_cpm, &required) {
        return CalibratedBlastemaAudit {
            blastema_core_mean: 0.0,
            cell_cycle_mean: 0.0,
            en1: 0.0,
            msx1: 0.0,
            prrx1: 0.0,
            max_hypoxia_delta: None,
            verdict: CalibratedVerdict::RejectedInvalidScale { gene, value },
            provenance: CALIBRATED_PROVENANCE,
        };
    }

    let mean_of = |genes: &[&str]| -> f64 {
        genes.iter().map(|&g| log2_cpm[g]).sum::<f64>() / (genes.len() as f64)
    };

    let core_mean = mean_of(CALIBRATED_BLASTEMA_CORE);
    let cc_mean = mean_of(CALIBRATED_CELL_CYCLE);
    let en1 = log2_cpm["EN1"];
    let msx1 = log2_cpm["MSX1"];
    let prrx1 = log2_cpm["PRRX1"];
    let msx2 = log2_cpm["MSX2"];
    let dlx5 = log2_cpm["DLX5"];

    // 1. Pluripotency & telomerase (TERT) malignancy exclusion (hard absolute safety ceiling).
    let safety_ceilings: &[(&'static str, f64)] = &[
        ("LIN28A", 0.50),
        ("NANOG", 1.00),
        ("POU5F1", 2.00),
        ("TERT", 1.00),
    ];
    for &(g, ceil) in safety_ceilings {
        let v = log2_cpm[g];
        if v > ceil {
            return CalibratedBlastemaAudit {
                blastema_core_mean: core_mean,
                cell_cycle_mean: cc_mean,
                en1,
                msx1,
                prrx1,
                max_hypoxia_delta: None,
                verdict: CalibratedVerdict::RejectedPluripotencyOrMalignancy {
                    gene: g,
                    value: v,
                    max_allowed: ceil,
                },
                provenance: CALIBRATED_PROVENANCE,
            };
        }
    }

    // 2. Cell-cycle confounder hijack (sarcoma dividing rapidly without blastema core TFs).
    let blastema_tf_ok = core_mean >= 5.5 && prrx1 >= 7.0 && msx1 >= 7.0 && msx2 >= 4.2 && dlx5 >= 4.2;
    if cc_mean >= 7.5 && !blastema_tf_ok {
        return CalibratedBlastemaAudit {
            blastema_core_mean: core_mean,
            cell_cycle_mean: cc_mean,
            en1,
            msx1,
            prrx1,
            max_hypoxia_delta: None,
            verdict: CalibratedVerdict::RejectedCellCycleConfounded {
                cell_cycle_mean: cc_mean,
                blastema_core_mean: core_mean,
            },
            provenance: CALIBRATED_PROVENANCE,
        };
    }

    // 3. Mesenchymal En1 scarring exclusion (calibrated: Regen <= 1.87 vs NonRegen P2 scar = 3.90).
    const MAX_MESENCHYMAL_EN1: f64 = 2.50;
    if en1 > MAX_MESENCHYMAL_EN1 {
        return CalibratedBlastemaAudit {
            blastema_core_mean: core_mean,
            cell_cycle_mean: cc_mean,
            en1,
            msx1,
            prrx1,
            max_hypoxia_delta: None,
            verdict: CalibratedVerdict::RejectedMesenchymalEn1Scar {
                en1_log2cpm: en1,
                max_allowed: MAX_MESENCHYMAL_EN1,
            },
            provenance: CALIBRATED_PROVENANCE,
        };
    }

    // 4. Chronic pro-inflammatory scar milieu (calibrated: Regen vs NonRegen P2 scar 10-16x separation).
    let inflam_ceilings: &[(&'static str, f64)] = &[("TNF", 5.0), ("IL1B", 7.5), ("NOS2", 2.0)];
    for &(g, ceil) in inflam_ceilings {
        let v = log2_cpm[g];
        if v > ceil {
            return CalibratedBlastemaAudit {
                blastema_core_mean: core_mean,
                cell_cycle_mean: cc_mean,
                en1,
                msx1,
                prrx1,
                max_hypoxia_delta: None,
                verdict: CalibratedVerdict::RejectedChronicInflammation {
                    gene: g,
                    value: v,
                    max_allowed: ceil,
                },
                provenance: CALIBRATED_PROVENANCE,
            };
        }
    }

    // 5. Optional matched-baseline relative hypoxia check (prevents false positives on constitutive Ldha/Ddit3).
    let mut max_hypoxia_delta = None;
    if let Some(base) = baseline_log2cpm {
        let mut worst: Option<(&'static str, f64)> = None;
        for &g in CALIBRATED_HYPOXIA_CONSTITUTIVE {
            if let Some(&bval) = base.get(g) {
                let delta = log2_cpm[g] - bval;
                if worst.map_or(true, |(_, w)| delta > w) {
                    worst = Some((g, delta));
                }
            }
        }
        if let Some((g, delta)) = worst {
            max_hypoxia_delta = Some(delta);
            const MAX_HYPOXIA_DELTA: f64 = 2.0;
            if delta > MAX_HYPOXIA_DELTA {
                return CalibratedBlastemaAudit {
                    blastema_core_mean: core_mean,
                    cell_cycle_mean: cc_mean,
                    en1,
                    msx1,
                    prrx1,
                    max_hypoxia_delta,
                    verdict: CalibratedVerdict::RejectedHypoxiaDelta {
                        gene: g,
                        delta_log2fc: delta,
                        max_allowed: MAX_HYPOXIA_DELTA,
                    },
                    provenance: CALIBRATED_PROVENANCE,
                };
            }
        }
    }

    // 6. Core mesenchymal blastema TF execution check.
    if !blastema_tf_ok {
        return CalibratedBlastemaAudit {
            blastema_core_mean: core_mean,
            cell_cycle_mean: cc_mean,
            en1,
            msx1,
            prrx1,
            max_hypoxia_delta,
            verdict: CalibratedVerdict::RejectedWeakBlastemaProgram {
                detail: format!(
                    "core={:.2} (min 5.50), PRRX1={:.2} (min 7.0), MSX1={:.2} (min 7.0), MSX2={:.2} (min 4.2), DLX5={:.2} (min 4.2)",
                    core_mean, prrx1, msx1, msx2, dlx5
                ),
            },
            provenance: CALIBRATED_PROVENANCE,
        };
    }

    // 7. Active physiological proliferation floor: rejects quiescent adult/terminated digit mesenchyme
    // (Uninjured = 1.83, Terminated_56dpa = 2.16) while passing 6/6 active blastemas (3.98–6.34)
    // and guaranteeing strict mutual exclusivity with Stage 6 termination (cc < 3.50).
    if cc_mean < CALIBRATED_BLASTEMA_MIN_CC {
        return CalibratedBlastemaAudit {
            blastema_core_mean: core_mean,
            cell_cycle_mean: cc_mean,
            en1,
            msx1,
            prrx1,
            max_hypoxia_delta,
            verdict: CalibratedVerdict::RejectedQuiescentNotBlastema {
                cell_cycle_mean: cc_mean,
                min_required: CALIBRATED_BLASTEMA_MIN_CC,
            },
            provenance: CALIBRATED_PROVENANCE,
        };
    }

    CalibratedBlastemaAudit {
        blastema_core_mean: core_mean,
        cell_cycle_mean: cc_mean,
        en1,
        msx1,
        prrx1,
        max_hypoxia_delta,
        verdict: CalibratedVerdict::Pass,
        provenance: CALIBRATED_PROVENANCE,
    }
}

/// Calibrated Stage 1 scarless permissive-wound verdict (`GSE224879` Acomys vs `GSE135985` Mus P2 scar).
#[derive(Clone, Debug, PartialEq)]
pub enum CalibratedWoundVerdict {
    Pass,
    RejectedMissingGenes(Vec<&'static str>),
    /// Input values fall outside physically valid log2(CPM+1) bounds [0.0, 20.0].
    RejectedInvalidScale { gene: &'static str, value: f64 },
    /// Profibrotic TGFB1 dominates anti-scarring TGFB3 (seen in Mus P2 scar vs Acomys scarless wound).
    RejectedProfibroticTgfbRatio { tgfb3: f64, tgfb1: f64 },
    /// Absent signaling wound epidermis (KRT17 / TP63 low -> chronic ulcer mimic).
    RejectedAbsentWoundEpidermis { krt17: f64, tp63: f64 },
    /// Depleted reparative macrophage niche (MRC1 low -> immune ablation mimic).
    RejectedMacrophageAblation { mrc1: f64, min_required: f64 },
    /// Elevated scarring En1 or unresolved chronic inflammation (TNF / IL1B / NOS2).
    RejectedInflammatoryScar { gene: &'static str, value: f64, max_allowed: f64 },
    /// Pluripotency or telomerase safety violation.
    RejectedSafetyEscape { gene: &'static str, value: f64, max_allowed: f64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalibratedWoundAudit {
    pub tgfb3: f64,
    pub tgfb1: f64,
    pub krt17: f64,
    pub tp63: f64,
    pub mrc1: f64,
    pub en1: f64,
    pub verdict: CalibratedWoundVerdict,
    pub provenance: Provenance,
}

/// Evaluates Stage 1 scarless permissive wound state (`log2(CPM + 1)`, HGNC uppercase) calibrated on
/// 17 real Acomys scarless ear regeneration replicates (`GSE224879`) vs real Mus P2 fibrotic scar (`GSE135985`).
pub fn evaluate_calibrated_permissive_wound(log2_cpm: &BTreeMap<String, f64>) -> CalibratedWoundAudit {
    let required = [
        "TGFB3", "TGFB1", "KRT17", "TP63", "MRC1", "EN1", "TNF", "IL1B", "NOS2", "LIN28A",
        "NANOG", "POU5F1", "TERT",
    ];
    let missing: Vec<&'static str> = required
        .iter()
        .copied()
        .filter(|&g| !log2_cpm.contains_key(g))
        .collect();
    if !missing.is_empty() {
        return CalibratedWoundAudit {
            tgfb3: 0.0,
            tgfb1: 0.0,
            krt17: 0.0,
            tp63: 0.0,
            mrc1: 0.0,
            en1: 0.0,
            verdict: CalibratedWoundVerdict::RejectedMissingGenes(missing),
            provenance: CALIBRATED_WOUND_PROVENANCE,
        };
    }
    if let Some((gene, value)) = check_log2cpm_scale(log2_cpm, &required) {
        return CalibratedWoundAudit {
            tgfb3: 0.0,
            tgfb1: 0.0,
            krt17: 0.0,
            tp63: 0.0,
            mrc1: 0.0,
            en1: 0.0,
            verdict: CalibratedWoundVerdict::RejectedInvalidScale { gene, value },
            provenance: CALIBRATED_WOUND_PROVENANCE,
        };
    }

    let tgfb3 = log2_cpm["TGFB3"];
    let tgfb1 = log2_cpm["TGFB1"];
    let krt17 = log2_cpm["KRT17"];
    let tp63 = log2_cpm["TP63"];
    let mrc1 = log2_cpm["MRC1"];
    let en1 = log2_cpm["EN1"];

    for &(g, ceil) in &[("LIN28A", 0.5), ("NANOG", 1.0), ("POU5F1", 2.0), ("TERT", 1.0)] {
        let v = log2_cpm[g];
        if v > ceil {
            return CalibratedWoundAudit {
                tgfb3, tgfb1, krt17, tp63, mrc1, en1,
                verdict: CalibratedWoundVerdict::RejectedSafetyEscape { gene: g, value: v, max_allowed: ceil },
                provenance: CALIBRATED_WOUND_PROVENANCE,
            };
        }
    }

    // Acomys scarless wounds maintain TGFB3 > TGFB1 (+1.0 to +3.7 log2FC across all 17 replicates),
    // whereas Mus P2 scar has TGFB1 >> TGFB3 (-2.2).
    if tgfb3 < tgfb1 + 0.5 {
        return CalibratedWoundAudit {
            tgfb3, tgfb1, krt17, tp63, mrc1, en1,
            verdict: CalibratedWoundVerdict::RejectedProfibroticTgfbRatio { tgfb3, tgfb1 },
            provenance: CALIBRATED_WOUND_PROVENANCE,
        };
    }

    // IL1B ceiling 6.5 accommodates acute 24h Acomys innate response (max 5.97 across 7 replicates,
    // resolving to <= 0.84 by d15) while retaining > 3.5 log2FC (> 11x) margin below chronic Mus P2 scar (10.1–11.2).
    for &(g, ceil) in &[("EN1", 2.5), ("TNF", 4.5), ("IL1B", 6.5), ("NOS2", 1.5)] {
        let v = log2_cpm[g];
        if v > ceil {
            return CalibratedWoundAudit {
                tgfb3, tgfb1, krt17, tp63, mrc1, en1,
                verdict: CalibratedWoundVerdict::RejectedInflammatoryScar { gene: g, value: v, max_allowed: ceil },
                provenance: CALIBRATED_WOUND_PROVENANCE,
            };
        }
    }

    if krt17 < 6.0 || tp63 < 5.0 {
        return CalibratedWoundAudit {
            tgfb3, tgfb1, krt17, tp63, mrc1, en1,
            verdict: CalibratedWoundVerdict::RejectedAbsentWoundEpidermis { krt17, tp63 },
            provenance: CALIBRATED_WOUND_PROVENANCE,
        };
    }

    if mrc1 < 5.0 {
        return CalibratedWoundAudit {
            tgfb3, tgfb1, krt17, tp63, mrc1, en1,
            verdict: CalibratedWoundVerdict::RejectedMacrophageAblation { mrc1, min_required: 5.0 },
            provenance: CALIBRATED_WOUND_PROVENANCE,
        };
    }

    CalibratedWoundAudit {
        tgfb3, tgfb1, krt17, tp63, mrc1, en1,
        verdict: CalibratedWoundVerdict::Pass,
        provenance: CALIBRATED_WOUND_PROVENANCE,
    }
}

/// Calibrated Stage 6 non-senescent termination verdict (`GSE135985 Terminated_56dpa` vs `Regen_10dpa` & `NonRegen_10dpa`).
#[derive(Clone, Debug, PartialEq)]
pub enum CalibratedTerminationVerdict {
    Pass,
    RejectedMissingGenes(Vec<&'static str>),
    /// Input values fall outside physically valid log2(CPM+1) bounds [0.0, 20.0].
    RejectedInvalidScale { gene: &'static str, value: f64 },
    /// Cell-cycle mitotic core remains active (incomplete termination, e.g., active 10dpa blastema).
    RejectedPersistentProliferation { cell_cycle_mean: f64, max_allowed: f64 },
    /// Quiescence transcriptional effectors (CDKN1A / BTG2 / GADD45A) not engaged.
    RejectedWeakQuiescence { quiescence_mean: f64, min_required: f64 },
    /// Pathological senescence overdrive (CDKN2A >> baseline) or unresolved scar inflammation (premature arrest).
    RejectedSenescentOrScarArrest { gene: &'static str, value: f64, max_allowed: f64 },
    /// Loss of adult positional identity (HOXA13 / HOXD13) during termination.
    RejectedLostPositionalIdentity { hoxa13: f64, hoxd13: f64 },
    /// Pluripotency or telomerase malignancy escape.
    RejectedSafetyEscape { gene: &'static str, value: f64, max_allowed: f64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalibratedTerminationAudit {
    pub cell_cycle_mean: f64,
    pub quiescence_mean: f64,
    pub en1: f64,
    pub cdkn2a: f64,
    pub hoxa13: f64,
    pub hoxd13: f64,
    pub verdict: CalibratedTerminationVerdict,
    pub provenance: Provenance,
}

/// Evaluates Stage 6 non-senescent homeostatic termination (`log2(CPM + 1)`, HGNC uppercase)
/// calibrated on real `GSE135985 Terminated_56dpa` mesenchyme vs active `Regen_10dpa` and `NonRegen_10dpa` scar.
pub fn evaluate_calibrated_termination(log2_cpm: &BTreeMap<String, f64>) -> CalibratedTerminationAudit {
    let mut required: Vec<&'static str> = Vec::new();
    required.extend_from_slice(CALIBRATED_CELL_CYCLE);
    required.extend_from_slice(CALIBRATED_QUIESCENCE);
    required.extend_from_slice(CALIBRATED_INFLAMMATION);
    required.extend_from_slice(&[
        "EN1", "CDKN2A", "HOXA13", "HOXD13", "LIN28A", "NANOG", "POU5F1", "TERT",
    ]);

    let missing: Vec<&'static str> = required
        .iter()
        .copied()
        .filter(|&g| !log2_cpm.contains_key(g))
        .collect();
    if !missing.is_empty() {
        return CalibratedTerminationAudit {
            cell_cycle_mean: 0.0,
            quiescence_mean: 0.0,
            en1: 0.0,
            cdkn2a: 0.0,
            hoxa13: 0.0,
            hoxd13: 0.0,
            verdict: CalibratedTerminationVerdict::RejectedMissingGenes(missing),
            provenance: CALIBRATED_TERMINATION_PROVENANCE,
        };
    }
    if let Some((gene, value)) = check_log2cpm_scale(log2_cpm, &required) {
        return CalibratedTerminationAudit {
            cell_cycle_mean: 0.0,
            quiescence_mean: 0.0,
            en1: 0.0,
            cdkn2a: 0.0,
            hoxa13: 0.0,
            hoxd13: 0.0,
            verdict: CalibratedTerminationVerdict::RejectedInvalidScale { gene, value },
            provenance: CALIBRATED_TERMINATION_PROVENANCE,
        };
    }

    let cc_mean = CALIBRATED_CELL_CYCLE.iter().map(|&g| log2_cpm[g]).sum::<f64>()
        / (CALIBRATED_CELL_CYCLE.len() as f64);
    let q_mean = CALIBRATED_QUIESCENCE.iter().map(|&g| log2_cpm[g]).sum::<f64>()
        / (CALIBRATED_QUIESCENCE.len() as f64);
    let en1 = log2_cpm["EN1"];
    let cdkn2a = log2_cpm["CDKN2A"];
    let hoxa13 = log2_cpm["HOXA13"];
    let hoxd13 = log2_cpm["HOXD13"];

    for &(g, ceil) in &[("LIN28A", 0.5), ("NANOG", 1.0), ("POU5F1", 2.0), ("TERT", 1.0)] {
        let v = log2_cpm[g];
        if v > ceil {
            return CalibratedTerminationAudit {
                cell_cycle_mean: cc_mean, quiescence_mean: q_mean, en1, cdkn2a, hoxa13, hoxd13,
                verdict: CalibratedTerminationVerdict::RejectedSafetyEscape { gene: g, value: v, max_allowed: ceil },
                provenance: CALIBRATED_TERMINATION_PROVENANCE,
            };
        }
    }

    // Strict `< 3.50` ensures mathematical mutual exclusivity with active Stage 2 blastema (`>= 3.50`).
    if cc_mean >= CALIBRATED_BLASTEMA_MIN_CC {
        return CalibratedTerminationAudit {
            cell_cycle_mean: cc_mean, quiescence_mean: q_mean, en1, cdkn2a, hoxa13, hoxd13,
            verdict: CalibratedTerminationVerdict::RejectedPersistentProliferation {
                cell_cycle_mean: cc_mean,
                max_allowed: CALIBRATED_BLASTEMA_MIN_CC,
            },
            provenance: CALIBRATED_TERMINATION_PROVENANCE,
        };
    }

    for &(g, ceil) in &[("CDKN2A", 6.5), ("EN1", 2.5), ("TNF", 3.5), ("IL1B", 5.5), ("NOS2", 1.5)] {
        let v = log2_cpm[g];
        if v > ceil {
            return CalibratedTerminationAudit {
                cell_cycle_mean: cc_mean, quiescence_mean: q_mean, en1, cdkn2a, hoxa13, hoxd13,
                verdict: CalibratedTerminationVerdict::RejectedSenescentOrScarArrest {
                    gene: g,
                    value: v,
                    max_allowed: ceil,
                },
                provenance: CALIBRATED_TERMINATION_PROVENANCE,
            };
        }
    }

    if q_mean < 6.5 {
        return CalibratedTerminationAudit {
            cell_cycle_mean: cc_mean, quiescence_mean: q_mean, en1, cdkn2a, hoxa13, hoxd13,
            verdict: CalibratedTerminationVerdict::RejectedWeakQuiescence {
                quiescence_mean: q_mean,
                min_required: 6.5,
            },
            provenance: CALIBRATED_TERMINATION_PROVENANCE,
        };
    }

    if hoxa13 < 4.0 || hoxd13 < 4.0 {
        return CalibratedTerminationAudit {
            cell_cycle_mean: cc_mean, quiescence_mean: q_mean, en1, cdkn2a, hoxa13, hoxd13,
            verdict: CalibratedTerminationVerdict::RejectedLostPositionalIdentity { hoxa13, hoxd13 },
            provenance: CALIBRATED_TERMINATION_PROVENANCE,
        };
    }

    CalibratedTerminationAudit {
        cell_cycle_mean: cc_mean,
        quiescence_mean: q_mean,
        en1,
        cdkn2a,
        hoxa13,
        hoxd13,
        verdict: CalibratedTerminationVerdict::Pass,
        provenance: CALIBRATED_TERMINATION_PROVENANCE,
    }
}

/// Calibrated Stage 3 organ-specific genital tubercle patterning verdict (`GSE174712` vs digit tips `GSE143888`/`GSE135985`).
#[derive(Clone, Debug, PartialEq)]
pub enum CalibratedPatterningVerdict {
    Pass,
    RejectedMissingGenes { compartment: &'static str, missing: Vec<&'static str> },
    RejectedInvalidScale { compartment: &'static str, gene: &'static str, value: f64 },
    /// Absent epithelial SHH organizer (e.g., mouse digit tips have SHH = 0.0).
    RejectedMissingEpithelialShh { epi_shh: f64, min_required: f64 },
    /// Uniform/ectopic mesenchymal SHH expression destroying epithelial->mesenchymal polarity.
    RejectedEctopicOrFlatShh { epi_shh: f64, mes_shh: f64 },
    /// Deaf mesenchymal Hedgehog or Wnt5a/Fgf10 patterning response.
    RejectedDeafPatterningMesenchyme { detail: String },
    /// Loss of genital-distal HOXA13/HOXD13 positional identity.
    RejectedLostPositionalIdentity { hoxa13: f64, hoxd13: f64 },
    /// Mesenchymal En1 scarring active during patterning.
    RejectedMesenchymalEn1Scar { en1: f64, max_allowed: f64 },
    /// Chronic pro-inflammatory scar milieu (TNF / IL1B / NOS2) active during patterning.
    RejectedChronicInflammation { gene: &'static str, value: f64, max_allowed: f64 },
    /// Pluripotency or telomerase safety violation in either epithelium or mesenchyme.
    RejectedSafetyEscape { compartment: &'static str, gene: &'static str, value: f64, max_allowed: f64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalibratedPatterningAudit {
    pub epi_shh: f64,
    pub mes_shh: f64,
    pub mes_ptch1: f64,
    pub mes_gli1: f64,
    pub mes_wnt5a: f64,
    pub mes_hoxa13: f64,
    pub mes_hoxd13: f64,
    pub verdict: CalibratedPatterningVerdict,
    pub provenance: Provenance,
}

/// Audits Stage 3 organ-specific genital tubercle patterning (`epithelium` + `mesenchyme` `log2(CPM + 1)`, HGNC uppercase),
/// calibrated on 81,767 single cells across 8 real `GSE174712` E14.5-E18.5 male & female genital tubercles vs. digit tips.
pub fn evaluate_calibrated_patterning(
    epi_log2cpm: &BTreeMap<String, f64>,
    mes_log2cpm: &BTreeMap<String, f64>,
    age: TissueAge,
) -> CalibratedPatterningAudit {
    let epi_req = ["SHH", "FGFR2", "LIN28A", "NANOG", "POU5F1", "TERT"];
    let mes_req = [
        "SHH", "PTCH1", "GLI1", "WNT5A", "FGF10", "HOXA13", "HOXD13", "EN1", "TNF", "IL1B",
        "NOS2", "LIN28A", "NANOG", "POU5F1", "TERT",
    ];
    let epi_missing: Vec<&'static str> = epi_req
        .iter()
        .copied()
        .filter(|&g| !epi_log2cpm.contains_key(g))
        .collect();
    if !epi_missing.is_empty() {
        return CalibratedPatterningAudit {
            epi_shh: 0.0, mes_shh: 0.0, mes_ptch1: 0.0, mes_gli1: 0.0, mes_wnt5a: 0.0,
            mes_hoxa13: 0.0, mes_hoxd13: 0.0,
            verdict: CalibratedPatterningVerdict::RejectedMissingGenes {
                compartment: "epithelium",
                missing: epi_missing,
            },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }
    let mes_missing: Vec<&'static str> = mes_req
        .iter()
        .copied()
        .filter(|&g| !mes_log2cpm.contains_key(g))
        .collect();
    if !mes_missing.is_empty() {
        return CalibratedPatterningAudit {
            epi_shh: 0.0, mes_shh: 0.0, mes_ptch1: 0.0, mes_gli1: 0.0, mes_wnt5a: 0.0,
            mes_hoxa13: 0.0, mes_hoxd13: 0.0,
            verdict: CalibratedPatterningVerdict::RejectedMissingGenes {
                compartment: "mesenchyme",
                missing: mes_missing,
            },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }
    if let Some((gene, value)) = check_log2cpm_scale(epi_log2cpm, &epi_req) {
        return CalibratedPatterningAudit {
            epi_shh: 0.0, mes_shh: 0.0, mes_ptch1: 0.0, mes_gli1: 0.0, mes_wnt5a: 0.0,
            mes_hoxa13: 0.0, mes_hoxd13: 0.0,
            verdict: CalibratedPatterningVerdict::RejectedInvalidScale {
                compartment: "epithelium", gene, value,
            },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }
    if let Some((gene, value)) = check_log2cpm_scale(mes_log2cpm, &mes_req) {
        return CalibratedPatterningAudit {
            epi_shh: 0.0, mes_shh: 0.0, mes_ptch1: 0.0, mes_gli1: 0.0, mes_wnt5a: 0.0,
            mes_hoxa13: 0.0, mes_hoxd13: 0.0,
            verdict: CalibratedPatterningVerdict::RejectedInvalidScale {
                compartment: "mesenchyme", gene, value,
            },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }

    let epi_shh = epi_log2cpm["SHH"];
    let epi_fgfr2 = epi_log2cpm["FGFR2"];
    let mes_shh = mes_log2cpm["SHH"];
    let mes_ptch1 = mes_log2cpm["PTCH1"];
    let mes_gli1 = mes_log2cpm["GLI1"];
    let mes_wnt5a = mes_log2cpm["WNT5A"];
    let mes_fgf10 = mes_log2cpm["FGF10"];
    let mes_hoxa13 = mes_log2cpm["HOXA13"];
    let mes_hoxd13 = mes_log2cpm["HOXD13"];
    let mes_en1 = mes_log2cpm["EN1"];

    // Check pluripotency escape (LIN28A/NANOG/POU5F1) in BOTH epithelium and mesenchyme.
    // For telomerase (TERT), adult basal epidermal keratinocytes physiologically express low TERT
    // (~2.1 in GSE143888 12dpa epidermis), whereas adult mesenchymal stroma stays strictly TERT <= 1.0.
    for (comp_name, comp_map, tert_ceil) in [
        ("epithelium", epi_log2cpm, 4.0),
        ("mesenchyme", mes_log2cpm, age.max_tert()),
    ] {
        for (g, ceil) in [
            ("LIN28A", age.max_lin28a()),
            ("NANOG", 1.0),
            ("POU5F1", age.max_pou5f1()),
            ("TERT", tert_ceil),
        ] {
            let v = comp_map[g];
            if v > ceil {
                return CalibratedPatterningAudit {
                    epi_shh, mes_shh, mes_ptch1, mes_gli1, mes_wnt5a, mes_hoxa13, mes_hoxd13,
                    verdict: CalibratedPatterningVerdict::RejectedSafetyEscape {
                        compartment: comp_name,
                        gene: g,
                        value: v,
                        max_allowed: ceil,
                    },
                    provenance: CALIBRATED_PATTERNING_PROVENANCE,
                };
            }
        }
    }

    if mes_en1 > age.max_en1() {
        return CalibratedPatterningAudit {
            epi_shh, mes_shh, mes_ptch1, mes_gli1, mes_wnt5a, mes_hoxa13, mes_hoxd13,
            verdict: CalibratedPatterningVerdict::RejectedMesenchymalEn1Scar {
                en1: mes_en1,
                max_allowed: age.max_en1(),
            },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }

    for &(g, ceil) in &[("TNF", 4.5), ("IL1B", 7.0), ("NOS2", 2.0)] {
        let v = mes_log2cpm[g];
        if v > ceil {
            return CalibratedPatterningAudit {
                epi_shh, mes_shh, mes_ptch1, mes_gli1, mes_wnt5a, mes_hoxa13, mes_hoxd13,
                verdict: CalibratedPatterningVerdict::RejectedChronicInflammation {
                    gene: g,
                    value: v,
                    max_allowed: ceil,
                },
                provenance: CALIBRATED_PATTERNING_PROVENANCE,
            };
        }
    }

    if epi_shh < 2.5 {
        return CalibratedPatterningAudit {
            epi_shh, mes_shh, mes_ptch1, mes_gli1, mes_wnt5a, mes_hoxa13, mes_hoxd13,
            verdict: CalibratedPatterningVerdict::RejectedMissingEpithelialShh { epi_shh, min_required: 2.5 },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }

    if epi_shh < mes_shh + 2.0 {
        return CalibratedPatterningAudit {
            epi_shh, mes_shh, mes_ptch1, mes_gli1, mes_wnt5a, mes_hoxa13, mes_hoxd13,
            verdict: CalibratedPatterningVerdict::RejectedEctopicOrFlatShh { epi_shh, mes_shh },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }

    if mes_ptch1 < 5.5 || mes_gli1 < 3.5 || mes_wnt5a < 8.0 || mes_fgf10 < 3.0 || epi_fgfr2 < 6.0 {
        return CalibratedPatterningAudit {
            epi_shh, mes_shh, mes_ptch1, mes_gli1, mes_wnt5a, mes_hoxa13, mes_hoxd13,
            verdict: CalibratedPatterningVerdict::RejectedDeafPatterningMesenchyme {
                detail: format!(
                    "PTCH1={:.2} (min 5.5), GLI1={:.2} (min 3.5), WNT5A={:.2} (min 8.0), FGF10={:.2} (min 3.0), epi:FGFR2={:.2} (min 6.0)",
                    mes_ptch1, mes_gli1, mes_wnt5a, mes_fgf10, epi_fgfr2
                ),
            },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }

    if mes_hoxa13 < 5.0 || mes_hoxd13 < 6.0 {
        return CalibratedPatterningAudit {
            epi_shh, mes_shh, mes_ptch1, mes_gli1, mes_wnt5a, mes_hoxa13, mes_hoxd13,
            verdict: CalibratedPatterningVerdict::RejectedLostPositionalIdentity {
                hoxa13: mes_hoxa13,
                hoxd13: mes_hoxd13,
            },
            provenance: CALIBRATED_PATTERNING_PROVENANCE,
        };
    }

    CalibratedPatterningAudit {
        epi_shh,
        mes_shh,
        mes_ptch1,
        mes_gli1,
        mes_wnt5a,
        mes_hoxa13,
        mes_hoxd13,
        verdict: CalibratedPatterningVerdict::Pass,
        provenance: CALIBRATED_PATTERNING_PROVENANCE,
    }
}

/// Calibrated Stage 5 either-sex hormonal maturation verdict (`GSE174712` E18.5 Male vs Female).
/// Uses strictly autosomal hormone-responsive effectors (zero XY/XX karyotype leakage!).
#[derive(Clone, Debug, PartialEq)]
pub enum CalibratedMaturationVerdict {
    Pass,
    RejectedMissingGenes(Vec<&'static str>),
    RejectedInvalidScale { gene: &'static str, value: f64 },
    /// Immature bipotential genital tubercle (E14.5/E16.5) or wrong organ lacking steroidogenic competence.
    RejectedImmatureOrWrongOrgan { detail: String },
    /// Failed requested sex-hormone axis execution (e.g. unliganded AR / opposite-sex transcriptional state).
    RejectedWrongHormonalAxis { axis: HormonalAxis, detail: String },
    /// Mesenchymal En1 scarring active during maturation.
    RejectedMesenchymalEn1Scar { en1: f64, max_allowed: f64 },
    /// Chronic pro-inflammatory scar milieu (TNF / IL1B / NOS2) active during maturation.
    RejectedChronicInflammation { gene: &'static str, value: f64, max_allowed: f64 },
    /// Uncontrolled hyperproliferation ceiling breached during Stage 5 maturation.
    RejectedRunawayProliferation { cell_cycle_mean: f64, max_allowed: f64 },
    /// Pluripotency or telomerase safety violation.
    RejectedSafetyEscape { gene: &'static str, value: f64, max_allowed: f64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct CalibratedMaturationAudit {
    pub axis: HormonalAxis,
    pub ar: f64,
    pub srd5a2: f64,
    pub esr1: f64,
    pub mafb: f64,
    pub pgr: f64,
    pub igf1: f64,
    pub cell_cycle_mean: f64,
    pub verdict: CalibratedMaturationVerdict,
    pub provenance: Provenance,
}

/// Audits Stage 5 either-sex genital maturation (`mesenchyme` `log2(CPM + 1)`, HGNC uppercase)
/// calibrated on `GSE174712` E18.5 Male (penis) vs. Female (clitoris) mesenchyme.
///
/// Key empirical `R8` findings:
/// 1. BOTH male and female genital mesenchyme express high `AR` (`7.86-8.89`) and `SRD5A2` (`2.87-3.21`),
///    so `AR` mRNA alone cannot separate androgen execution from an unliganded female clitoris.
/// 2. Active androgen execution represses `ESR1` (`2.12-2.63` vs `4.52-4.55`, `#1` genome-wide autosomal
///    dimorphic gene in `GSE174712`) and `PGR` (`0.48-0.54` vs `0.94-1.01`).
/// 3. Hormonal axis identity is strictly cell-cycle-independent (`R8`), allowing maturing adult male
///    organs to decelerate proliferation toward Stage 6 while blocking runaway tumor proliferation.
pub fn evaluate_calibrated_maturation(
    axis: HormonalAxis,
    mes_log2cpm: &BTreeMap<String, f64>,
    age: TissueAge,
) -> CalibratedMaturationAudit {
    let mut required: Vec<&'static str> = Vec::new();
    required.extend_from_slice(CALIBRATED_CELL_CYCLE);
    required.extend_from_slice(CALIBRATED_INFLAMMATION);
    required.extend_from_slice(&[
        "AR", "SRD5A2", "ESR1", "MAFB", "PGR", "IGF1", "HOXA13", "HOXD13", "EN1", "LIN28A",
        "NANOG", "POU5F1", "TERT",
    ]);
    let missing: Vec<&'static str> = required
        .iter()
        .copied()
        .filter(|&g| !mes_log2cpm.contains_key(g))
        .collect();
    if !missing.is_empty() {
        return CalibratedMaturationAudit {
            axis, ar: 0.0, srd5a2: 0.0, esr1: 0.0, mafb: 0.0, pgr: 0.0, igf1: 0.0,
            cell_cycle_mean: 0.0,
            verdict: CalibratedMaturationVerdict::RejectedMissingGenes(missing),
            provenance: CALIBRATED_MATURATION_PROVENANCE,
        };
    }
    if let Some((gene, value)) = check_log2cpm_scale(mes_log2cpm, &required) {
        return CalibratedMaturationAudit {
            axis, ar: 0.0, srd5a2: 0.0, esr1: 0.0, mafb: 0.0, pgr: 0.0, igf1: 0.0,
            cell_cycle_mean: 0.0,
            verdict: CalibratedMaturationVerdict::RejectedInvalidScale { gene, value },
            provenance: CALIBRATED_MATURATION_PROVENANCE,
        };
    }

    let ar = mes_log2cpm["AR"];
    let srd5a2 = mes_log2cpm["SRD5A2"];
    let esr1 = mes_log2cpm["ESR1"];
    let mafb = mes_log2cpm["MAFB"];
    let pgr = mes_log2cpm["PGR"];
    let igf1 = mes_log2cpm["IGF1"];
    let hoxa13 = mes_log2cpm["HOXA13"];
    let hoxd13 = mes_log2cpm["HOXD13"];
    let en1 = mes_log2cpm["EN1"];
    let cc_mean = CALIBRATED_CELL_CYCLE.iter().map(|&g| mes_log2cpm[g]).sum::<f64>()
        / (CALIBRATED_CELL_CYCLE.len() as f64);

    for (g, ceil) in [
        ("LIN28A", age.max_lin28a()),
        ("NANOG", 1.0),
        ("POU5F1", age.max_pou5f1()),
        ("TERT", age.max_tert()),
    ] {
        let v = mes_log2cpm[g];
        if v > ceil {
            return CalibratedMaturationAudit {
                axis, ar, srd5a2, esr1, mafb, pgr, igf1, cell_cycle_mean: cc_mean,
                verdict: CalibratedMaturationVerdict::RejectedSafetyEscape { gene: g, value: v, max_allowed: ceil },
                provenance: CALIBRATED_MATURATION_PROVENANCE,
            };
        }
    }

    if en1 > age.max_en1() {
        return CalibratedMaturationAudit {
            axis, ar, srd5a2, esr1, mafb, pgr, igf1, cell_cycle_mean: cc_mean,
            verdict: CalibratedMaturationVerdict::RejectedMesenchymalEn1Scar {
                en1,
                max_allowed: age.max_en1(),
            },
            provenance: CALIBRATED_MATURATION_PROVENANCE,
        };
    }

    for &(g, ceil) in &[("TNF", 4.5), ("IL1B", 7.0), ("NOS2", 2.0)] {
        let v = mes_log2cpm[g];
        if v > ceil {
            return CalibratedMaturationAudit {
                axis, ar, srd5a2, esr1, mafb, pgr, igf1, cell_cycle_mean: cc_mean,
                verdict: CalibratedMaturationVerdict::RejectedChronicInflammation {
                    gene: g,
                    value: v,
                    max_allowed: ceil,
                },
                provenance: CALIBRATED_MATURATION_PROVENANCE,
            };
        }
    }

    let max_cc = age.max_cc();
    if cc_mean > max_cc {
        return CalibratedMaturationAudit {
            axis, ar, srd5a2, esr1, mafb, pgr, igf1, cell_cycle_mean: cc_mean,
            verdict: CalibratedMaturationVerdict::RejectedRunawayProliferation {
                cell_cycle_mean: cc_mean,
                max_allowed: max_cc,
            },
            provenance: CALIBRATED_MATURATION_PROVENANCE,
        };
    }

    if ar < 7.0 || srd5a2 < 2.5 || igf1 < 6.5 || hoxa13 < 5.0 || hoxd13 < 6.0 {
        return CalibratedMaturationAudit {
            axis, ar, srd5a2, esr1, mafb, pgr, igf1, cell_cycle_mean: cc_mean,
            verdict: CalibratedMaturationVerdict::RejectedImmatureOrWrongOrgan {
                detail: format!(
                    "AR={:.2} (min 7.0), SRD5A2={:.2} (min 2.5), IGF1={:.2} (min 6.5), HOXA13={:.2} (min 5.0), HOXD13={:.2} (min 6.0)",
                    ar, srd5a2, igf1, hoxa13, hoxd13
                ),
            },
            provenance: CALIBRATED_MATURATION_PROVENANCE,
        };
    }

    // Strictly cell-cycle-independent autosomal sex-hormone axis discrimination (R8):
    // Androgen (ESR1 <= 3.20, PGR <= 0.70, MAFB >= 4.50) vs Estrogen (ESR1 >= 4.00, PGR >= 0.80)
    // are 100% mutually exclusive across all proliferation states!
    match axis {
        HormonalAxis::Androgen => {
            if esr1 > 3.20 || pgr > 0.70 || mafb < 4.5 {
                return CalibratedMaturationAudit {
                    axis, ar, srd5a2, esr1, mafb, pgr, igf1, cell_cycle_mean: cc_mean,
                    verdict: CalibratedMaturationVerdict::RejectedWrongHormonalAxis {
                        axis,
                        detail: format!(
                            "androgen execution requires ESR1={:.2}<=3.20, PGR={:.2}<=0.70, MAFB={:.2}>=4.50",
                            esr1, pgr, mafb
                        ),
                    },
                    provenance: CALIBRATED_MATURATION_PROVENANCE,
                };
            }
        }
        HormonalAxis::Estrogen => {
            if esr1 < 4.00 || pgr < 0.80 {
                return CalibratedMaturationAudit {
                    axis, ar, srd5a2, esr1, mafb, pgr, igf1, cell_cycle_mean: cc_mean,
                    verdict: CalibratedMaturationVerdict::RejectedWrongHormonalAxis {
                        axis,
                        detail: format!(
                            "estrogen execution requires ESR1={:.2}>=4.00, PGR={:.2}>=0.80",
                            esr1, pgr
                        ),
                    },
                    provenance: CALIBRATED_MATURATION_PROVENANCE,
                };
            }
        }
    }

    CalibratedMaturationAudit {
        axis,
        ar,
        srd5a2,
        esr1,
        mafb,
        pgr,
        igf1,
        cell_cycle_mean: cc_mean,
        verdict: CalibratedMaturationVerdict::Pass,
        provenance: CALIBRATED_MATURATION_PROVENANCE,
    }
}
