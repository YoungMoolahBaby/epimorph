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

use crate::{Evidence, Provenance};

pub const CALIBRATED_PROVENANCE: Provenance =
    Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE143888;GSE135985");

pub const CALIBRATED_BLASTEMA_CORE: &[&str] = &["PRRX1", "MSX1", "MSX2", "PDGFRA", "WNT5A", "DLX5"];
pub const CALIBRATED_CELL_CYCLE: &[&str] = &["MKI67", "TOP2A", "CDK1", "BIRC5"];
pub const CALIBRATED_INFLAMMATION: &[&str] = &["TNF", "IL1B", "NOS2"];
pub const CALIBRATED_PLURIPOTENCY_ONCO: &[&str] = &["LIN28A", "NANOG", "POU5F1", "TERT"];
pub const CALIBRATED_HYPOXIA_CONSTITUTIVE: &[&str] = &["LDHA", "BNIP3", "SLC2A1", "DDIT3"];

#[derive(Clone, Debug, PartialEq)]
pub enum CalibratedVerdict {
    Pass,
    RejectedMissingGenes(Vec<&'static str>),
    /// Rapidly dividing tumor/sarcoma mimicking blastema proliferation while failing core blastema TFs.
    RejectedCellCycleConfounded {
        cell_cycle_mean: f64,
        blastema_core_mean: f64,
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
        .into_iter()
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
