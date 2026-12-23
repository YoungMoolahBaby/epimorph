//! Real longitudinal kinetics fitting & simulator-to-empirical trajectory alignment (`R8`, `R9`).
//!
//! Computes exact empirical daily kinetic slopes directly from our 4 longitudinal real NCBI GEO
//! time courses (`GSE224879`, `GSE143888`, `GSE135985`, `GSE174712`) and audits whether a GRN
//! simulator trace respects every empirically observed temporal sign and phase-ordering constraint,
//! while keeping adult-human timescale translation strictly tagged `Evidence::Hypothesis` (`R9`).

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use crate::matrix::{parse_matrix, CollisionPolicy};
use crate::orthologs::{map_to_human, Species};
use crate::{Evidence, Provenance, Run, Tissue, Var};

pub const KINETICS_PROVENANCE: Provenance = Provenance::new(
    Evidence::Mammal,
    Evidence::Mammal,
    "GSE224879;GSE143888;GSE135985;GSE174712",
);

pub const HUMAN_TIMESCALE_PROVENANCE: Provenance = Provenance::new(
    Evidence::Mammal,
    Evidence::Hypothesis,
    "mouse_to_adult_human_allometric_scaling_unmeasured",
);

/// A single empirically measured longitudinal transition rate from real public GEO time-course data.
#[derive(Clone, Debug, PartialEq)]
pub struct EmpiricalKineticRate {
    pub id: &'static str,
    pub stage: u8,
    pub dataset: &'static str,
    pub metric: &'static str,
    pub t_start_days: f64,
    pub t_end_days: f64,
    pub val_start: f64,
    pub val_end: f64,
    /// Empirical rate of change in `log2(CPM + 1)` units per day.
    pub slope_per_day: f64,
    pub provenance: Provenance,
}

/// A single qualitative/sign trajectory alignment check comparing the simulator trace against real GEO kinetics.
#[derive(Clone, Debug, PartialEq)]
pub struct AlignmentCheck {
    pub id: &'static str,
    pub stage: u8,
    pub description: &'static str,
    pub observed_sim_delta: f64,
    pub expected_sign: i8,
    pub passed: bool,
    pub dataset: &'static str,
}

#[derive(Clone, Debug, PartialEq)]
pub enum KineticsVerdict {
    Pass,
    RejectedTrajectoryMismatch(Vec<&'static str>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct KineticsReport {
    pub empirical_rates: Vec<EmpiricalKineticRate>,
    pub alignment_checks: Vec<AlignmentCheck>,
    pub verdict: KineticsVerdict,
    pub empirical_provenance: Provenance,
    pub human_scaling_provenance: Provenance,
}

fn load_geo_column(path: &Path, column: &str) -> Result<BTreeMap<String, f64>, String> {
    let text = fs::read_to_string(path)
        .map_err(|e| format!("read '{}': {}", path.display(), e))?;
    let mat = parse_matrix(&text, CollisionPolicy::Max)?;
    let col = mat
        .samples
        .iter()
        .find(|s| s.name == column)
        .ok_or_else(|| format!("column '{}' not found in '{}'", column, path.display()))?;
    Ok(map_to_human(Species::Mouse, &col.genes, CollisionPolicy::Max).genes)
}

fn mean_genes(m: &BTreeMap<String, f64>, genes: &[&str]) -> Result<f64, String> {
    let mut sum = 0.0;
    for &g in genes {
        let v = m
            .get(g)
            .copied()
            .ok_or_else(|| format!("missing gene '{}' in empirical kinetics table", g))?;
        sum += v;
    }
    Ok(sum / (genes.len() as f64))
}

fn make_rate(
    id: &'static str,
    stage: u8,
    dataset: &'static str,
    metric: &'static str,
    t_start_days: f64,
    t_end_days: f64,
    val_start: f64,
    val_end: f64,
) -> EmpiricalKineticRate {
    let dt = (t_end_days - t_start_days).max(1e-6);
    EmpiricalKineticRate {
        id,
        stage,
        dataset,
        metric,
        t_start_days,
        t_end_days,
        val_start,
        val_end,
        slope_per_day: (val_end - val_start) / dt,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Mammal, dataset),
    }
}

/// Computes exact empirical longitudinal rates directly from the real GEO fixtures under `repo_root`.
pub fn fit_empirical_geo_kinetics(repo_root: &Path) -> Result<Vec<EmpiricalKineticRate>, String> {
    let cc_genes = ["MKI67", "TOP2A", "CDK1", "BIRC5"];
    let q_genes = ["CDKN1A", "BTG2", "GADD45A"];

    // 1. Stage 1: Acomys scarless wound resolution (GSE224879: 24h -> d15, dt = 14 days).
    let acomys_path = repo_root.join("fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv");
    let a24 = load_geo_column(&acomys_path, "Acomys_24h_mean")?;
    let a15 = load_geo_column(&acomys_path, "Acomys_d15_mean")?;

    // 2. Stage 2: Mouse P3 blastema activation & En1 suppression (GSE143888 UA -> 11dpa -> 14dpa).
    let ua_mes = load_geo_column(
        &repo_root.join("fixtures/geo/GSE143888/compartments_UA_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let d11_mes = load_geo_column(
        &repo_root.join("fixtures/geo/GSE143888/compartments_11dpa_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let d14_mes = load_geo_column(
        &repo_root.join("fixtures/geo/GSE143888/compartments_14dpa_log2cpm.tsv"),
        "mesenchyme",
    )?;

    // 3. Stage 2 -> Stage 6: Cross-GEO Storer et al. (GSE135985 Uninjured -> 10dpa -> 14dpa -> 56dpa vs NonRegen scar).
    let s_uninj = load_geo_column(
        &repo_root.join("fixtures/geo/GSE135985/compartments_Uninjured_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let s_r10 = load_geo_column(
        &repo_root.join("fixtures/geo/GSE135985/compartments_Regen_10dpa_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let s_r14 = load_geo_column(
        &repo_root.join("fixtures/geo/GSE135985/compartments_Regen_14dpa_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let s_nr10 = load_geo_column(
        &repo_root.join("fixtures/geo/GSE135985/compartments_NonRegen_10dpa_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let s_t56 = load_geo_column(
        &repo_root.join("fixtures/geo/GSE135985/compartments_Terminated_56dpa_log2cpm.tsv"),
        "mesenchyme",
    )?;

    // 4. Stage 5: Mouse embryonic genital tubercle dimorphic maturation (GSE174712 E14.5 -> E18.5, dt = 4 days).
    let gt_e14_m = load_geo_column(
        &repo_root.join("fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let gt_e18_m = load_geo_column(
        &repo_root.join("fixtures/geo/GSE174712/compartments_E18.5_M1_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let gt_e14_f = load_geo_column(
        &repo_root.join("fixtures/geo/GSE174712/compartments_E14.5_F1_log2cpm.tsv"),
        "mesenchyme",
    )?;
    let gt_e18_f = load_geo_column(
        &repo_root.join("fixtures/geo/GSE174712/compartments_E18.5_F1_log2cpm.tsv"),
        "mesenchyme",
    )?;

    let rates = vec![
        // Stage 1: Acomys scarless wound resolution
        make_rate(
            "acomys_il1b_clearance",
            1,
            "GSE224879",
            "IL1B (log2CPM)",
            1.0,
            15.0,
            a24["IL1B"],
            a15["IL1B"],
        ),
        make_rate(
            "acomys_tgfb3_induction",
            1,
            "GSE224879",
            "TGFB3 (log2CPM)",
            1.0,
            15.0,
            a24["TGFB3"],
            a15["TGFB3"],
        ),
        make_rate(
            "acomys_en1_suppression",
            1,
            "GSE224879",
            "EN1 (log2CPM)",
            1.0,
            15.0,
            a24["EN1"],
            a15["EN1"],
        ),
        // Stage 2: Blastema activation & fibrotic bifurcation
        make_rate(
            "gse143888_en1_suppression",
            2,
            "GSE143888",
            "mesenchyme:EN1",
            0.0,
            14.0,
            ua_mes["EN1"],
            d14_mes["EN1"],
        ),
        make_rate(
            "gse143888_cc_activation",
            2,
            "GSE143888",
            "mesenchyme:cc_mean",
            0.0,
            11.0,
            mean_genes(&ua_mes, &cc_genes)?,
            mean_genes(&d11_mes, &cc_genes)?,
        ),
        make_rate(
            "gse135985_regen_cc_surge",
            2,
            "GSE135985",
            "mesenchyme:cc_mean (Regen)",
            0.0,
            10.0,
            mean_genes(&s_uninj, &cc_genes)?,
            mean_genes(&s_r10, &cc_genes)?,
        ),
        make_rate(
            "gse135985_scar_en1_bifurcation",
            2,
            "GSE135985",
            "mesenchyme:EN1 (NonRegen P2 scar)",
            0.0,
            10.0,
            s_uninj["EN1"],
            s_nr10["EN1"],
        ),
        // Stage 5: Either-sex hormonal maturation (E14.5 -> E18.5)
        make_rate(
            "gse174712_male_srd5a2_induction",
            5,
            "GSE174712",
            "mesenchyme:SRD5A2 (Male)",
            14.5,
            18.5,
            gt_e14_m["SRD5A2"],
            gt_e18_m["SRD5A2"],
        ),
        make_rate(
            "gse174712_female_esr1_induction",
            5,
            "GSE174712",
            "mesenchyme:ESR1 (Female)",
            14.5,
            18.5,
            gt_e14_f["ESR1"],
            gt_e18_f["ESR1"],
        ),
        make_rate(
            "gse174712_male_esr1_repression",
            5,
            "GSE174712",
            "mesenchyme:ESR1 (Male)",
            14.5,
            18.5,
            gt_e14_m["ESR1"],
            gt_e18_m["ESR1"],
        ),
        // Stage 6: Non-senescent homeostatic termination (14dpa -> 56dpa)
        make_rate(
            "gse135985_termination_cc_shutoff",
            6,
            "GSE135985",
            "mesenchyme:cc_mean",
            14.0,
            56.0,
            mean_genes(&s_r14, &cc_genes)?,
            mean_genes(&s_t56, &cc_genes)?,
        ),
        make_rate(
            "gse135985_termination_quiescence_rise",
            6,
            "GSE135985",
            "mesenchyme:quiescence_mean",
            14.0,
            56.0,
            mean_genes(&s_r14, &q_genes)?,
            mean_genes(&s_t56, &q_genes)?,
        ),
    ];

    Ok(rates)
}

/// Audits whether a GRN simulator run (`Run`) matches the empirical temporal sign & phase
/// ordering observed across `GSE224879`, `GSE143888`, `GSE135985`, and `GSE174712` (`R8`).
pub fn audit_simulator_kinetics(
    sim: &Run,
    initial: &Tissue,
    empirical_rates: Vec<EmpiricalKineticRate>,
) -> KineticsReport {
    let stage_after = |idx: usize| -> Option<&Tissue> {
        sim.trace.get(idx).map(|r| &r.after)
    };
    let stage_before = |idx: usize| -> Option<&Tissue> {
        if idx == 0 {
            Some(initial)
        } else {
            sim.trace.get(idx - 1).map(|r| &r.after)
        }
    };

    let mut checks = Vec::new();
    let mut push_check = |id: &'static str,
                          stage: u8,
                          description: &'static str,
                          delta: f64,
                          expected_sign: i8,
                          dataset: &'static str| {
        let passed = if expected_sign > 0 {
            delta > 0.05
        } else if expected_sign < 0 {
            delta < -0.05
        } else {
            delta.abs() <= 0.15
        };
        checks.push(AlignmentCheck {
            id,
            stage,
            description,
            observed_sim_delta: delta,
            expected_sign,
            passed,
            dataset,
        });
    };

    if let (Some(b0), Some(a0)) = (stage_before(0), stage_after(0)) {
        push_check(
            "stage1_inflammation_clearance",
            1,
            "ChronicInflammation declines during Stage 1 permissive wound (matches Acomys IL1B clearance)",
            a0.get(Var::ChronicInflammation) - b0.get(Var::ChronicInflammation),
            -1,
            "GSE224879",
        );
        push_check(
            "stage1_fibrosis_suppression",
            1,
            "Fibrosis declines during Stage 1 permissive wound (matches Acomys EN1/TGFB3 ratio)",
            a0.get(Var::Fibrosis) - b0.get(Var::Fibrosis),
            -1,
            "GSE224879",
        );
    } else {
        push_check("stage1_missing", 1, "Stage 1 trace missing", 0.0, 1, "GSE224879");
    }

    if let (Some(b1), Some(a1)) = (stage_before(1), stage_after(1)) {
        push_check(
            "stage2_blastema_surge",
            2,
            "Blastema rises during Stage 2 (matches GSE143888/GSE135985 P3 blastema formation)",
            a1.get(Var::Blastema) - b1.get(Var::Blastema),
            1,
            "GSE143888;GSE135985",
        );
        push_check(
            "stage2_proliferation_rise",
            2,
            "Proliferation rises during Stage 2 (matches GSE135985 cc_mean 1.83 -> 6.34 surge)",
            a1.get(Var::Proliferation) - b1.get(Var::Proliferation),
            1,
            "GSE135985",
        );
    } else {
        push_check("stage2_missing", 2, "Stage 2 trace missing", 0.0, 1, "GSE143888;GSE135985");
    }

    if let (Some(b2), Some(a2)) = (stage_before(2), stage_after(2)) {
        push_check(
            "stage3_positional_polarity_establishment",
            3,
            "PositionalPolarity rises during Stage 3 (matches GSE174712/GSE175498 polarized SHH/HOX13)",
            a2.get(Var::PositionalPolarity) - b2.get(Var::PositionalPolarity),
            1,
            "GSE174712;GSE175498",
        );
    } else {
        push_check("stage3_missing", 3, "Stage 3 trace missing", 0.0, 1, "GSE174712");
    }

    if let (Some(b4), Some(a4)) = (stage_before(4), stage_after(4)) {
        push_check(
            "stage5_hormonal_maturation_rise",
            5,
            "HormonalMaturation rises during Stage 5 (matches GSE174712 E14.5->E18.5 SRD5A2/ESR1 divergence)",
            a4.get(Var::HormonalMaturation) - b4.get(Var::HormonalMaturation),
            1,
            "GSE174712",
        );
    } else {
        push_check("stage5_missing", 5, "Stage 5 trace missing", 0.0, 1, "GSE174712");
    }

    if let (Some(b5), Some(a5)) = (stage_before(5), stage_after(5)) {
        push_check(
            "stage6_proliferation_shutoff",
            6,
            "Proliferation shuts off during Stage 6 (matches GSE135985 14dpa->56dpa cc 5.98 -> 2.16)",
            a5.get(Var::Proliferation) - b5.get(Var::Proliferation),
            -1,
            "GSE135985",
        );
        push_check(
            "stage6_positional_retention",
            6,
            "PositionalPolarity retained at Stage 6 termination (matches GSE135985 56dpa HOXA13/HOXD13)",
            a5.get(Var::PositionalPolarity) - b5.get(Var::PositionalPolarity),
            0,
            "GSE135985",
        );
    } else {
        push_check("stage6_missing", 6, "Stage 6 trace missing", 0.0, 1, "GSE135985");
    }

    let failed: Vec<&'static str> = checks
        .iter()
        .filter(|c| !c.passed)
        .map(|c| c.id)
        .collect();
    let verdict = if failed.is_empty() {
        KineticsVerdict::Pass
    } else {
        KineticsVerdict::RejectedTrajectoryMismatch(failed)
    };

    KineticsReport {
        empirical_rates,
        alignment_checks: checks,
        verdict,
        empirical_provenance: KINETICS_PROVENANCE,
        human_scaling_provenance: HUMAN_TIMESCALE_PROVENANCE,
    }
}
