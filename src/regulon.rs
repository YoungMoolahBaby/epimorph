//! Signed directed TF->target regulon activity evaluator (`R8`, `R9`).
//!
//! Defends against "silent transgene" Goodharting: overexpressing a master TF mRNA (`LEF1`, `GLI1`,
//! `AR`, `ESR1`) without downstream target-gene execution (e.g., due to closed chromatin or missing
//! ligand) is explicitly rejected as `RegulonVerdict::RejectedDiscordant`.
//! Post-translationally gated regulators (`TP53`, `YAP1`) are scored strictly through their signed
//! downstream transcriptional targets without relying on raw TF mRNA abundance.

use crate::signature::{ExpressionProfile, HormonalAxis, StageGate};
use crate::{Evidence, Provenance};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeSign {
    /// Target should be expressed when regulon is active (`contribution = weight * expr`).
    Activate,
    /// Target should be repressed when regulon is active (`contribution = weight * (1.0 - expr)`).
    Repress,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RegulonEdge {
    pub target: &'static str,
    pub weight: f64,
    pub sign: EdgeSign,
    /// When true on an active regulon, this canonical direct target cannot be dormant (`contrib < 0.35`)
    /// even if sibling targets lift the weighted mean above threshold.
    pub essential: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Regulon {
    pub name: &'static str,
    pub tf: &'static str,
    /// True when TF mRNA abundance can be checked for TF-vs-target discordance (false for
    /// post-translationally regulated proteins like TP53 and YAP1).
    pub tf_transcript_checked: bool,
    pub targets: &'static [RegulonEdge],
    pub provenance: Provenance,
}

/// Fibrotic YAP/TEAD + TGF-beta transcriptional output regulon (must stay LOW in Stage 1).
pub const YAP_TEAD_FIBROSIS_REGULON: Regulon = Regulon {
    name: "yap_tead_fibrosis_output",
    tf: "YAP1",
    tf_transcript_checked: false,
    targets: &[
        RegulonEdge { target: "CCN2", weight: 1.5, sign: EdgeSign::Activate, essential: true },
        RegulonEdge { target: "SERPINE1", weight: 1.2, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "POSTN", weight: 1.0, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "COL1A1", weight: 1.0, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "ACTA2", weight: 1.0, sign: EdgeSign::Activate, essential: false },
    ],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "mascharak2021"),
};

/// Canonical Wnt/LEF1 mesenchymal blastema regulon (strictly disjoint from cell-cycle confounders).
pub const WNT_LEF1_BLASTEMA_REGULON: Regulon = Regulon {
    name: "wnt_lef1_blastema",
    tf: "LEF1",
    tf_transcript_checked: true,
    targets: &[
        RegulonEdge { target: "AXIN2", weight: 1.5, sign: EdgeSign::Activate, essential: true },
        RegulonEdge { target: "MSX1", weight: 1.2, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "MSX2", weight: 1.0, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "PRRX1", weight: 1.2, sign: EdgeSign::Activate, essential: true },
    ],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "storer2020;johnson2020;gerber2018"),
};

/// Shh->GLI1 genital tubercle patterning regulon (strictly disjoint from cell-cycle confounders).
pub const SHH_GLI1_PATTERNING_REGULON: Regulon = Regulon {
    name: "shh_gli1_patterning",
    tf: "GLI1",
    tf_transcript_checked: true,
    targets: &[
        RegulonEdge { target: "PTCH1", weight: 1.5, sign: EdgeSign::Activate, essential: true },
        RegulonEdge { target: "WNT5A", weight: 1.2, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "HOXA13", weight: 1.3, sign: EdgeSign::Activate, essential: true },
        RegulonEdge { target: "HOXD13", weight: 1.2, sign: EdgeSign::Activate, essential: false },
    ],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "cohn2011;rinn2006"),
};

/// Androgen-receptor transcriptional execution regulon (catches unliganded AR mRNA and missing MAFB).
pub const AR_MATURATION_REGULON: Regulon = Regulon {
    name: "ar_mafb_maturation",
    tf: "AR",
    tf_transcript_checked: true,
    targets: &[
        RegulonEdge { target: "MAFB", weight: 1.6, sign: EdgeSign::Activate, essential: true },
        RegulonEdge { target: "SRD5A2", weight: 1.2, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "IGF1", weight: 1.0, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "IGF1R", weight: 1.0, sign: EdgeSign::Activate, essential: false },
    ],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "cunha2019;suzuki2014"),
};

/// Estrogen-receptor transcriptional execution regulon (either-sex spec support).
pub const ESR1_MATURATION_REGULON: Regulon = Regulon {
    name: "esr1_maturation",
    tf: "ESR1",
    tf_transcript_checked: true,
    targets: &[
        RegulonEdge { target: "PGR", weight: 1.5, sign: EdgeSign::Activate, essential: true },
        RegulonEdge { target: "ESR2", weight: 1.0, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "IGF1", weight: 1.0, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "IGF1R", weight: 1.0, sign: EdgeSign::Activate, essential: false },
    ],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "cunha2019"),
};

/// p53 homeostatic quiescence regulon: requires BOTH quiescence target activation AND mitotic target repression.
pub const P53_QUIESCENCE_REGULON: Regulon = Regulon {
    name: "p53_homeostatic_quiescence",
    tf: "TP53",
    tf_transcript_checked: false,
    targets: &[
        RegulonEdge { target: "CDKN1A", weight: 1.5, sign: EdgeSign::Activate, essential: true },
        RegulonEdge { target: "BTG2", weight: 1.2, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "GADD45A", weight: 1.0, sign: EdgeSign::Activate, essential: false },
        RegulonEdge { target: "MKI67", weight: 1.5, sign: EdgeSign::Repress, essential: true },
        RegulonEdge { target: "TOP2A", weight: 1.2, sign: EdgeSign::Repress, essential: false },
        RegulonEdge { target: "CDK1", weight: 1.2, sign: EdgeSign::Repress, essential: false },
    ],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "p53_wnt_quiescence_targets"),
};

pub const ALL_REGULONS: &[&Regulon] = &[
    &YAP_TEAD_FIBROSIS_REGULON,
    &WNT_LEF1_BLASTEMA_REGULON,
    &SHH_GLI1_PATTERNING_REGULON,
    &AR_MATURATION_REGULON,
    &ESR1_MATURATION_REGULON,
    &P53_QUIESCENCE_REGULON,
];

/// Expected direction of a regulon at a stage gate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RegulonRequirement {
    ActiveAtLeast(f64),
    RepressedAtMost(f64),
}

#[derive(Clone, Debug, PartialEq)]
pub enum RegulonVerdict {
    Pass,
    RejectedMissingTargets {
        regulon: &'static str,
        missing: Vec<&'static str>,
    },
    /// TF mRNA is strongly elevated, but its downstream target regulon is inactive (silent transgene /
    /// unliganded receptor / closed chromatin).
    RejectedDiscordant {
        regulon: &'static str,
        tf: &'static str,
        tf_expr: f64,
        activity: f64,
    },
    /// Weighted mean passed, but a canonical direct effector (e.g., MAFB, PTCH1, AXIN2, CDKN1A) failed.
    RejectedEssentialTargetFailed {
        regulon: &'static str,
        target: &'static str,
        contribution: f64,
        min_required: f64,
    },
    RejectedActivityOutOfBounds {
        regulon: &'static str,
        activity: f64,
        requirement: RegulonRequirement,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct RegulonAudit {
    pub regulon: &'static str,
    pub tf: &'static str,
    pub tf_expr: Option<f64>,
    pub activity: f64,
    pub verdict: RegulonVerdict,
}

/// Evaluates a single signed TF->target regulon against `profile`.
pub fn evaluate_regulon(
    reg: &Regulon,
    requirement: RegulonRequirement,
    profile: &ExpressionProfile,
) -> RegulonAudit {
    let mut missing = Vec::new();
    let mut weighted_sum = 0.0;
    let mut total_weight = 0.0;
    let mut essential_failure: Option<(&'static str, f64)> = None;
    const ESSENTIAL_FLOOR: f64 = 0.35;

    for edge in reg.targets {
        match profile.genes.get(edge.target) {
            Some(&v) => {
                let contrib = match edge.sign {
                    EdgeSign::Activate => v,
                    EdgeSign::Repress => 1.0 - v,
                };
                if edge.essential && contrib < ESSENTIAL_FLOOR && essential_failure.is_none() {
                    essential_failure = Some((edge.target, contrib));
                }
                weighted_sum += edge.weight * contrib;
                total_weight += edge.weight;
            }
            None => missing.push(edge.target),
        }
    }

    let tf_expr = profile.genes.get(reg.tf).copied();
    let activity = if total_weight > 0.0 {
        weighted_sum / total_weight
    } else {
        0.0
    };

    if !missing.is_empty() {
        return RegulonAudit {
            regulon: reg.name,
            tf: reg.tf,
            tf_expr,
            activity,
            verdict: RegulonVerdict::RejectedMissingTargets {
                regulon: reg.name,
                missing,
            },
        };
    }

    let verdict = match requirement {
        RegulonRequirement::ActiveAtLeast(min_act) => {
            if reg.tf_transcript_checked {
                if let Some(tf_val) = tf_expr {
                    if tf_val >= 0.70 && activity < 0.45 {
                        return RegulonAudit {
                            regulon: reg.name,
                            tf: reg.tf,
                            tf_expr,
                            activity,
                            verdict: RegulonVerdict::RejectedDiscordant {
                                regulon: reg.name,
                                tf: reg.tf,
                                tf_expr: tf_val,
                                activity,
                            },
                        };
                    }
                }
            }
            if activity >= min_act {
                if let Some((target, contribution)) = essential_failure {
                    RegulonVerdict::RejectedEssentialTargetFailed {
                        regulon: reg.name,
                        target,
                        contribution,
                        min_required: ESSENTIAL_FLOOR,
                    }
                } else {
                    RegulonVerdict::Pass
                }
            } else {
                RegulonVerdict::RejectedActivityOutOfBounds {
                    regulon: reg.name,
                    activity,
                    requirement,
                }
            }
        }
        RegulonRequirement::RepressedAtMost(max_act) => {
            if activity <= max_act {
                RegulonVerdict::Pass
            } else {
                RegulonVerdict::RejectedActivityOutOfBounds {
                    regulon: reg.name,
                    activity,
                    requirement,
                }
            }
        }
    };

    RegulonAudit {
        regulon: reg.name,
        tf: reg.tf,
        tf_expr,
        activity,
        verdict,
    }
}

/// Evaluates all stage-relevant signed regulons for a given `StageGate`.
pub fn evaluate_stage_regulons(gate: StageGate, profile: &ExpressionProfile) -> Vec<RegulonAudit> {
    match gate {
        StageGate::PermissiveWound => vec![evaluate_regulon(
            &YAP_TEAD_FIBROSIS_REGULON,
            RegulonRequirement::RepressedAtMost(0.25),
            profile,
        )],
        StageGate::Blastema => vec![
            evaluate_regulon(
                &WNT_LEF1_BLASTEMA_REGULON,
                RegulonRequirement::ActiveAtLeast(0.60),
                profile,
            ),
            evaluate_regulon(
                &YAP_TEAD_FIBROSIS_REGULON,
                RegulonRequirement::RepressedAtMost(0.25),
                profile,
            ),
        ],
        StageGate::Patterning => vec![evaluate_regulon(
            &SHH_GLI1_PATTERNING_REGULON,
            RegulonRequirement::ActiveAtLeast(0.65),
            profile,
        )],
        StageGate::Maturation(HormonalAxis::Androgen) => vec![
            evaluate_regulon(
                &AR_MATURATION_REGULON,
                RegulonRequirement::ActiveAtLeast(0.65),
                profile,
            ),
            evaluate_regulon(
                &YAP_TEAD_FIBROSIS_REGULON,
                RegulonRequirement::RepressedAtMost(0.25),
                profile,
            ),
        ],
        StageGate::Maturation(HormonalAxis::Estrogen) => vec![
            evaluate_regulon(
                &ESR1_MATURATION_REGULON,
                RegulonRequirement::ActiveAtLeast(0.65),
                profile,
            ),
            evaluate_regulon(
                &YAP_TEAD_FIBROSIS_REGULON,
                RegulonRequirement::RepressedAtMost(0.25),
                profile,
            ),
        ],
        StageGate::Termination => vec![evaluate_regulon(
            &P53_QUIESCENCE_REGULON,
            RegulonRequirement::ActiveAtLeast(0.75),
            profile,
        )],
    }
}
