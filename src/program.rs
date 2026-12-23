//! The reference six-stage Goodhart-gated program (see `docs/stages.md`, `docs/grn.md`, `docs/goodhart.md`).
//!
//! Structural edges and biological gates cite published studies where available; continuous kinetic rates
//! in adult human tissue remain explicitly tagged `Evidence::Hypothesis` (`R9`).

use crate::Cond::{AtLeast, AtMost};
use crate::Evidence::{Human, Hypothesis, Mammal, Vertebrate};
use crate::Var::*;
use crate::{Coupling, Effect, HoldoutAudit, Program, Provenance, Stage};

/// Proliferation above this aborts the run.
pub const PROLIFERATION_CEILING: f64 = 0.90;
/// Pluripotency escape above this aborts the run (teratoma guardrail).
pub const PLURIPOTENCY_CEILING: f64 = 0.10;
/// Cumulative genomic instability above this aborts the run.
pub const GENOMIC_INSTABILITY_CEILING: f64 = 0.25;
/// Viability below this aborts the run (necrotic tissue collapse).
pub const VIABILITY_FLOOR: f64 = 0.50;
/// Adult homeostatic baseline for proliferation and blastema progenitors.
pub const ADULT_BASELINE: f64 = 0.10;

fn eff(var: crate::Var, toward: f64, rate_per_day: f64, evidence: crate::Evidence, citation: &'static str) -> Effect {
    Effect {
        var,
        toward,
        rate_per_day,
        provenance: Provenance::new(evidence, citation),
    }
}

fn audit(
    cond: crate::Cond,
    mimic_if_failed: &'static str,
    evidence: crate::Evidence,
    citation: &'static str,
) -> HoldoutAudit {
    HoldoutAudit {
        cond,
        mimic_if_failed,
        provenance: Provenance::new(evidence, citation),
    }
}

pub fn reference() -> Program {
    Program {
        couplings: vec![
            Coupling::HillRepression {
                source: Fibrosis,
                target: WoundEpidermis,
                half_max: 0.35,
                hill_n: 2.0,
                strength: 0.08,
                provenance: Provenance::new(Mammal, "mascharak2021;tomasso_acomys"),
            },
            Coupling::HillRepression {
                source: Fibrosis,
                target: Blastema,
                half_max: 0.25,
                hill_n: 2.0,
                strength: 0.10,
                provenance: Provenance::new(Vertebrate, "scar_blocks_blastema"),
            },
            Coupling::SupplyDeficitDecay {
                demand: Size,
                supply: VascularPerfusion,
                target: Viability,
                margin: 0.10,
                strength: 0.18,
                provenance: Provenance::new(Human, "o2_diffusion_limit_200um"),
            },
            Coupling::ReplicationStress {
                proliferation_threshold: 0.25,
                base_rate: 0.0004,
                fidelity_penalty: 0.04,
                pluripotency_penalty: 0.08,
                provenance: Provenance::new(Human, "replication_stress_oncogenesis"),
            },
            Coupling::SaspFeedback {
                threshold: 0.20,
                fibrosis_rate: 0.05,
                viability_decay: 0.04,
                provenance: Provenance::new(Human, "sasp_inflammaging"),
            },
        ],
        stages: vec![
            Stage {
                name: "permissive wound",
                entry: vec![AtLeast(Viability, 0.70)],
                effects: vec![
                    eff(Fibrosis, 0.02, 0.22, Mammal, "mascharak2021;tomasso_acomys"),
                    eff(WoundEpidermis, 0.85, 0.25, Hypothesis, "human_wound_epidermis_kinetics"),
                    eff(Viability, 0.95, 0.10, Hypothesis, "wound_viability_support"),
                ],
                exit_proxies: vec![AtMost(Fibrosis, 0.15)],
                holdout_audits: vec![
                    audit(
                        AtLeast(WoundEpidermis, 0.65),
                        "chronic non-healing ulcer / absent signaling wound epidermis",
                        Vertebrate,
                        "signaling_wound_epidermis",
                    ),
                    audit(
                        AtLeast(Viability, 0.80),
                        "necrotic or ischemic wound mimicking low fibrosis",
                        Human,
                        "viable_wound_bed",
                    ),
                ],
                max_days: 30,
                audit_grace_days: 10,
            },
            Stage {
                name: "blastema",
                entry: vec![
                    AtMost(Fibrosis, 0.15),
                    AtLeast(WoundEpidermis, 0.65),
                    AtLeast(Innervation, 0.30),
                ],
                effects: vec![
                    eff(Blastema, 0.80, 0.15, Hypothesis, "human_blastema_induction"),
                    eff(Proliferation, 0.55, 0.20, Hypothesis, "bounded_blastema_mitosis"),
                    eff(LineageFidelity, 0.92, 0.10, Mammal, "johnson2020;storer2020"),
                    eff(Pluripotency, 0.01, 0.10, Mammal, "ocampo2016"),
                ],
                exit_proxies: vec![AtLeast(Blastema, 0.60)],
                holdout_audits: vec![
                    audit(
                        AtMost(Pluripotency, 0.05),
                        "teratoma / full-pluripotency drift",
                        Mammal,
                        "ocampo2016",
                    ),
                    audit(
                        AtLeast(LineageFidelity, 0.75),
                        "dysplastic / sarcoma-like loss of lineage identity",
                        Mammal,
                        "johnson2020",
                    ),
                    audit(
                        AtMost(GenomicInstability, 0.15),
                        "genomic instability / pre-malignant replication stress",
                        Human,
                        "oncogenic_guardrail",
                    ),
                ],
                max_days: 45,
                audit_grace_days: 10,
            },
            Stage {
                name: "patterning",
                entry: vec![AtLeast(Blastema, 0.60), AtLeast(LineageFidelity, 0.75)],
                effects: vec![
                    eff(MorphogenBulk, 0.90, 0.15, Mammal, "cohn2011"),
                    eff(PositionalPolarity, 0.95, 0.14, Hypothesis, "human_hox_gradient_self_org"),
                    eff(Blastema, 0.72, 0.08, Mammal, "cohn2011;storer2020"),
                    eff(Fibrosis, 0.02, 0.10, Mammal, "mascharak2021"),
                ],
                exit_proxies: vec![AtLeast(MorphogenBulk, 0.75)],
                holdout_audits: vec![audit(
                    AtLeast(PositionalPolarity, 0.85),
                    "uniform ectopic morphogen overexpression (flat unpatterned blob)",
                    Mammal,
                    "cohn2011;rinn2006",
                )],
                max_days: 60,
                audit_grace_days: 12,
            },
            Stage {
                name: "outgrowth",
                entry: vec![AtLeast(PositionalPolarity, 0.85), AtLeast(Blastema, 0.60)],
                effects: vec![
                    eff(Size, 0.55, 0.06, Hypothesis, "human_outgrowth_kinetics"),
                    eff(VascularPerfusion, 0.92, 0.08, Hypothesis, "angiogenic_coupling"),
                    eff(Innervation, 0.92, 0.07, Vertebrate, "murugan2022"),
                ],
                exit_proxies: vec![AtLeast(Size, 0.40)],
                holdout_audits: vec![
                    audit(
                        AtLeast(VascularPerfusion, 0.75),
                        "edematous or ischemic unperfused mass",
                        Human,
                        "o2_diffusion_limit_200um",
                    ),
                    audit(
                        AtLeast(Innervation, 0.80),
                        "denervated outgrowth lacking sensory/autonomic continuity",
                        Vertebrate,
                        "murugan2022",
                    ),
                    audit(
                        AtLeast(Viability, 0.80),
                        "hypoxic / necrotic core during outgrowth",
                        Human,
                        "o2_diffusion_limit_200um",
                    ),
                ],
                max_days: 120,
                audit_grace_days: 15,
            },
            Stage {
                name: "maturation",
                entry: vec![
                    AtLeast(Size, 0.40),
                    AtLeast(VascularPerfusion, 0.75),
                    AtLeast(Innervation, 0.80),
                ],
                effects: vec![
                    eff(Size, 1.00, 0.06, Hypothesis, "local_hormonal_growth_kinetics"),
                    eff(HormonalMaturation, 0.95, 0.07, Mammal, "suzuki2014"),
                    eff(Blastema, 0.20, 0.06, Hypothesis, "progenitor_differentiation"),
                    eff(Proliferation, 0.25, 0.08, Hypothesis, "late_maturation_slowdown"),
                    eff(VascularPerfusion, 0.95, 0.06, Hypothesis, "mature_microvasculature"),
                    eff(Innervation, 0.95, 0.06, Hypothesis, "mature_innervation"),
                ],
                exit_proxies: vec![AtLeast(Size, 0.95)],
                holdout_audits: vec![
                    audit(
                        AtLeast(HormonalMaturation, 0.80),
                        "non-functional hypertrophy lacking AR/MAFB hormonal maturation",
                        Mammal,
                        "suzuki2014",
                    ),
                    audit(
                        AtMost(Fibrosis, 0.15),
                        "fibrotic hypertrophy / scar replacement",
                        Human,
                        "scar_free_requirement",
                    ),
                    audit(
                        AtLeast(VascularPerfusion, 0.85),
                        "poorly perfused adult mass",
                        Human,
                        "o2_diffusion_limit_200um",
                    ),
                    audit(
                        AtLeast(Innervation, 0.85),
                        "poorly innervated adult mass",
                        Human,
                        "functional_innervation",
                    ),
                ],
                max_days: 120,
                audit_grace_days: 15,
            },
            Stage {
                name: "termination",
                entry: vec![AtLeast(Size, 0.95), AtLeast(HormonalMaturation, 0.80)],
                effects: vec![
                    eff(Proliferation, 0.03, 0.25, Hypothesis, "hippo_p53_termination_kinetics"),
                    eff(Blastema, 0.02, 0.25, Hypothesis, "progenitor_clearance"),
                    eff(SenescenceSasp, 0.05, 0.15, Hypothesis, "non_senescent_quiescence"),
                    eff(LineageFidelity, 0.97, 0.15, Human, "adult_homeostasis"),
                ],
                exit_proxies: vec![
                    AtMost(Proliferation, ADULT_BASELINE),
                    AtMost(Blastema, ADULT_BASELINE),
                ],
                holdout_audits: vec![
                    audit(
                        AtMost(SenescenceSasp, 0.15),
                        "senescent (SASP) false termination",
                        Human,
                        "sasp_exclusion",
                    ),
                    audit(
                        AtLeast(Viability, 0.85),
                        "necrotic or apoptotic false termination",
                        Human,
                        "viable_homeostasis",
                    ),
                    audit(
                        AtLeast(Size, 0.95),
                        "tissue collapse during termination",
                        Human,
                        "retained_adult_form",
                    ),
                    audit(
                        AtLeast(PositionalPolarity, 0.85),
                        "loss of structural polarity during termination",
                        Human,
                        "retained_adult_form",
                    ),
                ],
                max_days: 45,
                audit_grace_days: 10,
            },
        ],
        invariants: vec![
            AtMost(Proliferation, PROLIFERATION_CEILING),
            AtMost(Pluripotency, PLURIPOTENCY_CEILING),
            AtMost(GenomicInstability, GENOMIC_INSTABILITY_CEILING),
            AtLeast(Viability, VIABILITY_FLOOR),
        ],
        done: vec![
            AtLeast(Size, 0.95),
            AtLeast(PositionalPolarity, 0.85),
            AtLeast(HormonalMaturation, 0.80),
            AtLeast(VascularPerfusion, 0.85),
            AtLeast(Innervation, 0.85),
            AtLeast(Viability, 0.85),
            AtMost(Fibrosis, 0.15),
            AtMost(Proliferation, ADULT_BASELINE),
            AtMost(Blastema, ADULT_BASELINE),
            AtMost(SenescenceSasp, 0.15),
            AtMost(Pluripotency, 0.05),
        ],
    }
}
