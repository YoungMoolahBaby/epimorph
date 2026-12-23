use epimorph::signature::{evaluate_stage_signature, ExpressionProfile, SignatureVerdict, StageGate};
use epimorph::Cond::{AtLeast, AtMost};
use epimorph::Evidence::Hypothesis;
use epimorph::{program, run, Effect, Failure, Provenance, Tissue, Var};

// --- Core reference & structural tests ---

#[test]
fn reference_program_completes_from_a_stump_and_tracks_provenance() {
    let p = program::reference();
    let r = run(&p, Tissue::stump());
    assert_eq!(r.result, Ok(()), "expected reference run to succeed, got {:?}", r.result);
    assert_eq!(r.trace.len(), 6);
    assert!(r.total_days > 0);
    assert!(r.end.get(Var::Size) >= 0.95);
    assert!(r.end.get(Var::PositionalPolarity) >= 0.85);
    assert!(r.end.get(Var::Proliferation) <= program::ADULT_BASELINE);
    assert!(r.end.get(Var::SenescenceSasp) <= 0.15);
    assert!(r.end.get(Var::GenomicInstability) <= program::GENOMIC_INSTABILITY_CEILING);
    // Provenance honesty (R9): program must explicitly carry both empirical and hypothesized items.
    assert!(r.evidence.human > 0);
    assert!(r.evidence.mammal > 0);
    assert!(r.evidence.hypothesis > 0);
}

#[test]
fn a_blastema_cannot_form_over_a_scar() {
    let mut p = program::reference();
    p.stages.remove(0);
    match run(&p, Tissue::stump()).result {
        Err(Failure::Blocked { stage, unmet }) => {
            assert_eq!(stage, "blastema");
            assert_eq!(unmet, AtMost(Var::Fibrosis, 0.15));
        }
        other => panic!("expected blastema to be blocked by fibrosis, got {:?}", other),
    }
}

#[test]
fn a_denervated_stump_cannot_form_a_blastema() {
    let mut start = Tissue::stump();
    start.set(Var::Innervation, 0.0);
    match run(&program::reference(), start).result {
        Err(Failure::Blocked { stage, unmet }) => {
            assert_eq!(stage, "blastema");
            assert_eq!(unmet, AtLeast(Var::Innervation, 0.30));
        }
        other => panic!("expected blastema to be blocked by denervation, got {:?}", other),
    }
}

#[test]
fn a_program_without_termination_is_rejected() {
    let mut p = program::reference();
    p.stages.pop();
    match run(&p, Tissue::stump()).result {
        Err(Failure::Incomplete { .. }) => {}
        other => panic!("expected an incomplete run, got {:?}", other),
    }
}

#[test]
fn runaway_proliferation_aborts() {
    let mut p = program::reference();
    for e in &mut p.stages[1].effects {
        if e.var == Var::Proliferation {
            e.toward = 1.0;
            e.rate_per_day = 0.9;
        }
    }
    match run(&p, Tissue::stump()).result {
        Err(Failure::Aborted { stage, violated }) => {
            assert_eq!(stage, "blastema");
            assert_eq!(violated, AtMost(Var::Proliferation, program::PROLIFERATION_CEILING));
        }
        other => panic!("expected an abort on runaway proliferation, got {:?}", other),
    }
}

#[test]
fn continuous_pluripotency_teratoma_escape_aborts() {
    let mut p = program::reference();
    for e in &mut p.stages[1].effects {
        if e.var == Var::Pluripotency {
            e.toward = 0.50;
            e.rate_per_day = 0.30;
        }
    }
    match run(&p, Tissue::stump()).result {
        Err(Failure::Aborted { stage, violated }) => {
            assert_eq!(stage, "blastema");
            assert_eq!(violated, AtMost(Var::Pluripotency, program::PLURIPOTENCY_CEILING));
        }
        other => panic!("expected an abort on teratoma/pluripotency escape, got {:?}", other),
    }
}

#[test]
fn a_stage_that_cannot_reach_its_exit_proxy_stalls() {
    let mut p = program::reference();
    p.stages[2].effects.clear();
    match run(&p, Tissue::stump()).result {
        Err(Failure::Stalled { stage }) => assert_eq!(stage, "patterning"),
        other => panic!("expected patterning to stall, got {:?}", other),
    }
}

// --- Red-team Goodhart mimic tests (R8): every stage must reject biological mimics ---

#[test]
fn goodhart_stage1_chronic_ulcer_mimic_is_caught() {
    // Intervention crushes fibrosis (control proxy passes) without establishing a signaling wound epidermis.
    let mut p = program::reference();
    p.stages[0].effects.retain(|e| e.var != Var::WoundEpidermis);
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "permissive wound");
            assert!(mimic.contains("ulcer"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtLeast(Var::WoundEpidermis, 0.65));
        }
        other => panic!("expected Goodharted ulcer rejection, got {:?}", other),
    }
}

#[test]
fn goodhart_stage2_sub_abort_pluripotency_drift_is_caught_by_holdout_audit() {
    // Pluripotency rises to 0.08: below the global 0.10 abort ceiling, but violating Stage 2's 0.05 holdout audit.
    let mut p = program::reference();
    for e in &mut p.stages[1].effects {
        if e.var == Var::Pluripotency {
            e.toward = 0.08;
            e.rate_per_day = 0.40;
        }
    }
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "blastema");
            assert!(mimic.contains("teratoma"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtMost(Var::Pluripotency, 0.05));
        }
        other => panic!("expected Goodharted teratoma drift rejection, got {:?}", other),
    }
}

#[test]
fn goodhart_stage2_dysplastic_lineage_loss_is_caught() {
    // Blastema progenitors expand while somatic lineage fidelity collapses (dysplasia / sarcoma mimic).
    let mut p = program::reference();
    for e in &mut p.stages[1].effects {
        if e.var == Var::LineageFidelity {
            e.toward = 0.50;
            e.rate_per_day = 0.35;
        }
    }
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "blastema");
            assert!(mimic.contains("dysplastic"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtLeast(Var::LineageFidelity, 0.75));
        }
        other => panic!("expected Goodharted dysplastic lineage-loss rejection, got {:?}", other),
    }
}

#[test]
fn goodhart_stage3_uniform_morphogen_flat_blob_is_caught() {
    // Bulk SHH/HOXA13/WNT5A hits target mean, but spatial polarity stays flat (uniform ectopic overexpression).
    let mut p = program::reference();
    p.stages[2].effects.retain(|e| e.var != Var::PositionalPolarity);
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "patterning");
            assert!(mimic.contains("flat"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtLeast(Var::PositionalPolarity, 0.85));
        }
        other => panic!("expected Goodharted flat-blob rejection, got {:?}", other),
    }
}

#[test]
fn goodhart_stage4_ischemic_unperfused_outgrowth_is_caught() {
    // Volume grows past 0.40 while microvascular perfusion collapses (edematous / ischemic mass).
    let mut p = program::reference();
    for e in &mut p.stages[3].effects {
        if e.var == Var::VascularPerfusion {
            e.toward = 0.45;
            e.rate_per_day = 0.20;
        }
    }
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "outgrowth");
            assert!(mimic.contains("ischemic"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtLeast(Var::VascularPerfusion, 0.75));
        }
        other => panic!("expected Goodharted ischemic-mass rejection, got {:?}", other),
    }
}

#[test]
fn goodhart_stage5_non_functional_hypertrophy_is_caught() {
    // Adult volume is reached without activating AR/SRD5A2/MAFB hormonal transcriptional maturation.
    let mut p = program::reference();
    p.stages[4].effects.retain(|e| e.var != Var::HormonalMaturation);
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "maturation");
            assert!(mimic.contains("hypertrophy"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtLeast(Var::HormonalMaturation, 0.80));
        }
        other => panic!("expected Goodharted hypertrophy rejection, got {:?}", other),
    }
}

#[test]
fn goodhart_stage6_senescent_sasp_false_termination_is_caught() {
    // Proliferation and blastema drop to baseline via pathological CDKN2A/SASP senescence instead of homeostasis.
    let mut p = program::reference();
    p.stages[5].effects.retain(|e| e.var != Var::SenescenceSasp);
    p.stages[5].effects.push(Effect {
        var: Var::SenescenceSasp,
        toward: 0.55,
        rate_per_day: 0.40,
        provenance: Provenance::new(Hypothesis, "adversarial_sasp_mimic"),
    });
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "termination");
            assert!(mimic.contains("senescent"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtMost(Var::SenescenceSasp, 0.15));
        }
        other => panic!("expected Goodharted SASP false-termination rejection, got {:?}", other),
    }
}

// --- Bioinformatics gene-signature & cell-cycle Goodhart tests ---

#[test]
fn bioinfo_genuine_blastema_expression_profile_passes() {
    let blastema = ExpressionProfile::new().with_genes(&[
        ("PRRX1", 0.85),
        ("MSX1", 0.80),
        ("MSX2", 0.75),
        ("PDGFRA", 0.82),
        ("LEF1", 0.78),
        ("AXIN2", 0.70),
        ("MKI67", 0.65),
        ("TOP2A", 0.60),
        ("CDK1", 0.55),
        ("PCNA", 0.60),
        ("BIRC5", 0.50),
        // Exclusion panels stay low
        ("POU5F1", 0.01),
        ("NANOG", 0.00),
        ("MYC", 0.20),
        ("COL1A1", 0.15),
    ]);
    let audit = evaluate_stage_signature(StageGate::Blastema, &blastema);
    assert_eq!(audit.verdict, SignatureVerdict::Pass);
    assert!(audit.identity_score >= 0.75);
}

#[test]
fn bioinfo_sarcoma_cell_cycle_confounder_is_rejected() {
    // Rapidly dividing tumor cells inflate MKI67/TOP2A/CDK1/PCNA/BIRC5 so naive score >= 0.60,
    // while true blastema identity (PRRX1/MSX1/MSX2/PDGFRA/LEF1/AXIN2) is weak.
    let sarcoma = ExpressionProfile::new().with_genes(&[
        ("MKI67", 0.98),
        ("TOP2A", 0.96),
        ("CDK1", 0.95),
        ("PCNA", 0.94),
        ("BIRC5", 0.92),
        ("PRRX1", 0.50),
        ("MSX1", 0.35),
        ("MSX2", 0.25),
        ("PDGFRA", 0.50),
        ("LEF1", 0.20),
        ("AXIN2", 0.20),
    ]);
    let audit = evaluate_stage_signature(StageGate::Blastema, &sarcoma);
    assert!(audit.naive_score >= 0.60, "naive score should be fooled: {}", audit.naive_score);
    match audit.verdict {
        SignatureVerdict::RejectedCellCycleConfounded {
            naive_score,
            identity_score,
            cell_cycle_score,
        } => {
            assert!(naive_score >= 0.60);
            assert!(identity_score < 0.60);
            assert!(cell_cycle_score > 0.90);
        }
        other => panic!("expected cell-cycle confounder rejection, got {:?}", other),
    }
}

#[test]
fn bioinfo_teratoma_pluripotency_exclusion_is_rejected() {
    let teratoma = ExpressionProfile::new().with_genes(&[
        ("PRRX1", 0.75),
        ("MSX1", 0.75),
        ("MSX2", 0.70),
        ("PDGFRA", 0.70),
        ("LEF1", 0.75),
        ("AXIN2", 0.70),
        ("POU5F1", 0.85),
        ("NANOG", 0.80),
        ("LIN28A", 0.75),
        ("DNMT3B", 0.70),
    ]);
    let audit = evaluate_stage_signature(StageGate::Blastema, &teratoma);
    match audit.verdict {
        SignatureVerdict::RejectedExclusionTriggered(hits) => {
            assert!(hits.iter().any(|h| h.panel == "pluripotency_teratoma_escape"));
        }
        other => panic!("expected pluripotency exclusion rejection, got {:?}", other),
    }
}

#[test]
fn bioinfo_patterning_flat_spatial_gradient_is_rejected() {
    let flat_blob = ExpressionProfile::new()
        .with_genes(&[
            ("SHH", 0.90),
            ("PTCH1", 0.85),
            ("GLI1", 0.85),
            ("WNT5A", 0.88),
            ("HOXA13", 0.92),
            ("HOXD13", 0.90),
        ])
        .with_spatial_polarity(0.20);
    let audit = evaluate_stage_signature(StageGate::Patterning, &flat_blob);
    match audit.verdict {
        SignatureVerdict::RejectedFlatSpatialGradient { spatial_polarity, .. } => {
            assert_eq!(spatial_polarity, Some(0.20));
        }
        other => panic!("expected flat spatial gradient rejection, got {:?}", other),
    }

    let polarized = flat_blob.with_spatial_polarity(0.90);
    assert_eq!(
        evaluate_stage_signature(StageGate::Patterning, &polarized).verdict,
        SignatureVerdict::Pass
    );
}

#[test]
fn bioinfo_sasp_senescent_termination_is_rejected() {
    let senescent = ExpressionProfile::new().with_genes(&[
        ("LATS1", 0.80),
        ("LATS2", 0.80),
        ("TP53", 0.85),
        ("CDKN1A", 0.90),
        ("DKK1", 0.75),
        // Cell cycle is low, mimicking termination, but SASP is high:
        ("MKI67", 0.02),
        ("CDKN2A", 0.85),
        ("IL6", 0.80),
        ("CXCL8", 0.75),
        ("MMP3", 0.70),
    ]);
    let audit = evaluate_stage_signature(StageGate::Termination, &senescent);
    match audit.verdict {
        SignatureVerdict::RejectedExclusionTriggered(hits) => {
            assert!(hits.iter().any(|h| h.panel == "senescence_sasp"));
        }
        other => panic!("expected SASP senescence rejection, got {:?}", other),
    }
}

#[test]
fn bioinfo_delimited_csv_tsv_ingestion_parses_and_evaluates() {
    let csv = "\
# Pseudobulk scaled profile (Stage 3 polarized patterning)
gene,value
SHH,0.88
PTCH1,0.82
GLI1,0.80
WNT5A,0.85
HOXA13,0.90
HOXD13,0.87
SPATIAL_POLARITY,0.91
";
    let profile = ExpressionProfile::from_delimited(csv).expect("valid csv");
    let audit = evaluate_stage_signature(StageGate::Patterning, &profile);
    assert_eq!(audit.verdict, SignatureVerdict::Pass);
}
