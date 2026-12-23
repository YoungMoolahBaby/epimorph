use epimorph::signature::{
    evaluate_stage_signature, ExpressionProfile, HormonalAxis, SignatureVerdict, StageGate,
    BLASTEMA_IDENTITY, CELL_CYCLE_CONFOUNDERS, CHRONIC_INFLAMMATION_EXCLUSION, FIBROSIS_EXCLUSION,
    HYPOXIA_NECROSIS_EXCLUSION, MATURATION_ANDROGEN_IDENTITY, MATURATION_ESTROGEN_IDENTITY,
    ONCOGENIC_EMT_EXCLUSION, PATTERNING_IDENTITY, PERMISSIVE_WOUND_IDENTITY, PLURIPOTENCY_EXCLUSION,
    REPARATIVE_MACROPHAGE_IDENTITY, SASP_SENESCENCE_EXCLUSION, TERMINATION_IDENTITY,
};
use epimorph::Cond::{AtLeast, AtMost};
use epimorph::Evidence::Hypothesis;
use epimorph::{program, run, Effect, Failure, Provenance, Tissue, Var};

/// Helper: builds a clean baseline profile with all exclusion & confounder panels explicitly measured low.
fn measured_clean_baseline() -> ExpressionProfile {
    ExpressionProfile::new()
        .with_panel(&CELL_CYCLE_CONFOUNDERS, 0.05)
        .with_panel(&FIBROSIS_EXCLUSION, 0.08)
        .with_panel(&CHRONIC_INFLAMMATION_EXCLUSION, 0.08)
        .with_panel(&PLURIPOTENCY_EXCLUSION, 0.01)
        .with_panel(&ONCOGENIC_EMT_EXCLUSION, 0.10)
        .with_panel(&SASP_SENESCENCE_EXCLUSION, 0.05)
        .with_panel(&HYPOXIA_NECROSIS_EXCLUSION, 0.05)
        .with_panel(&BLASTEMA_IDENTITY, 0.05)
}

// --- Core reference, provenance (R9), and Day-0 safety tests ---

#[test]
fn reference_program_completes_and_enforces_dual_axis_provenance() {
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

    // Dual-axis R9 honesty check: qualitative mechanisms are empirically cited, while numeric
    // adult-human kinetic rates remain 100% explicitly Hypothesis until calibrated.
    assert!(r.evidence.mechanism.human > 0);
    assert!(r.evidence.mechanism.mammal > 0);
    assert_eq!(r.evidence.quantification.human, 0);
    assert_eq!(r.evidence.quantification.mammal, 0);
    assert_eq!(r.evidence.quantification.hypothesis, r.evidence.mechanism.total());
}

#[test]
fn day0_necrotic_or_malignant_initial_state_aborts_immediately() {
    let mut necrotic = Tissue::stump();
    necrotic.set(Var::Viability, 0.20);
    let r = run(&program::reference(), necrotic);
    assert_eq!(r.total_days, 0);
    match r.result {
        Err(Failure::Aborted { stage, violated }) => {
            assert_eq!(stage, "initial_state");
            assert_eq!(violated, AtLeast(Var::Viability, program::VIABILITY_FLOOR));
        }
        other => panic!("expected immediate Day-0 abort on necrosis, got {:?}", other),
    }

    let mut malignant = Tissue::stump();
    malignant.set(Var::GenomicInstability, 0.60);
    match run(&program::reference(), malignant).result {
        Err(Failure::Aborted { stage, violated }) => {
            assert_eq!(stage, "initial_state");
            assert_eq!(violated, AtMost(Var::GenomicInstability, program::GENOMIC_INSTABILITY_CEILING));
        }
        other => panic!("expected immediate Day-0 abort on genomic instability, got {:?}", other),
    }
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
fn mid_stage_denervation_prevents_blastema_formation() {
    // Stump passes Stage 2 entry innervation (>= 0.30), then loses innervation during Stage 2.
    let mut p = program::reference();
    p.stages[1].effects.push(Effect {
        var: Var::Innervation,
        toward: 0.0,
        rate_per_day: 0.80,
        requires: vec![],
        provenance: Provenance::new(Hypothesis, Hypothesis, "mid_stage_denervation_test"),
    });
    match run(&p, Tissue::stump()).result {
        Err(Failure::Stalled { stage }) => assert_eq!(stage, "blastema"),
        other => panic!("expected blastema to stall under mid-stage denervation, got {:?}", other),
    }
}

#[test]
fn acellular_zero_proliferation_cannot_drive_outgrowth() {
    // If proliferation is suppressed to 0 during outgrowth, Size cannot magically expand.
    let mut p = program::reference();
    p.stages[3].effects.push(Effect {
        var: Var::Proliferation,
        toward: 0.0,
        rate_per_day: 0.90,
        requires: vec![],
        provenance: Provenance::new(Hypothesis, Hypothesis, "zero_proliferation_outgrowth_test"),
    });
    match run(&p, Tissue::stump()).result {
        Err(Failure::Stalled { stage }) => assert_eq!(stage, "outgrowth"),
        other => panic!("expected outgrowth to stall when proliferation is zero, got {:?}", other),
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
fn goodhart_stage1_immune_macrophage_ablation_mimic_is_caught() {
    // Suppresses fibrosis and chronic inflammation by wiping out macrophages too (godwin2013 / simkin2017).
    let mut p = program::reference();
    p.stages[0].effects.retain(|e| e.var != Var::ProRegenerativeImmune);
    match run(&p, Tissue::stump()).result {
        Err(Failure::Goodharted { stage, mimic, failed_audit }) => {
            assert_eq!(stage, "permissive wound");
            assert!(mimic.contains("macrophage"), "unexpected mimic: {}", mimic);
            assert_eq!(failed_audit, AtLeast(Var::ProRegenerativeImmune, 0.60));
        }
        other => panic!("expected Goodharted macrophage-ablation rejection, got {:?}", other),
    }
}

#[test]
fn goodhart_stage2_sub_abort_pluripotency_drift_is_caught_by_holdout_audit() {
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
    // Adversarial override: bypasses hormonal requirement on Size without activating HormonalMaturation.
    let mut p = program::reference();
    p.stages[4].effects.retain(|e| e.var != Var::HormonalMaturation);
    for e in &mut p.stages[4].effects {
        if e.var == Var::Size {
            e.requires.clear();
        }
    }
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
    let mut p = program::reference();
    p.stages[5].effects.retain(|e| e.var != Var::SenescenceSasp);
    p.stages[5].effects.push(Effect {
        var: Var::SenescenceSasp,
        toward: 0.55,
        rate_per_day: 0.40,
        requires: vec![],
        provenance: Provenance::new(Hypothesis, Hypothesis, "adversarial_sasp_mimic"),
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

// --- Bioinformatics gene-signature & Layer 0.5 anti-Goodhart tests ---

#[test]
fn bioinfo_selective_reporting_omitted_exclusion_genes_is_rejected() {
    // Only reports blastema identity genes and omits pluripotency/oncogenic/fibrosis/cell-cycle panels.
    let cherry_picked = ExpressionProfile::new().with_panel(&BLASTEMA_IDENTITY, 0.85);
    let audit = evaluate_stage_signature(StageGate::Blastema, &cherry_picked);
    match audit.verdict {
        SignatureVerdict::RejectedInsufficientCoverage(gaps) => {
            assert!(gaps.iter().any(|g| g.panel == "pluripotency_teratoma_escape"));
            assert!(gaps.iter().any(|g| g.panel == "cell_cycle_confounders"));
        }
        other => panic!("expected RejectedInsufficientCoverage for omitted genes, got {:?}", other),
    }
}

#[test]
fn bioinfo_genuine_blastema_expression_profile_passes() {
    let blastema = measured_clean_baseline()
        .with_panel(&CELL_CYCLE_CONFOUNDERS, 0.60)
        .with_genes(&[
            ("PRRX1", 0.85),
            ("MSX1", 0.80),
            ("MSX2", 0.75),
            ("PDGFRA", 0.82),
            ("LEF1", 0.78),
            ("AXIN2", 0.70),
        ]);
    let audit = evaluate_stage_signature(StageGate::Blastema, &blastema);
    assert_eq!(audit.verdict, SignatureVerdict::Pass);
    assert!(audit.identity_score >= 0.75);
}

#[test]
fn bioinfo_single_gene_nanog_spike_cannot_hide_behind_panel_mean() {
    // NANOG = 0.36 while POU5F1/LIN28A/DNMT3B = 0.0 -> panel mean is 0.09 <= 0.10,
    // yet single-gene ceiling (0.20) must still reject it!
    let subtle_teratoma = measured_clean_baseline()
        .with_panel(&CELL_CYCLE_CONFOUNDERS, 0.55)
        .with_panel(&BLASTEMA_IDENTITY, 0.80)
        .with_genes(&[
            ("POU5F1", 0.00),
            ("NANOG", 0.36),
            ("LIN28A", 0.00),
            ("DNMT3B", 0.00),
        ]);
    let audit = evaluate_stage_signature(StageGate::Blastema, &subtle_teratoma);
    match audit.verdict {
        SignatureVerdict::RejectedExclusionTriggered(hits) => {
            let hit = hits
                .iter()
                .find(|h| h.panel == "pluripotency_teratoma_escape")
                .expect("pluripotency hit");
            assert!(hit.mean <= hit.mean_ceiling, "mean was diluted below ceiling");
            assert_eq!(hit.peak_gene, "NANOG");
            assert!(hit.peak_value > hit.max_gene_ceiling);
        }
        other => panic!("expected single-gene NANOG spike rejection, got {:?}", other),
    }
}

#[test]
fn bioinfo_zero_wnt_partial_panel_blastema_is_rejected_for_low_breadth() {
    // 4 mesenchymal genes maxed out while canonical Wnt targets (LEF1, AXIN2) are 0.0 ->
    // mean is 0.65 >= 0.60, but active breadth is 4/6 = 0.667 < 0.80.
    let no_wnt = measured_clean_baseline()
        .with_panel(&CELL_CYCLE_CONFOUNDERS, 0.55)
        .with_genes(&[
            ("PRRX1", 1.00),
            ("MSX1", 1.00),
            ("MSX2", 0.95),
            ("PDGFRA", 0.95),
            ("LEF1", 0.00),
            ("AXIN2", 0.00),
        ]);
    let audit = evaluate_stage_signature(StageGate::Blastema, &no_wnt);
    assert!(audit.identity_score >= 0.60);
    match audit.verdict {
        SignatureVerdict::RejectedLowBreadth { panel, active_fraction, min_breadth, .. } => {
            assert_eq!(panel, "blastema_mesenchymal_identity");
            assert!(active_fraction < min_breadth);
        }
        other => panic!("expected RejectedLowBreadth for zero-Wnt blastema, got {:?}", other),
    }
}

#[test]
fn bioinfo_sarcoma_cell_cycle_confounder_is_rejected() {
    let sarcoma = measured_clean_baseline().with_genes(&[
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
fn bioinfo_stage1_macrophage_ablation_transcriptome_is_rejected() {
    // High signaling wound epidermis, low fibrosis/inflammation, but depleted reparative macrophages.
    let ablated = measured_clean_baseline()
        .with_panel(&PERMISSIVE_WOUND_IDENTITY, 0.80)
        .with_panel(&REPARATIVE_MACROPHAGE_IDENTITY, 0.05)
        .with_gene("TGFB3", 0.75); // shared gene high, but MRC1/ARG1/IL10 depleted
    let audit = evaluate_stage_signature(StageGate::PermissiveWound, &ablated);
    match audit.verdict {
        SignatureVerdict::RejectedLowIdentity { panel, .. }
        | SignatureVerdict::RejectedLowBreadth { panel, .. } => {
            assert_eq!(panel, "reparative_macrophage_niche");
        }
        other => panic!("expected macrophage-niche rejection, got {:?}", other),
    }
}

#[test]
fn bioinfo_patterning_flat_spatial_gradient_is_rejected() {
    let flat_blob = measured_clean_baseline()
        .with_panel(&PATTERNING_IDENTITY, 0.88)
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
fn bioinfo_stage5_supports_both_androgen_and_estrogen_maturation_axes() {
    let androgen = measured_clean_baseline().with_panel(&MATURATION_ANDROGEN_IDENTITY, 0.85);
    assert_eq!(
        evaluate_stage_signature(StageGate::Maturation(HormonalAxis::Androgen), &androgen).verdict,
        SignatureVerdict::Pass
    );

    let estrogen = measured_clean_baseline().with_panel(&MATURATION_ESTROGEN_IDENTITY, 0.85);
    assert_eq!(
        evaluate_stage_signature(StageGate::Maturation(HormonalAxis::Estrogen), &estrogen).verdict,
        SignatureVerdict::Pass
    );
}

#[test]
fn bioinfo_sasp_senescent_termination_is_rejected() {
    let senescent = measured_clean_baseline()
        .with_panel(&TERMINATION_IDENTITY, 0.82)
        .with_panel(&SASP_SENESCENCE_EXCLUSION, 0.78);
    let audit = evaluate_stage_signature(StageGate::Termination, &senescent);
    match audit.verdict {
        SignatureVerdict::RejectedExclusionTriggered(hits) => {
            assert!(hits.iter().any(|h| h.panel == "senescence_sasp"));
        }
        other => panic!("expected SASP senescence rejection, got {:?}", other),
    }
}

#[test]
fn bioinfo_delimited_csv_ingestion_with_full_coverage_passes() {
    let csv = "\
# Pseudobulk scaled profile (Stage 3 polarized patterning with full exclusion coverage)
gene,value
SHH,0.88
PTCH1,0.82
GLI1,0.80
WNT5A,0.85
HOXA13,0.90
HOXD13,0.87
POU5F1,0.01
NANOG,0.00
LIN28A,0.00
DNMT3B,0.02
MYC,0.15
SNAI1,0.08
TWIST1,0.05
CCND1,0.20
LDHA,0.10
BNIP3,0.05
SLC2A1,0.10
DDIT3,0.05
BBC3,0.05
SPATIAL_POLARITY,0.91
";
    let profile = ExpressionProfile::from_delimited(csv).expect("valid csv");
    let audit = evaluate_stage_signature(StageGate::Patterning, &profile);
    assert_eq!(audit.verdict, SignatureVerdict::Pass);
}
