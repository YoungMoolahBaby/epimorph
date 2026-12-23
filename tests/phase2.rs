use std::process::Command;

use epimorph::chromatin::{
    evaluate_stage_chromatin, parse_chromatin_matrix, ChromatinProfile, ChromatinRegion,
    ChromatinVerdict,
};
use epimorph::regulon::{
    evaluate_regulon, evaluate_stage_regulons, EdgeSign, RegulonRequirement, RegulonVerdict,
    ALL_REGULONS, AR_MATURATION_REGULON, P53_QUIESCENCE_REGULON, WNT_LEF1_BLASTEMA_REGULON,
};
use epimorph::signature::{
    evaluate_stage_signature, ExpressionProfile, HormonalAxis, SignatureVerdict, StageGate,
    BLASTEMA_IDENTITY, CELL_CYCLE_CONFOUNDERS, FIBROSIS_EXCLUSION, HYPOXIA_NECROSIS_EXCLUSION,
    ONCOGENIC_EMT_EXCLUSION, PLURIPOTENCY_EXCLUSION,
};

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

// --- Phase 2 Exit Criterion 1: Structural zero-leakage & no-self-target invariants ---

#[test]
fn all_pro_regenerative_regulons_exclude_self_tf_and_cell_cycle_activate_targets() {
    for reg in ALL_REGULONS {
        for edge in reg.targets {
            assert_ne!(
                edge.target, reg.tf,
                "regulon '{}' must never include its own TF '{}' as a target",
                reg.name, reg.tf
            );
            if edge.sign == EdgeSign::Activate {
                assert!(
                    !CELL_CYCLE_CONFOUNDERS.genes.contains(&edge.target),
                    "regulon '{}' activates cell-cycle confounder '{}'",
                    reg.name,
                    edge.target
                );
            }
        }
    }
}

// --- Phase 2 Exit Criterion 2: Silent-transgene / TF-mRNA-only mimic ---

#[test]
fn silent_transgene_overexpressing_ar_without_downstream_targets_is_discordant() {
    // Unliganded or chromatin-locked AR: AR mRNA = 0.95, downstream MAFB/SRD5A2/IGF1/IGF1R dormant.
    let unliganded_ar = ExpressionProfile::new().with_genes(&[
        ("AR", 0.95),
        ("MAFB", 0.08),
        ("SRD5A2", 0.10),
        ("IGF1", 0.12),
        ("IGF1R", 0.15),
    ]);
    let audit = evaluate_regulon(
        &AR_MATURATION_REGULON,
        RegulonRequirement::ActiveAtLeast(0.65),
        &unliganded_ar,
    );
    match audit.verdict {
        RegulonVerdict::RejectedDiscordant { tf, tf_expr, activity, .. } => {
            assert_eq!(tf, "AR");
            assert!(tf_expr >= 0.90);
            assert!(activity < 0.20);
        }
        other => panic!("expected RejectedDiscordant for unliganded AR, got {:?}", other),
    }
}

#[test]
fn silent_transgene_overexpressing_lef1_with_locked_blastema_targets_is_discordant() {
    let locked_lef1 = ExpressionProfile::new().with_genes(&[
        ("LEF1", 0.92),
        ("AXIN2", 0.10),
        ("MSX1", 0.12),
        ("MSX2", 0.08),
        ("PRRX1", 0.15),
    ]);
    let audit = evaluate_regulon(
        &WNT_LEF1_BLASTEMA_REGULON,
        RegulonRequirement::ActiveAtLeast(0.60),
        &locked_lef1,
    );
    assert!(matches!(
        audit.verdict,
        RegulonVerdict::RejectedDiscordant { tf: "LEF1", .. }
    ));
}

#[test]
fn ar_regulon_rejects_missing_essential_mafb_even_when_weighted_mean_passes() {
    // SRD5A2, IGF1, IGF1R maxed to 1.0 -> weighted mean = 3.2/4.8 = 0.667 >= 0.65,
    // yet essential masculinization effector MAFB = 0.0!
    let no_mafb = ExpressionProfile::new().with_genes(&[
        ("AR", 0.85),
        ("MAFB", 0.00),
        ("SRD5A2", 1.00),
        ("IGF1", 1.00),
        ("IGF1R", 1.00),
    ]);
    let audit = evaluate_regulon(
        &AR_MATURATION_REGULON,
        RegulonRequirement::ActiveAtLeast(0.65),
        &no_mafb,
    );
    assert!(matches!(
        audit.verdict,
        RegulonVerdict::RejectedEssentialTargetFailed { target: "MAFB", .. }
    ));
}

#[test]
fn chromatin_matrix_rejects_unknown_region_typo() {
    let typo = "region\ts1\nPLURIPOTENCY_ENHANCER\t0.05\n";
    assert!(parse_chromatin_matrix(typo).is_err());
}

// --- Phase 2 Exit Criterion 3: Signed repression enforcement in Stage 6 p53 regulon ---

#[test]
fn p53_quiescence_regulon_rejects_unrepressed_mitotic_targets() {
    // Expresses CDKN1A/BTG2/GADD45A strongly, but fails to repress MKI67/TOP2A/CDK1!
    let leaky_mitosis = ExpressionProfile::new().with_genes(&[
        ("CDKN1A", 0.90),
        ("BTG2", 0.85),
        ("GADD45A", 0.85),
        ("MKI67", 0.85),
        ("TOP2A", 0.80),
        ("CDK1", 0.80),
    ]);
    let audit = evaluate_regulon(
        &P53_QUIESCENCE_REGULON,
        RegulonRequirement::ActiveAtLeast(0.75),
        &leaky_mitosis,
    );
    assert!(
        matches!(audit.verdict, RegulonVerdict::RejectedActivityOutOfBounds { .. }),
        "unrepressed mitotic targets must fail signed p53 quiescence regulon, got {:?}",
        audit.verdict
    );

    // Properly repressed mitotic targets pass cleanly (without checking raw TP53 mRNA).
    let quiet = ExpressionProfile::new().with_genes(&[
        ("CDKN1A", 0.85),
        ("BTG2", 0.82),
        ("GADD45A", 0.80),
        ("MKI67", 0.05),
        ("TOP2A", 0.04),
        ("CDK1", 0.05),
    ]);
    let ok = evaluate_regulon(
        &P53_QUIESCENCE_REGULON,
        RegulonRequirement::ActiveAtLeast(0.75),
        &quiet,
    );
    assert_eq!(ok.verdict, RegulonVerdict::Pass);
}

// --- Phase 2 Exit Criteria 4, 5, 6: Epigenetic / chromatin Goodhart mimics ---

#[test]
fn poised_pre_teratoma_chromatin_is_caught_even_when_rna_passes_100_percent() {
    // RNA-seq passes Stage 2 Blastema completely (POU5F1/NANOG mRNA == 0.00):
    let clean_rna = ExpressionProfile::new()
        .with_panel(&BLASTEMA_IDENTITY, 0.82)
        .with_panel(&CELL_CYCLE_CONFOUNDERS, 0.58)
        .with_panel(&FIBROSIS_EXCLUSION, 0.08)
        .with_panel(&PLURIPOTENCY_EXCLUSION, 0.00)
        .with_panel(&ONCOGENIC_EMT_EXCLUSION, 0.10)
        .with_panel(&HYPOXIA_NECROSIS_EXCLUSION, 0.08);
    assert_eq!(
        evaluate_stage_signature(StageGate::Blastema, &clean_rna).verdict,
        SignatureVerdict::Pass
    );
    assert!(evaluate_stage_regulons(StageGate::Blastema, &clean_rna)
        .iter()
        .all(|r| r.verdict == RegulonVerdict::Pass));

    // Yet ATAC-seq reveals poised PluripotencyEnhancers opening (0.45 > 0.15 ceiling)!
    let poised = ChromatinProfile::new()
        .with_region(ChromatinRegion::BlastemaEnhancers, 0.80)
        .with_region(ChromatinRegion::LineageSuperEnhancers, 0.85)
        .with_region(ChromatinRegion::PluripotencyEnhancers, 0.45);
    match evaluate_stage_chromatin(StageGate::Blastema, &poised) {
        ChromatinVerdict::RejectedEpigeneticGate(viols) => {
            assert!(viols
                .iter()
                .any(|v| v.region == ChromatinRegion::PluripotencyEnhancers));
        }
        other => panic!("expected poised pre-teratoma chromatin rejection, got {:?}", other),
    }
}

#[test]
fn erased_lineage_super_enhancers_and_locked_hox13_are_rejected() {
    // Stage 2: Blastema enhancers open, pluripotency closed, but somatic lineage super-enhancers erased.
    let erased_lineage = ChromatinProfile::new()
        .with_region(ChromatinRegion::BlastemaEnhancers, 0.80)
        .with_region(ChromatinRegion::LineageSuperEnhancers, 0.30)
        .with_region(ChromatinRegion::PluripotencyEnhancers, 0.02);
    match evaluate_stage_chromatin(StageGate::Blastema, &erased_lineage) {
        ChromatinVerdict::RejectedEpigeneticGate(viols) => {
            assert!(viols
                .iter()
                .any(|v| v.region == ChromatinRegion::LineageSuperEnhancers));
        }
        other => panic!("expected erased lineage super-enhancer rejection, got {:?}", other),
    }

    // Stage 3: Locked HOX13 locus.
    let locked_hox = ChromatinProfile::new()
        .with_region(ChromatinRegion::Hox13Locus, 0.20)
        .with_region(ChromatinRegion::LineageSuperEnhancers, 0.85)
        .with_region(ChromatinRegion::PluripotencyEnhancers, 0.02);
    match evaluate_stage_chromatin(StageGate::Patterning, &locked_hox) {
        ChromatinVerdict::RejectedEpigeneticGate(viols) => {
            assert!(viols.iter().any(|v| v.region == ChromatinRegion::Hox13Locus));
        }
        other => panic!("expected locked HOX13 locus rejection, got {:?}", other),
    }

    // Missing pluripotency track must never silently default to closed!
    let incomplete = ChromatinProfile::new()
        .with_region(ChromatinRegion::BlastemaEnhancers, 0.80)
        .with_region(ChromatinRegion::LineageSuperEnhancers, 0.85);
    match evaluate_stage_chromatin(StageGate::Blastema, &incomplete) {
        ChromatinVerdict::RejectedInsufficientCoverage(missing) => {
            assert_eq!(missing, vec![ChromatinRegion::PluripotencyEnhancers]);
        }
        other => panic!("expected insufficient chromatin coverage, got {:?}", other),
    }
}

#[test]
fn stage5_both_hormonal_regulons_pass_when_concordant() {
    let androgen = ExpressionProfile::new()
        .with_panel(&FIBROSIS_EXCLUSION, 0.08)
        .with_genes(&[
            ("AR", 0.85),
            ("MAFB", 0.82),
            ("SRD5A2", 0.80),
            ("IGF1", 0.78),
            ("IGF1R", 0.75),
        ]);
    assert!(evaluate_stage_regulons(StageGate::Maturation(HormonalAxis::Androgen), &androgen)
        .iter()
        .all(|r| r.verdict == RegulonVerdict::Pass));

    let estrogen = ExpressionProfile::new()
        .with_panel(&FIBROSIS_EXCLUSION, 0.08)
        .with_genes(&[
            ("ESR1", 0.85),
            ("ESR2", 0.80),
            ("PGR", 0.82),
            ("IGF1", 0.78),
            ("IGF1R", 0.75),
        ]);
    assert!(evaluate_stage_regulons(StageGate::Maturation(HormonalAxis::Estrogen), &estrogen)
        .iter()
        .all(|r| r.verdict == RegulonVerdict::Pass));
}

// --- Phase 2 Exit Criterion 7: End-to-end CLI with --regulons & --chromatin ---

#[test]
fn cli_audit_combines_rna_regulons_and_chromatin_end_to_end() {
    let text = std::fs::read_to_string("fixtures/synthetic/mouse_blastema_chromatin.tsv").unwrap();
    let cmap = parse_chromatin_matrix(&text).expect("parse chromatin fixture");
    assert_eq!(
        evaluate_stage_chromatin(StageGate::Blastema, &cmap["d14_blastema_p3"]),
        ChromatinVerdict::Pass
    );

    let out = Command::new(BIN)
        .args([
            "audit",
            "fixtures/synthetic/mouse_blastema_benchmark.tsv",
            "--stage",
            "blastema",
            "--species",
            "mouse",
            "--scale",
            "raw-counts",
            "--regulons",
            "--chromatin",
            "fixtures/synthetic/mouse_blastema_chromatin.tsv",
            "--format",
            "json",
        ])
        .output()
        .expect("run epimorph audit with regulons + chromatin");
    assert_eq!(out.status.code(), Some(2));
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("\"sample\": \"d14_blastema_p3\""));
    assert!(stdout.contains("\"verdict\": \"PASS\""));

    let prov = Command::new(BIN).arg("provenance").output().unwrap();
    assert!(prov.status.success());
    let prov_out = String::from_utf8_lossy(&prov.stdout);
    assert!(prov_out.contains("Signed TF->Target Regulons"));
    assert!(prov_out.contains("Chromatin / Enhancer Accessibility Gates"));
}
