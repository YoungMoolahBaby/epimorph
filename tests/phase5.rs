use std::collections::BTreeSet;
use std::process::Command;

use epimorph::gaps::{adult_human_blockers, CladeStatus, CROSS_SPECIES_LEDGER};
use epimorph::program;

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

#[test]
fn cross_species_ledger_covers_all_six_stages_and_has_unique_ids_and_citations() {
    let mut ids = BTreeSet::new();
    let mut stages = BTreeSet::new();

    for entry in CROSS_SPECIES_LEDGER {
        assert!(ids.insert(entry.id), "duplicate gap ledger id '{}'", entry.id);
        assert!(!entry.citations.trim().is_empty(), "missing citations for '{}'", entry.id);
        assert!(!entry.verifiers.is_empty(), "missing software verifiers for '{}'", entry.id);
        assert!(!entry.goodhart_risk.trim().is_empty(), "missing Goodhart risk for '{}'", entry.id);
        assert!(
            !entry.falsifiable_milestone.trim().is_empty(),
            "missing falsifiable milestone for '{}'",
            entry.id
        );
        stages.insert(entry.stage);
    }

    for st in 1..=6u8 {
        assert!(stages.contains(&st), "cross-species ledger missing stage {}", st);
    }
}

#[test]
fn cross_species_ledger_enforces_r9_honesty_against_program_hypothesis_debt() {
    // Anti-wishful-thinking invariant: since adult human quantitative kinetics are still 100%
    // Hypothesis in program::reference(), NO capability in the cross-species ledger may claim
    // spontaneous Adult Human `NativeAdult` competence!
    let ev = program::reference().evidence_summary();
    assert_eq!(ev.quantification.human, 0);

    for entry in CROSS_SPECIES_LEDGER {
        assert_ne!(
            entry.adult_human,
            CladeStatus::NativeAdult,
            "entry '{}' cannot claim NativeAdult human competence while adult human kinetics are uncalibrated",
            entry.id
        );
    }

    // Majority of capabilities must remain explicitly flagged as adult-human blockers.
    let blockers = adult_human_blockers();
    assert!(
        blockers.len() >= 9,
        "expected >= 9 adult-human blockers, got {}",
        blockers.len()
    );
}

#[test]
fn cli_gaps_subcommand_supports_filters_and_json_output() {
    let out = Command::new(BIN)
        .args(["gaps", "--blockers-only", "--format", "json"])
        .output()
        .expect("run epimorph gaps");
    assert!(out.status.success(), "gaps failed: {}", String::from_utf8_lossy(&out.stderr));
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("\"adult_human_blockers\":"));
    assert!(stdout.contains("scar_suppression_en1_yap"));
    assert!(stdout.contains("lineage_restricted_blastema"));
    assert!(stdout.contains("non_senescent_termination"));

    let stg2 = Command::new(BIN)
        .args(["gaps", "--stage", "2"])
        .output()
        .expect("run epimorph gaps --stage 2");
    assert!(stg2.status.success());
    let stg2_out = String::from_utf8_lossy(&stg2.stdout);
    assert!(stg2_out.contains("Lineage-restricted blastema"));
    assert!(!stg2_out.contains("Scar suppression"));
}
