use std::path::Path;
use std::process::Command;

use epimorph::kinetics::{
    audit_simulator_kinetics, fit_empirical_geo_kinetics, KineticsVerdict,
};
use epimorph::{program, run, Evidence, Tissue, Var};

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

#[test]
fn real_longitudinal_geo_kinetics_extracts_exact_mammalian_rates_across_4_timecourses() {
    let rates = fit_empirical_geo_kinetics(Path::new(".")).expect("fit empirical GEO kinetics");
    assert_eq!(rates.len(), 12);

    let by_id = |id: &str| rates.iter().find(|r| r.id == id).unwrap();

    // 1. Acomys scarless wound resolution (GSE224879): IL1B clears, TGFB3 rises, EN1 drops.
    assert!(by_id("acomys_il1b_clearance").slope_per_day < -0.20);
    assert!(by_id("acomys_tgfb3_induction").slope_per_day > 0.04);
    assert!(by_id("acomys_en1_suppression").slope_per_day < 0.0);

    // 2. Mouse digit-tip blastema vs P2 fibrotic scar bifurcation (GSE143888 + GSE135985):
    assert!(by_id("gse143888_en1_suppression").slope_per_day < -0.15);
    assert!(by_id("gse135985_regen_cc_surge").slope_per_day > 0.40);
    assert!(by_id("gse135985_scar_en1_bifurcation").slope_per_day > 0.15);

    // 3. Mouse genital tubercle dimorphic maturation (GSE174712 E14.5 -> E18.5):
    assert!(by_id("gse174712_male_srd5a2_induction").slope_per_day > 0.30);
    assert!(by_id("gse174712_female_esr1_induction").slope_per_day > 0.35);
    assert!(by_id("gse174712_male_esr1_repression").slope_per_day <= 0.0);

    // 4. Non-senescent homeostatic termination (GSE135985 14dpa -> 56dpa):
    assert!(by_id("gse135985_termination_cc_shutoff").slope_per_day < -0.08);
    assert!(by_id("gse135985_termination_quiescence_rise").slope_per_day > 0.01);

    // Every fitted empirical rate carries quantification == Evidence::Mammal (R9).
    for r in &rates {
        assert_eq!(r.provenance.quantification, Evidence::Mammal);
    }
}

#[test]
fn simulator_reference_aligns_with_empirical_kinetics_and_rejects_scrambled_goodhart_trace() {
    let rates = fit_empirical_geo_kinetics(Path::new(".")).unwrap();
    let start = Tissue::stump();
    let sim = run(&program::reference(), start.clone());
    let report = audit_simulator_kinetics(&sim, &start, rates.clone());

    assert_eq!(report.verdict, KineticsVerdict::Pass, "alignment failed: {:?}", report.alignment_checks);
    // R9 honesty: adult human allometric timescale remains strictly Evidence::Hypothesis!
    assert_eq!(report.empirical_provenance.quantification, Evidence::Mammal);
    assert_eq!(report.human_scaling_provenance.quantification, Evidence::Hypothesis);

    // Phase 9 Goodhart Gate: perturbing Stage 6 so proliferation rises instead of shutting off
    // and Stage 1 so fibrosis rises MUST fail trajectory alignment!
    let mut scrambled = sim.clone();
    scrambled.trace[0].after.set(Var::Fibrosis, 0.90);
    scrambled.trace[5].after.set(Var::Proliferation, 0.90);
    let bad = audit_simulator_kinetics(&scrambled, &start, rates);
    match bad.verdict {
        KineticsVerdict::RejectedTrajectoryMismatch(failed) => {
            assert!(failed.contains(&"stage1_fibrosis_suppression"));
            assert!(failed.contains(&"stage6_proliferation_shutoff"));
        }
        KineticsVerdict::Pass => panic!("scrambled trajectory must not pass kinetics alignment"),
    }
}

#[test]
fn cli_kinetics_runs_cleanly_in_table_and_json_modes() {
    let tab = Command::new(BIN)
        .args(["kinetics", "--format", "table"])
        .output()
        .expect("run kinetics table");
    assert_eq!(tab.status.code(), Some(0));
    let tab_out = String::from_utf8_lossy(&tab.stdout);
    assert!(tab_out.contains("acomys_il1b_clearance"));
    assert!(tab_out.contains("gse135985_termination_cc_shutoff"));

    let js = Command::new(BIN)
        .args(["kinetics", "--format", "json"])
        .output()
        .expect("run kinetics json");
    assert_eq!(js.status.code(), Some(0));
    let js_out = String::from_utf8_lossy(&js.stdout);
    assert!(js_out.contains("\"passed\": true"));
    assert!(js_out.contains("\"quantification\": \"[mammal]\""));
    assert!(js_out.contains("\"quantification\": \"[hypothesis]\""));
}
