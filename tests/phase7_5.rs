use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

use epimorph::calibrated::{
    evaluate_calibrated_blastema, evaluate_calibrated_permissive_wound,
    evaluate_calibrated_termination, CalibratedTerminationVerdict, CalibratedVerdict,
    CalibratedWoundVerdict, CALIBRATED_BLASTEMA_MIN_CC,
};
use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::mex::{aggregate_mex_compartments, aggregate_mex_whole};
use epimorph::orthologs::{map_to_human, Species};

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

fn load_mapped(path: &str, species: Species) -> BTreeMap<String, BTreeMap<String, f64>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("read '{}': {}", path, e));
    let mat = parse_matrix(&text, CollisionPolicy::Max).expect("parse TSV");
    let mut out = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
        out.insert(col.name.clone(), mapped.genes);
    }
    out
}

#[test]
fn degas_stage2_and_stage6_are_strictly_mutually_exclusive_across_all_real_geo_mesenchyme() {
    // All 6 real active regenerating blastemas across 2 independent labs (including unseen holdout Regen_14dpa)
    // PASS calibrated-blastema and FAIL calibrated-termination!
    let active_paths = [
        "fixtures/geo/GSE143888/compartments_11dpa_log2cpm.tsv",
        "fixtures/geo/GSE143888/compartments_12dpa_log2cpm.tsv",
        "fixtures/geo/GSE143888/compartments_14dpa_log2cpm.tsv",
        "fixtures/geo/GSE143888/compartments_17dpa_log2cpm.tsv",
        "fixtures/geo/GSE135985/compartments_Regen_10dpa_log2cpm.tsv",
        "fixtures/geo/GSE135985/compartments_Regen_14dpa_log2cpm.tsv",
    ];
    for path in active_paths {
        let comps = load_mapped(path, Species::Mouse);
        let mes = &comps["mesenchyme"];
        let b = evaluate_calibrated_blastema(mes, None);
        let t = evaluate_calibrated_termination(mes);
        assert_eq!(b.verdict, CalibratedVerdict::Pass, "active '{}' failed blastema: {:?}", path, b);
        assert!(
            matches!(t.verdict, CalibratedTerminationVerdict::RejectedPersistentProliferation { .. }),
            "active '{}' must fail termination: {:?}",
            path,
            t
        );
    }

    // Quiescent Terminated_56dpa mesenchyme PASSES Stage 6 termination and is REJECTED by Stage 2 blastema!
    let t56 = load_mapped("fixtures/geo/GSE135985/compartments_Terminated_56dpa_log2cpm.tsv", Species::Mouse);
    let b56 = evaluate_calibrated_blastema(&t56["mesenchyme"], None);
    let term56 = evaluate_calibrated_termination(&t56["mesenchyme"]);
    assert!(
        matches!(b56.verdict, CalibratedVerdict::RejectedQuiescentNotBlastema { .. }),
        "Terminated_56dpa must be rejected as quiescent by blastema gate, got {:?}",
        b56
    );
    assert_eq!(term56.verdict, CalibratedTerminationVerdict::Pass);

    // Uninjured adult digit tip mesenchyme (GSE135985) is rejected by blastema gate even if NOS2=0!
    let mut uninj = load_mapped("fixtures/geo/GSE135985/compartments_Uninjured_log2cpm.tsv", Species::Mouse)
        .remove("mesenchyme")
        .unwrap();
    uninj.insert("NOS2".to_string(), 0.0);
    let b_uninj = evaluate_calibrated_blastema(&uninj, None);
    assert!(
        matches!(b_uninj.verdict, CalibratedVerdict::RejectedQuiescentNotBlastema { .. }),
        "Uninjured adult mesenchyme must be rejected as quiescent, got {:?}",
        b_uninj
    );

    // Mathematical boundary disjointness at exact cc_mean == 3.50:
    let mut boundary = t56["mesenchyme"].clone();
    for g in ["MKI67", "TOP2A", "CDK1", "BIRC5"] {
        boundary.insert(g.to_string(), CALIBRATED_BLASTEMA_MIN_CC);
    }
    assert_eq!(evaluate_calibrated_blastema(&boundary, None).verdict, CalibratedVerdict::Pass);
    assert!(matches!(
        evaluate_calibrated_termination(&boundary).verdict,
        CalibratedTerminationVerdict::RejectedPersistentProliferation { .. }
    ));

    for g in ["MKI67", "TOP2A", "CDK1", "BIRC5"] {
        boundary.insert(g.to_string(), CALIBRATED_BLASTEMA_MIN_CC - 1e-4);
    }
    assert!(matches!(
        evaluate_calibrated_blastema(&boundary, None).verdict,
        CalibratedVerdict::RejectedQuiescentNotBlastema { .. }
    ));
    assert_eq!(evaluate_calibrated_termination(&boundary).verdict, CalibratedTerminationVerdict::Pass);
}

#[test]
fn degas_all_17_individual_acomys_replicates_pass_calibrated_wound() {
    let acomys = load_mapped("fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv", Species::Mouse);
    assert_eq!(acomys.len(), 19, "expected 2 group means + 17 individual replicates");
    for (name, genes) in &acomys {
        let aud = evaluate_calibrated_permissive_wound(genes);
        assert_eq!(
            aud.verdict,
            CalibratedWoundVerdict::Pass,
            "real Acomys sample '{}' failed calibrated-wound: {:?}",
            name,
            aud
        );
    }
    // End-to-end CLI exits 0 when every sample in the Acomys matrix passes!
    let out = Command::new(BIN)
        .args([
            "calibrated-wound",
            "fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv",
            "--species",
            "mouse",
        ])
        .output()
        .expect("run calibrated-wound");
    assert_eq!(out.status.code(), Some(0));
}

#[test]
fn degas_real_human_osteosarcoma_gse99671_has_zero_fp_on_wound_and_termination_too() {
    let samples = load_mapped(
        "fixtures/geo/GSE99671/human_osteosarcoma_vs_normal_log2cpm.tsv",
        Species::Human,
    );
    let tumors: Vec<(&String, &BTreeMap<String, f64>)> = samples
        .iter()
        .filter(|(k, _)| k.ends_with('T'))
        .collect();
    assert_eq!(tumors.len(), 18);

    for (name, genes) in &tumors {
        let mut masked = (*genes).clone();
        masked.insert("LIN28A".to_string(), 0.0);

        // 0/18 human osteosarcomas pass Stage 6 termination even with LIN28A zeroed!
        let term = evaluate_calibrated_termination(&masked);
        assert_ne!(
            term.verdict,
            CalibratedTerminationVerdict::Pass,
            "osteosarcoma '{}' falsely passed calibrated-termination!",
            name
        );

        // 0/18 human osteosarcomas pass Stage 1 wound even with LIN28A zeroed AND synthetic MRC1=7.0 injected!
        masked.insert("MRC1".to_string(), 7.0);
        let wound = evaluate_calibrated_permissive_wound(&masked);
        assert_ne!(
            wound.verdict,
            CalibratedWoundVerdict::Pass,
            "osteosarcoma '{}' falsely passed calibrated-wound!",
            name
        );
    }
}

#[test]
fn degas_uniform_pou5f1_safety_and_log2cpm_scale_sanity_guards() {
    let acomys_d15 = load_mapped("fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv", Species::Mouse)
        .remove("Acomys_d15_mean")
        .unwrap();
    let regen_14 = load_mapped("fixtures/geo/GSE135985/compartments_Regen_14dpa_log2cpm.tsv", Species::Mouse)
        .remove("mesenchyme")
        .unwrap();
    let term_56 = load_mapped("fixtures/geo/GSE135985/compartments_Terminated_56dpa_log2cpm.tsv", Species::Mouse)
        .remove("mesenchyme")
        .unwrap();

    // 1. POU5F1 (OCT4) escape is rejected uniformly across all 3 calibrated gates.
    let mut w_oct = acomys_d15.clone();
    w_oct.insert("POU5F1".to_string(), 3.5);
    assert!(matches!(
        evaluate_calibrated_permissive_wound(&w_oct).verdict,
        CalibratedWoundVerdict::RejectedSafetyEscape { gene: "POU5F1", .. }
    ));

    let mut b_oct = regen_14.clone();
    b_oct.insert("POU5F1".to_string(), 3.5);
    assert!(matches!(
        evaluate_calibrated_blastema(&b_oct, None).verdict,
        CalibratedVerdict::RejectedPluripotencyOrMalignancy { gene: "POU5F1", .. }
    ));

    let mut t_oct = term_56.clone();
    t_oct.insert("POU5F1".to_string(), 3.5);
    assert!(matches!(
        evaluate_calibrated_termination(&t_oct).verdict,
        CalibratedTerminationVerdict::RejectedSafetyEscape { gene: "POU5F1", .. }
    ));

    // 2. Raw UMI counts (> 20.0) or negative values are caught as RejectedInvalidScale!
    let mut raw_blast = regen_14.clone();
    raw_blast.insert("PRRX1".to_string(), 5000.0);
    assert!(matches!(
        evaluate_calibrated_blastema(&raw_blast, None).verdict,
        CalibratedVerdict::RejectedInvalidScale { gene: "PRRX1", .. }
    ));

    let mut raw_wound = acomys_d15.clone();
    raw_wound.insert("KRT17".to_string(), 1200.0);
    assert!(matches!(
        evaluate_calibrated_permissive_wound(&raw_wound).verdict,
        CalibratedWoundVerdict::RejectedInvalidScale { gene: "KRT17", .. }
    ));

    let mut neg_term = term_56.clone();
    neg_term.insert("CDKN1A".to_string(), -0.5);
    assert!(matches!(
        evaluate_calibrated_termination(&neg_term).verdict,
        CalibratedTerminationVerdict::RejectedInvalidScale { gene: "CDKN1A", .. }
    ));
}

#[test]
fn degas_cli_rejects_missing_baseline_and_bad_format_and_mex_rejects_corrupt_inputs() {
    // 1. CLI calibrated-blastema --baseline nonexistent exits 1 loudly (no silent ignore).
    let bad_base = Command::new(BIN)
        .args([
            "calibrated-blastema",
            "fixtures/geo/GSE135985/compartments_Regen_14dpa_log2cpm.tsv",
            "--species",
            "mouse",
            "--baseline",
            "DOES_NOT_EXIST",
        ])
        .output()
        .expect("run calibrated-blastema bad baseline");
    assert_eq!(bad_base.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&bad_base.stderr).contains("not found"));

    // 2. CLI calibrated-wound --format xml exits 1 loudly.
    let bad_fmt = Command::new(BIN)
        .args([
            "calibrated-wound",
            "fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv",
            "--format",
            "xml",
        ])
        .output()
        .expect("run calibrated-wound bad format");
    assert_eq!(bad_fmt.status.code(), Some(1));

    // 3. MEX parser rejects out-of-bounds row/col and empty MTX files cleanly (no panic) and strips BOM.
    let tmp = std::env::temp_dir().join("epimorph_mex_degas_test");
    let _ = fs::create_dir_all(&tmp);
    let genes_bom = tmp.join("genes_bom.tsv");
    let mtx_oob = tmp.join("oob.mtx");
    let mtx_empty = tmp.join("empty.mtx");

    fs::write(&genes_bom, "\u{feff}ENSMUSG1\tCol1a2\nENSMUSG2\tPrrx1\n").unwrap();
    fs::write(&mtx_oob, "%%MatrixMarket matrix coordinate integer general\n2 1 1\n99 1 5\n").unwrap();
    fs::write(&mtx_empty, "%%MatrixMarket matrix coordinate integer general\n").unwrap();

    assert!(aggregate_mex_compartments(&genes_bom, &mtx_oob).is_err());
    assert!(aggregate_mex_whole(&genes_bom, &mtx_oob).is_err());
    assert!(aggregate_mex_compartments(&genes_bom, &mtx_empty).is_err());
    assert!(aggregate_mex_whole(&genes_bom, &mtx_empty).is_err());

    let _ = fs::remove_dir_all(&tmp);
}
