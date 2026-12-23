use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

use epimorph::calibrated::{
    evaluate_calibrated_blastema, evaluate_calibrated_permissive_wound,
    evaluate_calibrated_termination, CalibratedTerminationVerdict, CalibratedVerdict,
    CalibratedWoundVerdict,
};
use epimorph::matrix::{parse_matrix, CollisionPolicy};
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

// --- Phase 7 Exit Criterion 1: 0.0% false positive rate on 18 real human osteosarcoma tumors (GSE99671) ---

#[test]
fn real_human_osteosarcoma_gse99671_has_zero_false_positives_even_with_lin28a_masked() {
    let samples = load_mapped(
        "fixtures/geo/GSE99671/human_osteosarcoma_vs_normal_log2cpm.tsv",
        Species::Human,
    );
    let tumors: Vec<(&String, &BTreeMap<String, f64>)> = samples
        .iter()
        .filter(|(k, _)| k.ends_with('T'))
        .collect();
    let normals: Vec<(&String, &BTreeMap<String, f64>)> = samples
        .iter()
        .filter(|(k, _)| k.ends_with('N'))
        .collect();
    assert_eq!(tumors.len(), 18, "expected 18 real human osteosarcoma tumors");
    assert_eq!(normals.len(), 18, "expected 18 paired normal bone controls");

    let mut high_prrx1_tumors = 0usize;
    for (name, genes) in &tumors {
        // 1. Direct evaluation: 0/18 tumors pass.
        let aud = evaluate_calibrated_blastema(genes, None);
        assert_ne!(
            aud.verdict,
            CalibratedVerdict::Pass,
            "real human osteosarcoma '{}' must NOT pass blastema gate",
            name
        );
        if genes["PRRX1"] >= 8.0 {
            high_prrx1_tumors += 1;
        }
        // 2. Hard Goodhart stress test: even if bulk-RNA LIN28A background is zeroed out,
        // 0/18 real human osteosarcomas still pass (caught by MSX1 <= 3.72, CellCycleConfounded, or EN1)!
        let mut masked = (*genes).clone();
        masked.insert("LIN28A".to_string(), 0.0);
        let aud_masked = evaluate_calibrated_blastema(&masked, None);
        assert_ne!(
            aud_masked.verdict,
            CalibratedVerdict::Pass,
            "real human osteosarcoma '{}' fooled blastema gate once LIN28A was masked!",
            name
        );
    }
    // Proves real human osteosarcomas genuinely carry high PRRX1 (would fool a naive PRRX1 classifier!).
    assert!(high_prrx1_tumors >= 15, "expected >= 15/18 tumors with PRRX1 >= 8.0, got {}", high_prrx1_tumors);

    for (name, genes) in &normals {
        assert_ne!(
            evaluate_calibrated_blastema(genes, None).verdict,
            CalibratedVerdict::Pass,
            "normal bone '{}' must NOT pass blastema gate",
            name
        );
    }
}

// --- Phase 7 Exit Criterion 2: Real Acomys GSE224879 Stage 1 scarless wound calibration ---

#[test]
fn real_acomys_gse224879_passes_permissive_wound_while_mus_p2_scar_and_mimics_fail() {
    let acomys = load_mapped(
        "fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv",
        Species::Mouse,
    );
    let a24 = &acomys["Acomys_24h_mean"];
    let a15 = &acomys["Acomys_d15_mean"];

    // Both Acomys scarless time points pass Stage 1 calibrated permissive wound!
    assert_eq!(
        evaluate_calibrated_permissive_wound(a24).verdict,
        CalibratedWoundVerdict::Pass
    );
    assert_eq!(
        evaluate_calibrated_permissive_wound(a15).verdict,
        CalibratedWoundVerdict::Pass
    );
    // Real inflammatory resolution in Acomys from 24h -> d15 across 17 replicates:
    assert!(a24["IL1B"] > 3.5 && a15["IL1B"] < 0.25);
    assert_eq!(a15["NOS2"], 0.0);
    assert!(a15["CDKN2A"] < 0.25);
    assert_eq!(a15["LIN28A"], 0.0);
    assert_eq!(a15["NANOG"], 0.0);
    assert_eq!(a15["TERT"], 0.0);

    // Real Mus non-regenerating P2 fibrotic scar (GSE135985 NonRegen_10dpa) MUST fail!
    let mus_whole = load_mapped(
        "fixtures/geo/GSE135985/whole_regen_vs_nonregen_log2cpm.tsv",
        Species::Mouse,
    );
    let p2_scar = &mus_whole["NonRegen_10dpa"];
    assert!(matches!(
        evaluate_calibrated_permissive_wound(p2_scar).verdict,
        CalibratedWoundVerdict::RejectedProfibroticTgfbRatio { .. }
    ));

    // Chronic ulcer mimic (wipe out KRT17/TP63 in Acomys d15) fails!
    let mut ulcer = a15.clone();
    ulcer.insert("KRT17".to_string(), 1.0);
    assert!(matches!(
        evaluate_calibrated_permissive_wound(&ulcer).verdict,
        CalibratedWoundVerdict::RejectedAbsentWoundEpidermis { .. }
    ));

    // Macrophage ablation mimic (wipe out MRC1 in Acomys d15) fails!
    let mut no_mac = a15.clone();
    no_mac.insert("MRC1".to_string(), 0.5);
    assert!(matches!(
        evaluate_calibrated_permissive_wound(&no_mac).verdict,
        CalibratedWoundVerdict::RejectedMacrophageAblation { .. }
    ));
}

// --- Phase 7 Exit Criterion 3: Real GSE135985 56dpa Stage 6 termination calibration ---

#[test]
fn real_gse135985_56dpa_passes_termination_while_active_blastema_scar_and_sasp_fail() {
    let t56 = load_mapped(
        "fixtures/geo/GSE135985/compartments_Terminated_56dpa_log2cpm.tsv",
        Species::Mouse,
    );
    let r10 = load_mapped(
        "fixtures/geo/GSE135985/compartments_Regen_10dpa_log2cpm.tsv",
        Species::Mouse,
    );
    let nr10 = load_mapped(
        "fixtures/geo/GSE135985/compartments_NonRegen_10dpa_log2cpm.tsv",
        Species::Mouse,
    );

    // Real 56dpa terminated mesenchyme passes Stage 6!
    let aud56 = evaluate_calibrated_termination(&t56["mesenchyme"]);
    assert_eq!(aud56.verdict, CalibratedTerminationVerdict::Pass, "got {:?}", aud56);
    assert!(aud56.cell_cycle_mean < 2.5);
    assert!(aud56.quiescence_mean > 7.0);

    // Active 10dpa blastema fails (still proliferating!).
    assert!(matches!(
        evaluate_calibrated_termination(&r10["mesenchyme"]).verdict,
        CalibratedTerminationVerdict::RejectedPersistentProliferation { .. }
    ));

    // Premature NonRegen 10dpa P2 scar fails!
    assert_ne!(
        evaluate_calibrated_termination(&nr10["mesenchyme"]).verdict,
        CalibratedTerminationVerdict::Pass
    );

    // SASP senescence overdrive mimic (spike CDKN2A to 8.5 on 56dpa) fails!
    let mut sasp = t56["mesenchyme"].clone();
    sasp.insert("CDKN2A".to_string(), 8.5);
    assert!(matches!(
        evaluate_calibrated_termination(&sasp).verdict,
        CalibratedTerminationVerdict::RejectedSenescentOrScarArrest { gene: "CDKN2A", .. }
    ));

    // Lost positional identity mimic (HOXA13 drops to 1.0 on 56dpa) fails!
    let mut lost_pos = t56["mesenchyme"].clone();
    lost_pos.insert("HOXA13".to_string(), 1.0);
    assert!(matches!(
        evaluate_calibrated_termination(&lost_pos).verdict,
        CalibratedTerminationVerdict::RejectedLostPositionalIdentity { .. }
    ));
}

#[test]
fn cli_calibrated_wound_and_termination_subcommands_work_end_to_end() {
    let w = Command::new(BIN)
        .args([
            "calibrated-wound",
            "fixtures/geo/GSE224879/acomys_24h_vs_d15_log2cpm.tsv",
            "--species",
            "mouse",
            "--format",
            "json",
        ])
        .output()
        .expect("run calibrated-wound");
    let w_out = String::from_utf8_lossy(&w.stdout);
    assert!(w_out.contains("\"sample\": \"Acomys_d15_mean\""));
    assert!(w_out.contains("\"passed\": true"));

    let t = Command::new(BIN)
        .args([
            "calibrated-termination",
            "fixtures/geo/GSE135985/compartments_Terminated_56dpa_log2cpm.tsv",
            "--species",
            "mouse",
            "--format",
            "json",
        ])
        .output()
        .expect("run calibrated-termination");
    let t_out = String::from_utf8_lossy(&t.stdout);
    assert!(t_out.contains("\"sample\": \"mesenchyme\""));
    assert!(t_out.contains("\"passed\": true"));
}
