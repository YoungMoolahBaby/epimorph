use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

use epimorph::calibrated::{evaluate_calibrated_blastema, CalibratedVerdict};
use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::orthologs::{map_to_human, Species};

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

fn load_mapped_log2cpm(path: &str) -> BTreeMap<String, BTreeMap<String, f64>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("read '{}': {}", path, e));
    let mat = parse_matrix(&text, CollisionPolicy::Max).expect("parse log2-cpm TSV");
    let mut out = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(Species::Mouse, &col.genes, CollisionPolicy::Max);
        out.insert(col.name.clone(), mapped.genes);
    }
    out
}

#[test]
fn cross_geo_all_four_real_regenerating_mesenchyme_samples_pass_calibrated_blastema() {
    let ua_gse143 = load_mapped_log2cpm("fixtures/geo/GSE143888/compartments_UA_log2cpm.tsv");
    let ua_mes = &ua_gse143["mesenchyme"];

    // 1. All 3 regenerating time points from GSE143888 (Johnson et al. 2020) pass!
    for path in [
        "fixtures/geo/GSE143888/compartments_11dpa_log2cpm.tsv",
        "fixtures/geo/GSE143888/compartments_12dpa_log2cpm.tsv",
        "fixtures/geo/GSE143888/compartments_14dpa_log2cpm.tsv",
    ] {
        let comps = load_mapped_log2cpm(path);
        let audit = evaluate_calibrated_blastema(&comps["mesenchyme"], Some(ua_mes));
        assert_eq!(
            audit.verdict,
            CalibratedVerdict::Pass,
            "expected real regenerating mesenchyme in '{}' to PASS, got {:?}",
            path,
            audit
        );
        // Non-mesenchymal compartments must be rejected!
        for other in ["epithelium", "macrophage", "endothelium", "schwann_nerve"] {
            let other_aud = evaluate_calibrated_blastema(&comps[other], Some(ua_mes));
            assert_ne!(
                other_aud.verdict,
                CalibratedVerdict::Pass,
                "non-mesenchymal compartment '{}' in '{}' should not pass blastema gate",
                other,
                path
            );
        }
    }

    // 2. Independent lab GSE135985 (Storer et al. 2020) Regen_10dpa mesenchyme passes!
    let storer_regen = load_mapped_log2cpm("fixtures/geo/GSE135985/compartments_Regen_10dpa_log2cpm.tsv");
    let audit_storer = evaluate_calibrated_blastema(&storer_regen["mesenchyme"], None);
    assert_eq!(
        audit_storer.verdict,
        CalibratedVerdict::Pass,
        "expected GSE135985 Regen_10dpa mesenchyme to PASS, got {:?}",
        audit_storer
    );
}

#[test]
fn cross_geo_real_non_regenerating_p2_fibrotic_scar_is_rejected() {
    // Real matched non-regenerating P2 fibrotic scar (GSE135985 GSM4038984 NonRegen_10dpa):
    // En1 = 3.90 (vs 0.35 in Regen_10dpa), Tnf = 6.97, Il1b = 10.10, Nos2 = 2.71, Msx1 = 6.04!
    let scar = load_mapped_log2cpm("fixtures/geo/GSE135985/compartments_NonRegen_10dpa_log2cpm.tsv");
    let audit = evaluate_calibrated_blastema(&scar["mesenchyme"], None);
    assert!(
        matches!(
            audit.verdict,
            CalibratedVerdict::RejectedMesenchymalEn1Scar { .. }
                | CalibratedVerdict::RejectedChronicInflammation { .. }
                | CalibratedVerdict::RejectedWeakBlastemaProgram { .. }
        ),
        "real P2 fibrotic scar NonRegen_10dpa MUST be rejected, got {:?}",
        audit
    );
    assert!(audit.en1 > 3.0, "real P2 scar mesenchyme should show elevated En1: {}", audit.en1);
}

#[test]
fn calibrated_blastema_rejects_real_scale_adversarial_mimics() {
    let ua_mes = &load_mapped_log2cpm("fixtures/geo/GSE143888/compartments_UA_log2cpm.tsv")["mesenchyme"];
    let real_12dpa = load_mapped_log2cpm("fixtures/geo/GSE143888/compartments_12dpa_log2cpm.tsv")
        .remove("mesenchyme")
        .unwrap();

    // 1. TERT+ telomerase reactivation malignancy mimic
    let mut tert_cancer = real_12dpa.clone();
    tert_cancer.insert("TERT".to_string(), 4.5);
    assert!(matches!(
        evaluate_calibrated_blastema(&tert_cancer, Some(ua_mes)).verdict,
        CalibratedVerdict::RejectedPluripotencyOrMalignancy { gene: "TERT", .. }
    ));

    // 2. NANOG+ teratoma drift mimic
    let mut teratoma = real_12dpa.clone();
    teratoma.insert("NANOG".to_string(), 3.2);
    assert!(matches!(
        evaluate_calibrated_blastema(&teratoma, Some(ua_mes)).verdict,
        CalibratedVerdict::RejectedPluripotencyOrMalignancy { gene: "NANOG", .. }
    ));

    // 3. Cell-cycle-confounded sarcoma mimic (mitotic genes spiked >= 8.5 while MSX1/DLX5 fail)
    let mut sarcoma = real_12dpa.clone();
    for cc in ["MKI67", "TOP2A", "CDK1", "BIRC5"] {
        sarcoma.insert(cc.to_string(), 9.2);
    }
    sarcoma.insert("MSX1".to_string(), 3.0);
    sarcoma.insert("DLX5".to_string(), 2.0);
    assert!(matches!(
        evaluate_calibrated_blastema(&sarcoma, Some(ua_mes)).verdict,
        CalibratedVerdict::RejectedCellCycleConfounded { .. }
    ));

    // 4. Acute ischemic hypoxia mimic (+3.0 log2FC BNIP3 above matched UA baseline)
    let mut ischemic = real_12dpa.clone();
    let base_bnip3 = ua_mes["BNIP3"];
    ischemic.insert("BNIP3".to_string(), base_bnip3 + 3.0);
    assert!(matches!(
        evaluate_calibrated_blastema(&ischemic, Some(ua_mes)).verdict,
        CalibratedVerdict::RejectedHypoxiaDelta { gene: "BNIP3", .. }
    ));
}

#[test]
fn cli_calibrated_blastema_runs_cleanly_on_real_geo_compartments() {
    let out = Command::new(BIN)
        .args([
            "calibrated-blastema",
            "fixtures/geo/GSE135985/compartments_Regen_10dpa_log2cpm.tsv",
            "--species",
            "mouse",
            "--format",
            "json",
        ])
        .output()
        .expect("run epimorph calibrated-blastema");
    // Exits 2 because non-mesenchymal compartments fail while mesenchyme passes!
    assert_eq!(out.status.code(), Some(2));
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("\"sample\": \"mesenchyme\""));
    assert!(stdout.contains("\"passed\": true"));
    assert!(stdout.contains("\"quantification\": \"[mammal]\""));
}
