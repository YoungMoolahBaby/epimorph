use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

use epimorph::calibrated::{
    evaluate_calibrated_maturation, evaluate_calibrated_patterning, CalibratedMaturationVerdict,
    CalibratedPatterningVerdict, TissueAge,
};
use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::normalize::{normalize_mapped_sample, InputScale};
use epimorph::orthologs::{map_to_human, Species};
use epimorph::paracrine::{evaluate_stage_paracrine, AxisVerdict, ParacrineStage};
use epimorph::signature::HormonalAxis;

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

fn load_mapped(path: &str) -> BTreeMap<String, BTreeMap<String, f64>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("read '{}': {}", path, e));
    let mat = parse_matrix(&text, CollisionPolicy::Max).expect("parse TSV");
    let mut out = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(Species::Mouse, &col.genes, CollisionPolicy::Max);
        out.insert(col.name.clone(), mapped.genes);
    }
    out
}

fn load_paracrine_profiles(path: &str) -> BTreeMap<String, epimorph::signature::ExpressionProfile> {
    let text = fs::read_to_string(path).expect("read compartment TSV");
    let mat = parse_matrix(&text, CollisionPolicy::Max).expect("parse TSV");
    let mut out = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(Species::Mouse, &col.genes, CollisionPolicy::Max);
        let norm = normalize_mapped_sample(&mapped, None, InputScale::Log2Cpm).unwrap();
        out.insert(col.name.to_ascii_lowercase(), norm.profile);
    }
    out
}

#[test]
fn degas_cross_lab_cohn_gse175498_passes_stage3_patterning_and_paracrine_and_fails_stage5() {
    for path in [
        "fixtures/geo/GSE175498/compartments_E14.5_Cohn_Male_log2cpm.tsv",
        "fixtures/geo/GSE175498/compartments_E14.5_Cohn_Female_log2cpm.tsv",
    ] {
        let comps = load_mapped(path);

        // 1. Independent lab (Armfield & Cohn 2021) passes Stage 3 calibrated patterning!
        let aud = evaluate_calibrated_patterning(
            &comps["epithelium"],
            &comps["mesenchyme"],
            TissueAge::EmbryonicReference,
        );
        assert_eq!(
            aud.verdict,
            CalibratedPatterningVerdict::Pass,
            "independent Cohn lab '{}' failed calibrated-patterning: {:?}",
            path,
            aud
        );
        assert!(aud.epi_shh > 5.5, "expected strong Cohn lab epithelial Shh, got {}", aud.epi_shh);

        // 2. Independent lab passes Stage 3 epithelium_shh_ptch1 AND Stage 4 mesenchyme_vegfa_kdr!
        let p_profs = load_paracrine_profiles(path);
        let p3 = evaluate_stage_paracrine(ParacrineStage::Patterning, &p_profs);
        let shh = p3.axes.iter().find(|a| a.axis == "epithelium_shh_ptch1").unwrap();
        assert_eq!(shh.verdict, AxisVerdict::Pass, "Cohn lab SHH paracrine failed: {:?}", shh);

        let p4 = evaluate_stage_paracrine(ParacrineStage::Outgrowth, &p_profs);
        let vegf = p4.axes.iter().find(|a| a.axis == "mesenchyme_vegfa_kdr").unwrap();
        assert_eq!(vegf.verdict, AxisVerdict::Pass, "Cohn lab VEGFA paracrine failed: {:?}", vegf);

        // 3. Bipotential E14.5 Cohn lab tubercles cleanly fail Stage 5 maturation on BOTH axes!
        for axis in [HormonalAxis::Androgen, HormonalAxis::Estrogen] {
            assert!(matches!(
                evaluate_calibrated_maturation(axis, &comps["mesenchyme"], TissueAge::EmbryonicReference).verdict,
                CalibratedMaturationVerdict::RejectedImmatureOrWrongOrgan { .. }
            ));
        }
    }
}

#[test]
fn degas_stage5_is_cell_cycle_independent_and_blocks_runaway_proliferation_and_inflammation() {
    let m1 = load_mapped("fixtures/geo/GSE174712/compartments_E18.5_M1_log2cpm.tsv")
        .remove("mesenchyme")
        .unwrap();

    // 1. Maturing adult male organ decelerating proliferation toward Stage 6 (cc = 4.2, TERT = 0.2)
    // STILL PASSES Stage 5 Androgen maturation (R8 cell-cycle independence)!
    let mut adult_maturing_male = m1.clone();
    adult_maturing_male.insert("TERT".to_string(), 0.2);
    for cc in ["MKI67", "TOP2A", "CDK1", "BIRC5"] {
        adult_maturing_male.insert(cc.to_string(), 4.2);
    }
    assert_eq!(
        evaluate_calibrated_maturation(HormonalAxis::Androgen, &adult_maturing_male, TissueAge::Adult).verdict,
        CalibratedMaturationVerdict::Pass
    );
    // And still fails Estrogen!
    assert!(matches!(
        evaluate_calibrated_maturation(HormonalAxis::Estrogen, &adult_maturing_male, TissueAge::Adult).verdict,
        CalibratedMaturationVerdict::RejectedWrongHormonalAxis { .. }
    ));

    // 2. Runaway hyperproliferative tumor (cc = 9.5) is rejected by Stage 5!
    let mut hyper = adult_maturing_male.clone();
    for cc in ["MKI67", "TOP2A", "CDK1", "BIRC5"] {
        hyper.insert(cc.to_string(), 9.5);
    }
    assert!(matches!(
        evaluate_calibrated_maturation(HormonalAxis::Androgen, &hyper, TissueAge::Adult).verdict,
        CalibratedMaturationVerdict::RejectedRunawayProliferation { .. }
    ));

    // 3. Chronic inflammatory stroma (TNF=7.5) is rejected by Stage 5!
    let mut inflamed = adult_maturing_male.clone();
    inflamed.insert("TNF".to_string(), 7.5);
    assert!(matches!(
        evaluate_calibrated_maturation(HormonalAxis::Androgen, &inflamed, TissueAge::Adult).verdict,
        CalibratedMaturationVerdict::RejectedChronicInflammation { gene: "TNF", .. }
    ));
}

#[test]
fn degas_stage3_blocks_epithelial_teratoma_escape_and_mesenchymal_inflammation_and_cli_missing_flag() {
    let gt = load_mapped("fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv");

    // 1. Epithelial LIN28A teratoma/carcinoma escape is rejected even when mesenchyme is clean!
    let mut bad_epi = gt["epithelium"].clone();
    bad_epi.insert("LIN28A".to_string(), 4.0);
    assert!(matches!(
        evaluate_calibrated_patterning(&bad_epi, &gt["mesenchyme"], TissueAge::EmbryonicReference).verdict,
        CalibratedPatterningVerdict::RejectedSafetyEscape { compartment: "epithelium", gene: "LIN28A", .. }
    ));

    // 2. Chronic inflammation (IL1B=8.0) in mesenchyme is rejected during Stage 3 patterning!
    let mut bad_mes = gt["mesenchyme"].clone();
    bad_mes.insert("IL1B".to_string(), 8.0);
    assert!(matches!(
        evaluate_calibrated_patterning(&gt["epithelium"], &bad_mes, TissueAge::EmbryonicReference).verdict,
        CalibratedPatterningVerdict::RejectedChronicInflammation { gene: "IL1B", .. }
    ));

    // 3. CLI prints explicit stderr message when --age value is omitted!
    let out = Command::new(BIN)
        .args(["calibrated-patterning", "fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv", "--age"])
        .output()
        .expect("run calibrated-patterning missing --age");
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("--age requires"));
}
