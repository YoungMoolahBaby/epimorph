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
use epimorph::paracrine::{evaluate_stage_paracrine, AxisVerdict, ParacrineStage, ALL_PARACRINE_AXES};
use epimorph::signature::HormonalAxis;
use epimorph::Evidence;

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
fn real_gse174712_all_8_genital_tubercles_pass_stage3_patterning_and_shh_vegfa_paracrine() {
    let gt_paths = [
        "fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E14.5_F1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E16.5_M1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E16.5_F1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E18.5_M1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E18.5_M2_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E18.5_F1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E18.5_F2_log2cpm.tsv",
    ];
    for path in gt_paths {
        let comps = load_mapped(path, Species::Mouse);
        // 1. Calibrated Stage 3 patterning passes on all 8 real embryonic genital tubercles!
        let aud = evaluate_calibrated_patterning(
            &comps["epithelium"],
            &comps["mesenchyme"],
            TissueAge::EmbryonicReference,
        );
        assert_eq!(
            aud.verdict,
            CalibratedPatterningVerdict::Pass,
            "real GT '{}' failed calibrated-patterning: {:?}",
            path,
            aud
        );
        // Strict adult TERT gate rejects fetal telomerase (TERT=2.27-3.10) unless TissueAge::EmbryonicReference!
        let adult_aud = evaluate_calibrated_patterning(
            &comps["epithelium"],
            &comps["mesenchyme"],
            TissueAge::Adult,
        );
        assert!(matches!(
            adult_aud.verdict,
            CalibratedPatterningVerdict::RejectedSafetyEscape { gene: "TERT", .. }
        ));

        // 2. Stage 3 paracrine epithelium_shh_ptch1 passes on all 8 real genital tubercles!
        let p_profs = load_paracrine_profiles(path);
        let p_rep = evaluate_stage_paracrine(ParacrineStage::Patterning, &p_profs);
        let shh_ax = p_rep.axes.iter().find(|a| a.axis == "epithelium_shh_ptch1").unwrap();
        assert_eq!(
            shh_ax.verdict,
            AxisVerdict::Pass,
            "real GT '{}' failed epithelium_shh_ptch1: {:?}",
            path,
            shh_ax
        );

        // 3. Stage 4 paracrine mesenchyme_vegfa_kdr passes on all 8 real genital tubercles!
        let o_rep = evaluate_stage_paracrine(ParacrineStage::Outgrowth, &p_profs);
        let vegf_ax = o_rep.axes.iter().find(|a| a.axis == "mesenchyme_vegfa_kdr").unwrap();
        assert_eq!(
            vegf_ax.verdict,
            AxisVerdict::Pass,
            "real GT '{}' failed mesenchyme_vegfa_kdr: {:?}",
            path,
            vegf_ax
        );
    }

    // 5/9 paracrine axes are now empirically calibrated to Evidence::Mammal!
    let calibrated_axes = ALL_PARACRINE_AXES
        .iter()
        .filter(|a| a.provenance.quantification == Evidence::Mammal)
        .count();
    assert_eq!(calibrated_axes, 5);
}

#[test]
fn stage3_patterning_rejects_wrong_organ_digit_tips_ectopic_shh_and_deaf_mesenchyme() {
    // 1. Real mouse digit tips (GSE143888 12dpa & GSE135985 Regen_10dpa) fail organ-specific SHH!
    for digit_path in [
        "fixtures/geo/GSE143888/compartments_12dpa_log2cpm.tsv",
        "fixtures/geo/GSE135985/compartments_Regen_10dpa_log2cpm.tsv",
    ] {
        let comps = load_mapped(digit_path, Species::Mouse);
        let aud = evaluate_calibrated_patterning(
            &comps["epithelium"],
            &comps["mesenchyme"],
            TissueAge::Adult,
        );
        assert!(
            matches!(aud.verdict, CalibratedPatterningVerdict::RejectedMissingEpithelialShh { .. }),
            "digit tip '{}' should fail missing epithelial SHH, got {:?}",
            digit_path,
            aud
        );
    }

    // 2. Flat/ectopic mesenchymal SHH overexpression mimic fails polarization!
    let gt = load_mapped("fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv", Species::Mouse);
    let mut flat_mes = gt["mesenchyme"].clone();
    flat_mes.insert("SHH".to_string(), 3.0);
    assert!(matches!(
        evaluate_calibrated_patterning(&gt["epithelium"], &flat_mes, TissueAge::EmbryonicReference).verdict,
        CalibratedPatterningVerdict::RejectedEctopicOrFlatShh { .. }
    ));

    // 3. Deaf Hedgehog mesenchyme (PTCH1=1.0) fails!
    let mut deaf_mes = gt["mesenchyme"].clone();
    deaf_mes.insert("PTCH1".to_string(), 1.0);
    assert!(matches!(
        evaluate_calibrated_patterning(&gt["epithelium"], &deaf_mes, TissueAge::EmbryonicReference).verdict,
        CalibratedPatterningVerdict::RejectedDeafPatterningMesenchyme { .. }
    ));
}

#[test]
fn real_gse174712_stage5_either_sex_maturation_separates_replicates_bipotential_cais_and_cancer() {
    // Calibration (M1, F1) AND unseen biological holdout replicates (M2, F2):
    let m1 = &load_mapped("fixtures/geo/GSE174712/compartments_E18.5_M1_log2cpm.tsv", Species::Mouse)["mesenchyme"];
    let m2 = &load_mapped("fixtures/geo/GSE174712/compartments_E18.5_M2_log2cpm.tsv", Species::Mouse)["mesenchyme"];
    let f1 = &load_mapped("fixtures/geo/GSE174712/compartments_E18.5_F1_log2cpm.tsv", Species::Mouse)["mesenchyme"];
    let f2 = &load_mapped("fixtures/geo/GSE174712/compartments_E18.5_F2_log2cpm.tsv", Species::Mouse)["mesenchyme"];

    // 1. Males (M1 + holdout M2) PASS Androgen and FAIL Estrogen!
    for (lbl, mes) in [("E18.5_M1", m1), ("E18.5_M2", m2)] {
        let a = evaluate_calibrated_maturation(HormonalAxis::Androgen, mes, TissueAge::EmbryonicReference);
        let e = evaluate_calibrated_maturation(HormonalAxis::Estrogen, mes, TissueAge::EmbryonicReference);
        assert_eq!(a.verdict, CalibratedMaturationVerdict::Pass, "{} failed androgen: {:?}", lbl, a);
        assert!(matches!(
            e.verdict,
            CalibratedMaturationVerdict::RejectedWrongHormonalAxis { axis: HormonalAxis::Estrogen, .. }
        ), "{} falsely passed estrogen: {:?}", lbl, e);
    }

    // 2. Females (F1 + holdout F2) PASS Estrogen and FAIL Androgen!
    for (lbl, mes) in [("E18.5_F1", f1), ("E18.5_F2", f2)] {
        let e = evaluate_calibrated_maturation(HormonalAxis::Estrogen, mes, TissueAge::EmbryonicReference);
        let a = evaluate_calibrated_maturation(HormonalAxis::Androgen, mes, TissueAge::EmbryonicReference);
        assert_eq!(e.verdict, CalibratedMaturationVerdict::Pass, "{} failed estrogen: {:?}", lbl, e);
        assert!(matches!(
            a.verdict,
            CalibratedMaturationVerdict::RejectedWrongHormonalAxis { axis: HormonalAxis::Androgen, .. }
        ), "{} falsely passed androgen: {:?}", lbl, a);
    }

    // 3. Bipotential E14.5 & early E16.5 fail maturation (Srd5a2 < 2.5)!
    for path in [
        "fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E14.5_F1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E16.5_M1_log2cpm.tsv",
        "fixtures/geo/GSE174712/compartments_E16.5_F1_log2cpm.tsv",
    ] {
        let mes = &load_mapped(path, Species::Mouse)["mesenchyme"];
        for axis in [HormonalAxis::Androgen, HormonalAxis::Estrogen] {
            assert!(matches!(
                evaluate_calibrated_maturation(axis, mes, TissueAge::EmbryonicReference).verdict,
                CalibratedMaturationVerdict::RejectedImmatureOrWrongOrgan { .. }
            ));
        }
    }

    // 4. Complete Androgen Insensitivity (CAIS / unliganded AR mimic): high AR + SRD5A2 + IGF1,
    // but ESR1 stays unrepressed (4.6) and MAFB drops -> rejected on Androgen axis!
    let mut cais = m1.clone();
    cais.insert("ESR1".to_string(), 4.6);
    cais.insert("MAFB".to_string(), 2.0);
    assert!(matches!(
        evaluate_calibrated_maturation(HormonalAxis::Androgen, &cais, TissueAge::EmbryonicReference).verdict,
        CalibratedMaturationVerdict::RejectedWrongHormonalAxis { .. }
    ));

    // 5. Real mouse digit tip & 18/18 real human osteosarcomas (even with LIN28A masked) fail BOTH axes!
    let digit = &load_mapped("fixtures/geo/GSE143888/compartments_12dpa_log2cpm.tsv", Species::Mouse)["mesenchyme"];
    for axis in [HormonalAxis::Androgen, HormonalAxis::Estrogen] {
        assert_ne!(
            evaluate_calibrated_maturation(axis, digit, TissueAge::Adult).verdict,
            CalibratedMaturationVerdict::Pass
        );
    }

    let os = load_mapped("fixtures/geo/GSE99671/human_osteosarcoma_vs_normal_log2cpm.tsv", Species::Human);
    for (name, genes) in os.iter().filter(|(k, _)| k.ends_with('T')) {
        let mut masked = genes.clone();
        masked.insert("LIN28A".to_string(), 0.0);
        for axis in [HormonalAxis::Androgen, HormonalAxis::Estrogen] {
            assert_ne!(
                evaluate_calibrated_maturation(axis, &masked, TissueAge::EmbryonicReference).verdict,
                CalibratedMaturationVerdict::Pass,
                "osteosarcoma '{}' passed Stage 5 {:?}!",
                name,
                axis
            );
        }
    }
}

#[test]
fn cli_calibrated_patterning_and_maturation_work_end_to_end() {
    let p = Command::new(BIN)
        .args([
            "calibrated-patterning",
            "fixtures/geo/GSE174712/compartments_E14.5_M1_log2cpm.tsv",
            "--species",
            "mouse",
            "--age",
            "embryonic",
            "--format",
            "json",
        ])
        .output()
        .expect("run calibrated-patterning");
    assert_eq!(p.status.code(), Some(0));
    let p_out = String::from_utf8_lossy(&p.stdout);
    assert!(p_out.contains("\"passed\": true"));
    assert!(p_out.contains("\"citation\": \"GSE174712;GSE175498;GSE143888;GSE135985\""));

    let m = Command::new(BIN)
        .args([
            "calibrated-maturation",
            "fixtures/geo/GSE174712/compartments_E18.5_M2_log2cpm.tsv",
            "--axis",
            "androgen",
            "--species",
            "mouse",
            "--age",
            "embryonic",
            "--format",
            "json",
        ])
        .output()
        .expect("run calibrated-maturation");
    // Exits 2 because non-mesenchymal compartments fail while mesenchyme passes!
    assert_eq!(m.status.code(), Some(2));
    let m_out = String::from_utf8_lossy(&m.stdout);
    assert!(m_out.contains("\"sample\": \"mesenchyme\""));
    assert!(m_out.contains("\"passed\": true"));
}
