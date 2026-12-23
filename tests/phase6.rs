use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::mex::{aggregate_mex_compartments, aggregate_mex_whole};
use epimorph::normalize::{normalize_mapped_sample, InputScale};
use epimorph::orthologs::{map_to_human, Species};
use epimorph::paracrine::{evaluate_stage_paracrine, AxisVerdict, ParacrineStage, ALL_PARACRINE_AXES};
use epimorph::signature::{evaluate_stage_signature, StageGate};
use epimorph::Evidence;

fn load_geo_compartments(path: &str) -> BTreeMap<String, epimorph::signature::ExpressionProfile> {
    let text = fs::read_to_string(path).expect("read real GSE143888 TSV");
    let mat = parse_matrix(&text, CollisionPolicy::Max).expect("parse GSE143888 TSV");
    let mut out = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(Species::Mouse, &col.genes, CollisionPolicy::Max);
        let norm = normalize_mapped_sample(&mapped, None, InputScale::Log2Cpm).unwrap();
        out.insert(col.name.to_ascii_lowercase(), norm.profile);
    }
    out
}

#[test]
fn real_gse143888_timecourse_verifies_longitudinal_waves_and_organ_specificity() {
    let text = fs::read_to_string("fixtures/geo/GSE143888/whole_timecourse_log2cpm.tsv")
        .expect("read whole_timecourse_log2cpm.tsv");
    let mat = parse_matrix(&text, CollisionPolicy::Max).expect("parse whole_timecourse");
    assert_eq!(mat.samples.len(), 5);

    let by_name: BTreeMap<&str, &BTreeMap<String, f64>> = mat
        .samples
        .iter()
        .map(|s| (s.name.as_str(), &s.genes))
        .collect();

    // 1. Mmp9 ECM remodeling surges > +4 log2FC from UA to 14dpa.
    let mmp9_ua = by_name["UA"]["Mmp9"];
    let mmp9_14 = by_name["14dpa"]["Mmp9"];
    assert!(mmp9_14 - mmp9_ua > 4.0, "expected Mmp9 surge > 4 log2FC, got {} -> {}", mmp9_ua, mmp9_14);

    // 2. Msx1, Osm, Ngf, and Tgfb3 all peak at 12dpa and return toward baseline by 17dpa.
    for g in ["Msx1", "Osm", "Ngf", "Tgfb3"] {
        let ua = by_name["UA"][g];
        let d12 = by_name["12dpa"][g];
        let d17 = by_name["17dpa"][g];
        assert!(d12 > ua && d12 > d17, "expected 12dpa peak for {}: UA={} 12dpa={} 17dpa={}", g, ua, d12, d17);
    }

    // 3. Zero pluripotency escape (Lin28a == 0, Nanog < 0.2) across all 5 real time points.
    for s in &mat.samples {
        assert!(s.genes["Lin28a"] < 0.05, "unexpected Lin28a in {}", s.name);
        assert!(s.genes["Nanog"] < 0.20, "unexpected Nanog in {}", s.name);
        // 4. Organ specificity: mouse digit tip has zero Shh and zero Srd5a2!
        assert_eq!(s.genes["Shh"], 0.0, "digit tip should not express Shh");
        assert_eq!(s.genes["Srd5a2"], 0.0, "digit tip should not express Srd5a2");
    }
}

#[test]
fn real_gse143888_compartments_validate_lineage_separation_and_en1_compartment_specificity() {
    let text = fs::read_to_string("fixtures/geo/GSE143888/compartments_14dpa_log2cpm.tsv")
        .expect("read compartments_14dpa_log2cpm.tsv");
    let mat = parse_matrix(&text, CollisionPolicy::Max).unwrap();
    let raw: BTreeMap<&str, &BTreeMap<String, f64>> = mat
        .samples
        .iter()
        .map(|s| (s.name.as_str(), &s.genes))
        .collect();

    // Real En1 biology: ventral paw epithelium strongly expresses En1 (>7.5),
    // while regenerating 14dpa blastema mesenchyme suppresses En1 (< 1.0)!
    assert!(raw["epithelium"]["En1"] > 7.5);
    assert!(raw["mesenchyme"]["En1"] < 1.0);

    // Real lineage markers cleanly separate all 5 compartments:
    assert!(raw["epithelium"]["Krt17"] > 9.0);
    assert!(raw["macrophage"]["Mrc1"] > 9.0);
    assert!(raw["endothelium"]["Kdr"] > 8.0);
    assert!(raw["schwann_nerve"]["Pdgfa"] > 8.0);
    assert!(raw["mesenchyme"]["Prrx1"] > 9.0);
    assert!(raw["mesenchyme"]["Hoxa13"] > 5.0);
    assert_eq!(raw["epithelium"]["Hoxa13"], 0.0);

    // Stage 2 Blastema identity score is cleanly enriched in mesenchyme vs immune/Schwann compartments.
    let comps = load_geo_compartments("fixtures/geo/GSE143888/compartments_12dpa_log2cpm.tsv");
    let mes_id = evaluate_stage_signature(StageGate::Blastema, &comps["mesenchyme"]).identity_score;
    let mac_id = evaluate_stage_signature(StageGate::Blastema, &comps["macrophage"]).identity_score;
    let sch_id = evaluate_stage_signature(StageGate::Blastema, &comps["schwann_nerve"]).identity_score;
    assert!(mes_id >= 0.70, "expected mesenchyme blastema identity >= 0.70, got {}", mes_id);
    assert!(mac_id < 0.25 && sch_id < 0.25);
}

#[test]
fn real_gse143888_11dpa_validates_calibrated_mammalian_paracrine_axes() {
    let comps_11 = load_geo_compartments("fixtures/geo/GSE143888/compartments_11dpa_log2cpm.tsv");

    // Schwann Pdgfa -> Mesenchyme Pdgfra (johnston2016) passes on real 11dpa GSE143888 data!
    let rep_b = evaluate_stage_paracrine(ParacrineStage::Blastema, &comps_11);
    let pdgf = rep_b.axes.iter().find(|a| a.axis == "schwann_pdgfa_pdgfra").unwrap();
    assert_eq!(pdgf.verdict, AxisVerdict::Pass, "real 11dpa Pdgfa->Pdgfra failed: {:?}", pdgf);

    // Epithelium Wnt5a -> Mesenchyme Ror2 passes on real 11dpa GSE143888 data!
    let rep_w = evaluate_stage_paracrine(ParacrineStage::PermissiveWound, &comps_11);
    let wnt = rep_w.axes.iter().find(|a| a.axis == "wound_epidermis_wnt5a_ror2").unwrap();
    assert_eq!(wnt.verdict, AxisVerdict::Pass, "real 11dpa Wnt5a->Ror2 failed: {:?}", wnt);

    // Mesenchyme Fgf10 -> Epithelium Fgfr2 passes on real 11dpa GSE143888 data!
    let rep_p = evaluate_stage_paracrine(ParacrineStage::Patterning, &comps_11);
    let fgf = rep_p.axes.iter().find(|a| a.axis == "mesenchyme_fgf10_fgfr2").unwrap();
    assert_eq!(fgf.verdict, AxisVerdict::Pass, "real 11dpa Fgf10->Fgfr2 failed: {:?}", fgf);

    // Verify empirically validated axes carry quantification == Evidence::Mammal (R9).
    let calibrated_count = ALL_PARACRINE_AXES
        .iter()
        .filter(|a| a.provenance.quantification == Evidence::Mammal)
        .count();
    assert!(calibrated_count >= 3, "expected >= 3 empirically calibrated paracrine axes, got {}", calibrated_count);
}

#[test]
fn mex_streaming_aggregator_handles_whole_and_compartment_stratification() {
    let tmp = std::env::temp_dir().join("epimorph_mex_test");
    let _ = fs::create_dir_all(&tmp);
    let genes_path: PathBuf = tmp.join("genes.tsv");
    let mtx_path: PathBuf = tmp.join("matrix.mtx");

    // 4 genes: Col1a2 (mesenchyme marker), Krt14 (epithelium marker), Prrx1, Krt17
    fs::write(
        &genes_path,
        "ENSMUSG1\tCol1a2\nENSMUSG2\tKrt14\nENSMUSG3\tPrrx1\nENSMUSG4\tKrt17\n",
    )
    .unwrap();
    // 2 cells: cell 1 = mesenchyme (Col1a2=5, Prrx1=8), cell 2 = epithelium (Krt14=6, Krt17=9)
    fs::write(
        &mtx_path,
        "%%MatrixMarket matrix coordinate integer general\n4 2 4\n1 1 5\n3 1 8\n2 2 6\n4 2 9\n",
    )
    .unwrap();

    let whole = aggregate_mex_whole(&genes_path, &mtx_path).unwrap();
    assert_eq!(whole.total_cells, 2);
    assert_eq!(whole.total_umis, 28);
    assert_eq!(whole.counts["Prrx1"], 8);
    assert_eq!(whole.counts["Krt17"], 9);

    let comp = aggregate_mex_compartments(&genes_path, &mtx_path).unwrap();
    assert_eq!(comp.compartment_cells["mesenchyme"], 1);
    assert_eq!(comp.compartment_cells["epithelium"], 1);
    assert_eq!(comp.counts["mesenchyme"]["Prrx1"], 8);
    assert_eq!(comp.counts["mesenchyme"]["Krt17"], 0);
    assert_eq!(comp.counts["epithelium"]["Krt17"], 9);
    assert_eq!(comp.counts["epithelium"]["Prrx1"], 0);

    let _ = fs::remove_dir_all(&tmp);
}
