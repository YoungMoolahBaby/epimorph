use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::normalize::{normalize_mapped_sample, InputScale};
use epimorph::orthologs::{map_to_human, Species};
use epimorph::paracrine::{evaluate_stage_paracrine, AxisVerdict, ParacrineStage};
use epimorph::signature::ExpressionProfile;
use epimorph::spatial::{evaluate_stage3_spatial, parse_spatial_spots, SpatialDataset, SpatialVerdict, SpotCompartment};

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

fn load_spatial_fixture() -> SpatialDataset {
    let text = fs::read_to_string("fixtures/synthetic/stage3_spatial_grid.tsv")
        .expect("read stage3_spatial_grid.tsv");
    parse_spatial_spots(&text).expect("parse spatial grid")
}

fn load_paracrine_compartments() -> BTreeMap<String, ExpressionProfile> {
    let text = fs::read_to_string("fixtures/synthetic/compartment_paracrine_matrix.tsv")
        .expect("read compartment_paracrine_matrix.tsv");
    let mat = parse_matrix(&text, CollisionPolicy::Max).expect("parse paracrine matrix");
    let mut out = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(Species::Human, &col.genes, CollisionPolicy::Max);
        let norm = normalize_mapped_sample(&mapped, None, InputScale::PreScaled01).unwrap();
        out.insert(col.name.to_ascii_lowercase(), norm.profile);
    }
    out
}

// --- Phase 3 Exit Criterion 1 & 2: Positive pass, spot-permutation killer, and coordinate-scale invariance ---

#[test]
fn spatial_grid_passes_and_is_invariant_to_coordinate_unit_scaling_and_translation() {
    let base = load_spatial_fixture();
    let base_audit = evaluate_stage3_spatial(&base);
    assert_eq!(base_audit.verdict, SpatialVerdict::Pass, "got {:?}", base_audit.verdict);
    assert!(base_audit.derived_spatial_polarity >= 0.70);

    // Scale coordinates by 1000x (mm -> um), rotate by 53 degrees, and translate by (+500, -200).
    let theta = 53.0_f64.to_radians();
    let (sin_t, cos_t) = theta.sin_cos();
    let mut transformed = base.clone();
    for s in &mut transformed.spots {
        let rx = s.x * cos_t - s.y * sin_t;
        let ry = s.x * sin_t + s.y * cos_t;
        s.x = rx * 1000.0 + 500.0;
        s.y = ry * 1000.0 - 200.0;
    }
    let tr_audit = evaluate_stage3_spatial(&transformed);
    assert_eq!(tr_audit.verdict, SpatialVerdict::Pass);
    assert!((tr_audit.derived_spatial_polarity - base_audit.derived_spatial_polarity).abs() < 1e-10);
}

#[test]
fn spatial_spot_permutation_preserving_exact_bulk_histograms_is_rejected() {
    // Deterministic permutation of (x, y) coordinates across spots: every single gene keeps the
    // exact same bulk mean, variance, and histogram, while spatial organization is destroyed!
    let base = load_spatial_fixture();
    let mut shuffled = base.clone();
    let n = shuffled.spots.len();
    let orig_coords: Vec<(f64, f64)> = base.spots.iter().map(|s| (s.x, s.y)).collect();
    for i in 0..n {
        // Bijective permutation with stride 7 (gcd(7, 24) = 1)
        let j = (i * 7 + 5) % n;
        shuffled.spots[i].x = orig_coords[j].0;
        shuffled.spots[i].y = orig_coords[j].1;
    }

    let audit = evaluate_stage3_spatial(&shuffled);
    assert!(
        matches!(
            audit.verdict,
            SpatialVerdict::RejectedLowAutocorrelation { .. }
                | SpatialVerdict::RejectedGradientCollapse { .. }
        ),
        "permuted spots must fail spatial audit, got {:?}",
        audit.verdict
    );
}

// --- Phase 3 Exit Criterion 3: Uniform ectopic overexpression (flat field, no NaN) ---

#[test]
fn spatial_uniform_flat_overexpression_is_rejected_without_nan() {
    let mut flat = load_spatial_fixture();
    for s in &mut flat.spots {
        for v in s.genes.values_mut() {
            *v = 0.90;
        }
    }
    let audit = evaluate_stage3_spatial(&flat);
    assert!(audit.derived_spatial_polarity.is_finite());
    assert!(matches!(audit.verdict, SpatialVerdict::RejectedFlatField { .. }));
}

// --- Phase 3 Exit Criterion 4: Mislocalized / inverted responder distance-decay mimic ---

#[test]
fn spatial_inverted_ptch1_responder_peaking_far_from_shh_organizer_is_rejected() {
    // SHH stays in epithelium (y=0), HOXA13/HOXD13/WNT5A keep clean P-D gradient,
    // BUT mesenchymal PTCH1/GLI1 peak at y=3 (far from SHH) instead of y=1 (adjacent to SHH)!
    let mut inverted = load_spatial_fixture();
    for s in &mut inverted.spots {
        if s.compartment == SpotCompartment::Mesenchyme {
            let far_signal = (s.y / 3.0).clamp(0.15, 0.95);
            s.genes.insert("PTCH1".to_string(), far_signal);
            s.genes.insert("GLI1".to_string(), far_signal * 0.95);
        }
    }
    let audit = evaluate_stage3_spatial(&inverted);
    assert!(
        matches!(audit.verdict, SpatialVerdict::RejectedResponderDecoupled { .. }),
        "inverted PTCH1/GLI1 responder must fail distance decay, got {:?}",
        audit.verdict
    );
}

// --- Phase 3 Exit Criteria 5 & 6: Paracrine deaf-receiver and wrong-compartment autocrine mimics ---

#[test]
fn paracrine_all_four_stages_pass_on_clean_compartment_matrix() {
    let comps = load_paracrine_compartments();
    for stage in [
        ParacrineStage::PermissiveWound,
        ParacrineStage::Blastema,
        ParacrineStage::Patterning,
        ParacrineStage::Outgrowth,
    ] {
        let rep = evaluate_stage_paracrine(stage, &comps);
        assert!(rep.passed, "stage {:?} failed unexpectedly: {:?}", stage, rep.axes);
    }
}

#[test]
fn paracrine_deaf_receiver_and_wrong_compartment_autocrine_mimics_are_rejected() {
    // 1. Deaf receiver: schwann_nerve secretes PDGFA/OSM/NRG1, but mesenchyme lacks PDGFRA/OSMR/ERBB3.
    let mut deaf = load_paracrine_compartments();
    deaf.get_mut("mesenchyme")
        .unwrap()
        .genes
        .insert("PDGFRA".to_string(), 0.05);
    let rep_deaf = evaluate_stage_paracrine(ParacrineStage::Blastema, &deaf);
    assert!(!rep_deaf.passed);
    assert!(rep_deaf.axes.iter().any(|a| matches!(
        a.verdict,
        AxisVerdict::RejectedDeafReceiver { receptor: "PDGFRA", .. }
    )));

    // 2. Wrong-compartment (autocrine) mimic: put PDGFA=0.90 in mesenchyme while schwann_nerve PDGFA=0.05!
    let mut autocrine = load_paracrine_compartments();
    autocrine
        .get_mut("mesenchyme")
        .unwrap()
        .genes
        .insert("PDGFA".to_string(), 0.90);
    autocrine
        .get_mut("schwann_nerve")
        .unwrap()
        .genes
        .insert("PDGFA".to_string(), 0.05);
    let rep_auto = evaluate_stage_paracrine(ParacrineStage::Blastema, &autocrine);
    assert!(!rep_auto.passed);
    assert!(rep_auto.axes.iter().any(|a| matches!(
        a.verdict,
        AxisVerdict::RejectedWeakSender { ligand: "PDGFA", .. }
    )));
}

// --- Phase 3 Exit Criterion 7: End-to-end CLI spatial & paracrine tests ---

#[test]
fn cli_spatial_and_paracrine_subcommands_work_end_to_end() {
    let sp = Command::new(BIN)
        .args(["spatial", "fixtures/synthetic/stage3_spatial_grid.tsv", "--format", "json"])
        .output()
        .expect("run epimorph spatial");
    assert!(sp.status.success(), "spatial failed: {}", String::from_utf8_lossy(&sp.stderr));
    let sp_out = String::from_utf8_lossy(&sp.stdout);
    assert!(sp_out.contains("\"passed\": true"));

    let pa = Command::new(BIN)
        .args([
            "paracrine",
            "fixtures/synthetic/compartment_paracrine_matrix.tsv",
            "--stage",
            "blastema",
            "--format",
            "json",
        ])
        .output()
        .expect("run epimorph paracrine");
    assert!(pa.status.success(), "paracrine failed: {}", String::from_utf8_lossy(&pa.stderr));
    let pa_out = String::from_utf8_lossy(&pa.stdout);
    assert!(pa_out.contains("\"passed\": true"));
    assert!(pa_out.contains("schwann_pdgfa_pdgfra"));
}
