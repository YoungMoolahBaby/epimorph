use std::collections::BTreeMap;
use std::fs;
use std::process::Command;

use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::normalize::{
    normalize_mapped_sample, normalize_sample, InputScale, NormalizationError,
    DEFAULT_MIN_BACKGROUND_GENES,
};
use epimorph::orthologs::{map_to_human, Species};
use epimorph::signature::{evaluate_stage_signature, SignatureVerdict, StageGate};

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

fn load_mouse_blastema_fixture() -> String {
    fs::read_to_string("fixtures/synthetic/mouse_blastema_benchmark.tsv")
        .expect("read mouse_blastema_benchmark.tsv")
}

fn load_human_wound_termination_fixture() -> String {
    fs::read_to_string("fixtures/synthetic/human_wound_and_termination.tsv")
        .expect("read human_wound_and_termination.tsv")
}

// --- Phase 1 Exit Criterion 1: 10x / 0.1x raw-count scale invariance ---

#[test]
fn raw_counts_10x_and_0_1x_rescaling_is_strictly_invariant() {
    let text = load_mouse_blastema_fixture();
    let matrix = parse_matrix(&text, CollisionPolicy::Sum).expect("parse mouse fixture");
    let scale = InputScale::RawCounts {
        min_background_genes: DEFAULT_MIN_BACKGROUND_GENES,
        explicit_library_size: None,
    };

    for col in &matrix.samples {
        let base_mapped = map_to_human(Species::Mouse, &col.genes, CollisionPolicy::Sum);
        let base_norm = normalize_mapped_sample(&base_mapped, col.spatial_polarity, scale).unwrap();
        let base_audit = evaluate_stage_signature(StageGate::Blastema, &base_norm.profile);

        for factor in [10.0_f64, 0.1_f64] {
            let scaled_raw: BTreeMap<String, f64> = col
                .genes
                .iter()
                .map(|(k, &v)| (k.clone(), v * factor))
                .collect();
            let mapped = map_to_human(Species::Mouse, &scaled_raw, CollisionPolicy::Sum);
            let norm = normalize_mapped_sample(&mapped, col.spatial_polarity, scale).unwrap();
            let audit = evaluate_stage_signature(StageGate::Blastema, &norm.profile);

            assert_eq!(
                std::mem::discriminant(&audit.verdict),
                std::mem::discriminant(&base_audit.verdict),
                "sample '{}' verdict kind flipped under {}x scaling: {:?} vs {:?}",
                col.name,
                factor,
                audit.verdict,
                base_audit.verdict
            );
            assert!(
                (audit.identity_score - base_audit.identity_score).abs() < 1e-12,
                "sample '{}' identity drifted under {}x scaling",
                col.name,
                factor
            );
            assert!(
                (audit.naive_score - base_audit.naive_score).abs() < 1e-12,
                "sample '{}' naive score drifted under {}x scaling",
                col.name,
                factor
            );
        }
    }
}

// --- Phase 1 Exit Criterion 2: Subset-CPM dead-tissue rejection ---

#[test]
fn raw_counts_subset_without_background_genes_is_rejected() {
    let mut small = BTreeMap::new();
    for g in ["PRRX1", "MSX1", "MSX2", "PDGFRA", "LEF1", "AXIN2"] {
        small.insert(g.to_string(), 5.0);
    }
    let scale = InputScale::RawCounts {
        min_background_genes: DEFAULT_MIN_BACKGROUND_GENES,
        explicit_library_size: None,
    };
    let err = normalize_sample(&small, None, scale).expect_err("subset raw-counts must be rejected");
    assert_eq!(
        err,
        NormalizationError::InsufficientBackgroundGenes {
            measured: 6,
            required: DEFAULT_MIN_BACKGROUND_GENES,
        }
    );
}

// --- Phase 1 Exit Criterion 3: Mouse Cxcl8 functional-homolog substitution + warning ---

#[test]
fn mouse_termination_substitutes_cxcl8_from_cxcl1_cxcl2_with_warning() {
    let text = load_mouse_blastema_fixture();
    let matrix = parse_matrix(&text, CollisionPolicy::Sum).expect("parse mouse fixture");
    let uninjured = matrix
        .samples
        .iter()
        .find(|s| s.name == "uninjured_stump")
        .expect("uninjured_stump column");
    assert!(!uninjured.genes.contains_key("Cxcl8"), "mouse fixture must not contain Cxcl8");

    let mapped = map_to_human(Species::Mouse, &uninjured.genes, CollisionPolicy::Sum);
    assert!(
        mapped.warnings.iter().any(|w| w.human_symbol == "CXCL8" && w.kind == "functional_homolog_substitution"),
        "expected explicit CXCL8 functional-homolog warning, got {:?}",
        mapped.warnings
    );

    let scale = InputScale::RawCounts {
        min_background_genes: DEFAULT_MIN_BACKGROUND_GENES,
        explicit_library_size: None,
    };
    let norm = normalize_mapped_sample(&mapped, None, scale).unwrap();
    let audit = evaluate_stage_signature(StageGate::Termination, &norm.profile);
    assert_eq!(
        audit.verdict,
        SignatureVerdict::Pass,
        "quiescent mouse uninjured_stump should pass Stage 6 termination via Cxcl1/Cxcl2->CXCL8, got {:?}",
        audit.verdict
    );

    // Now spike Cxcl1 + Cxcl2 + Cdkn2a + Il6 in mouse: must trigger SASP senescence rejection!
    let mut senescent_mouse = uninjured.genes.clone();
    senescent_mouse.insert("Cdkn2a".to_string(), 400.0);
    senescent_mouse.insert("Il6".to_string(), 120.0);
    senescent_mouse.insert("Cxcl1".to_string(), 120.0);
    senescent_mouse.insert("Cxcl2".to_string(), 120.0);
    senescent_mouse.insert("Mmp3".to_string(), 300.0);

    let mapped_s = map_to_human(Species::Mouse, &senescent_mouse, CollisionPolicy::Sum);
    let norm_s = normalize_mapped_sample(&mapped_s, None, scale).unwrap();
    let audit_s = evaluate_stage_signature(StageGate::Termination, &norm_s.profile);
    match audit_s.verdict {
        SignatureVerdict::RejectedExclusionTriggered(hits) => {
            assert!(hits.iter().any(|h| h.panel == "senescence_sasp"));
        }
        other => panic!("expected mouse SASP rejection, got {:?}", other),
    }
}

#[test]
fn mouse_divergent_fgf8_emits_cohn2011_warning() {
    let mut raw = BTreeMap::new();
    raw.insert("Fgf8".to_string(), 4.0);
    let mapped = map_to_human(Species::Mouse, &raw, CollisionPolicy::Max);
    assert!(
        mapped.warnings.iter().any(|w| w.human_symbol == "FGF8" && w.kind == "divergent_regulatory_role"),
        "expected FGF8 divergence warning, got {:?}",
        mapped.warnings
    );
}

// --- Phase 1 Exit Criterion 4: Duplicate gene row collision detection ---

#[test]
fn utf8_bom_prefixed_excel_csv_parses_cleanly() {
    let bom_csv = "\u{feff}# Excel UTF-8 BOM comment\ngene,s1\nPRRX1,0.8\nMSX1,0.7\n";
    let mat = parse_matrix(bom_csv, CollisionPolicy::Max).expect("BOM csv must parse");
    assert_eq!(mat.samples[0].genes.get("PRRX1"), Some(&0.8));
    assert_eq!(mat.samples[0].genes.get("MSX1"), Some(&0.7));
}

#[test]
fn r_write_csv_quoted_fields_and_case_collisions_are_handled() {
    let r_csv = "\"gene\",\"sample_1\"\n\"PRRX1\",\"10\"\n\"prrx1\",\"15\"\n\"MSX1\",\"20\"\n";
    let mat = parse_matrix(r_csv, CollisionPolicy::Sum).expect("R quoted csv must parse");
    assert_eq!(mat.samples[0].name, "sample_1");
    assert_eq!(mat.samples[0].genes.get("PRRX1"), Some(&25.0));
    assert_eq!(mat.collisions.len(), 1);
    assert_eq!(mat.collisions[0].occurrences, 2);
}

#[test]
fn fake_small_explicit_library_size_is_rejected() {
    let mut counts = BTreeMap::new();
    counts.insert("PRRX1".to_string(), 500.0);
    counts.insert("MSX1".to_string(), 500.0);
    let err = normalize_sample(
        &counts,
        None,
        InputScale::RawCounts {
            min_background_genes: 500,
            explicit_library_size: Some(100.0),
        },
    )
    .expect_err("explicit library size < observed total counts must fail");
    assert_eq!(
        err,
        NormalizationError::ExplicitLibrarySizeBelowObserved {
            explicit: 100.0,
            observed: 1000.0,
        }
    );
}

#[test]
fn mouse_single_homolog_cxcl2_spike_is_not_diluted_under_raw_counts() {
    let text = load_mouse_blastema_fixture();
    let matrix = parse_matrix(&text, CollisionPolicy::Sum).unwrap();
    let uninjured = matrix
        .samples
        .iter()
        .find(|s| s.name == "uninjured_stump")
        .unwrap();
    let mut single_homolog_sasp = uninjured.genes.clone();
    // Cxcl1 stays 0, ONLY Cxcl2 spikes to 60 counts (~60 CPM -> log2(61)/7.5 = 0.79 >> 0.35 peak ceiling)
    single_homolog_sasp.insert("Cxcl1".to_string(), 0.0);
    single_homolog_sasp.insert("Cxcl2".to_string(), 60.0);

    let mapped = map_to_human(Species::Mouse, &single_homolog_sasp, CollisionPolicy::Sum);
    let norm = normalize_mapped_sample(
        &mapped,
        None,
        InputScale::RawCounts {
            min_background_genes: DEFAULT_MIN_BACKGROUND_GENES,
            explicit_library_size: None,
        },
    )
    .unwrap();
    let audit = evaluate_stage_signature(StageGate::Termination, &norm.profile);
    match audit.verdict {
        SignatureVerdict::RejectedExclusionTriggered(hits) => {
            let hit = hits.iter().find(|h| h.panel == "senescence_sasp").expect("SASP hit");
            assert_eq!(hit.peak_gene, "CXCL8");
            assert!(hit.peak_value > hit.max_gene_ceiling);
        }
        other => panic!("expected Cxcl2-only SASP spike rejection, got {:?}", other),
    }
}

#[test]
fn duplicate_gene_rows_are_aggregated_deterministically_and_warned() {
    let csv = "\
gene,sample_a
PRRX1,10
PRRX1,25
MSX1,12
";
    let sum_mat = parse_matrix(csv, CollisionPolicy::Sum).unwrap();
    assert_eq!(sum_mat.samples[0].genes.get("PRRX1"), Some(&35.0));
    assert_eq!(sum_mat.collisions.len(), 1);
    assert_eq!(sum_mat.collisions[0].gene, "PRRX1");
    assert_eq!(sum_mat.collisions[0].occurrences, 2);

    let max_mat = parse_matrix(csv, CollisionPolicy::Max).unwrap();
    assert_eq!(max_mat.samples[0].genes.get("PRRX1"), Some(&25.0));
}

// --- Phase 1 Exit Criterion 5: Invalid numerics & out-of-range pre-scaled rejection ---

#[test]
fn invalid_numerics_and_out_of_range_prescaled_values_are_rejected() {
    assert!(parse_matrix("gene,s1\nPRRX1,NaN\n", CollisionPolicy::Max).is_err());
    assert!(parse_matrix("gene,s1\nPRRX1,inf\n", CollisionPolicy::Max).is_err());

    let mut out_of_range = BTreeMap::new();
    out_of_range.insert("PRRX1".to_string(), 1.5);
    assert_eq!(
        normalize_sample(&out_of_range, None, InputScale::PreScaled01),
        Err(NormalizationError::OutOfPreScaledRange {
            gene: "PRRX1".to_string(),
            value: 1.5,
        })
    );

    let mut neg = BTreeMap::new();
    neg.insert("PRRX1".to_string(), -2.0);
    assert_eq!(
        normalize_sample(&neg, None, InputScale::Log2Cpm),
        Err(NormalizationError::NegativeValue {
            gene: "PRRX1".to_string(),
            value: -2.0,
        })
    );
}

// --- Phase 1 Exit Criterion 6: Multi-sample benchmark separation ---

#[test]
fn mouse_blastema_benchmark_matrix_separates_all_controls_and_mimics() {
    let text = load_mouse_blastema_fixture();
    let matrix = parse_matrix(&text, CollisionPolicy::Sum).unwrap();
    let scale = InputScale::RawCounts {
        min_background_genes: DEFAULT_MIN_BACKGROUND_GENES,
        explicit_library_size: None,
    };

    let mut verdicts = BTreeMap::new();
    for col in &matrix.samples {
        let mapped = map_to_human(Species::Mouse, &col.genes, CollisionPolicy::Sum);
        let norm = normalize_mapped_sample(&mapped, col.spatial_polarity, scale).unwrap();
        let audit = evaluate_stage_signature(StageGate::Blastema, &norm.profile);
        verdicts.insert(col.name.clone(), audit.verdict);
    }

    assert_eq!(verdicts["d14_blastema_p3"], SignatureVerdict::Pass);
    assert!(matches!(
        verdicts["uninjured_stump"],
        SignatureVerdict::RejectedLowIdentity { .. }
    ));
    assert!(matches!(
        verdicts["fibrotic_scar"],
        SignatureVerdict::RejectedExclusionTriggered(ref hits)
            if hits.iter().any(|h| h.panel == "fibrosis_en1_tgfb_yap_targets")
    ));
    assert!(matches!(
        verdicts["sarcoma_cc_hijack"],
        SignatureVerdict::RejectedCellCycleConfounded { .. }
    ));
    assert!(matches!(
        verdicts["nanog_spike_teratoma"],
        SignatureVerdict::RejectedExclusionTriggered(ref hits)
            if hits.iter().any(|h| h.panel == "pluripotency_teratoma_escape" && h.peak_gene == "NANOG")
    ));
    assert!(matches!(
        verdicts["zero_wnt_partial"],
        SignatureVerdict::RejectedLowBreadth { .. }
    ));
}

#[test]
fn human_wound_and_termination_benchmark_separates_all_controls_and_mimics() {
    let text = load_human_wound_termination_fixture();
    let matrix = parse_matrix(&text, CollisionPolicy::Max).unwrap();

    let mut wound_verdicts = BTreeMap::new();
    let mut term_verdicts = BTreeMap::new();
    for col in &matrix.samples {
        let mapped = map_to_human(Species::Human, &col.genes, CollisionPolicy::Max);
        let norm = normalize_mapped_sample(&mapped, col.spatial_polarity, InputScale::Log2Cpm).unwrap();
        wound_verdicts.insert(
            col.name.clone(),
            evaluate_stage_signature(StageGate::PermissiveWound, &norm.profile).verdict,
        );
        term_verdicts.insert(
            col.name.clone(),
            evaluate_stage_signature(StageGate::Termination, &norm.profile).verdict,
        );
    }

    assert_eq!(wound_verdicts["scarless_permissive_wound"], SignatureVerdict::Pass);
    assert!(matches!(
        wound_verdicts["chronic_ulcer"],
        SignatureVerdict::RejectedExclusionTriggered(_)
    ));
    assert!(matches!(
        wound_verdicts["macrophage_ablated"],
        SignatureVerdict::RejectedLowIdentity { panel: "reparative_macrophage_niche", .. }
            | SignatureVerdict::RejectedLowBreadth { panel: "reparative_macrophage_niche", .. }
    ));

    assert_eq!(term_verdicts["homeostatic_termination"], SignatureVerdict::Pass);
    assert!(matches!(
        term_verdicts["sasp_senescent_stop"],
        SignatureVerdict::RejectedExclusionTriggered(ref hits)
            if hits.iter().any(|h| h.panel == "senescence_sasp")
    ));
}

// --- Phase 1 Exit Criterion 7: End-to-end CLI subcommand tests ---

#[test]
fn cli_simulate_provenance_and_audit_work_end_to_end() {
    let sim = Command::new(BIN).arg("simulate").output().expect("run epimorph simulate");
    assert!(sim.status.success(), "simulate failed: {}", String::from_utf8_lossy(&sim.stderr));
    let sim_out = String::from_utf8_lossy(&sim.stdout);
    assert!(sim_out.contains("dual-axis provenance audit"));
    assert!(sim_out.contains("status: complete"));

    let prov = Command::new(BIN).arg("provenance").output().expect("run epimorph provenance");
    assert!(prov.status.success(), "provenance failed: {}", String::from_utf8_lossy(&prov.stderr));
    let prov_out = String::from_utf8_lossy(&prov.stdout);
    assert!(prov_out.contains("R9 Dual-Axis Provenance"));
    assert!(prov_out.contains("transcription_factor"));
    assert!(prov_out.contains("CXCL8"));

    // Multi-sample audit with negative controls must exit with code 2 and emit valid JSON structure.
    let audit = Command::new(BIN)
        .args([
            "audit",
            "fixtures/synthetic/mouse_blastema_benchmark.tsv",
            "--stage",
            "blastema",
            "--species",
            "mouse",
            "--scale",
            "raw-counts",
            "--baseline",
            "uninjured_stump",
            "--format",
            "json",
        ])
        .output()
        .expect("run epimorph audit");
    assert_eq!(audit.status.code(), Some(2), "expected exit code 2 when negative controls fail");
    let audit_out = String::from_utf8_lossy(&audit.stdout);
    assert!(audit_out.contains("\"sample\": \"d14_blastema_p3\""));
    assert!(audit_out.contains("\"verdict\": \"PASS\""));
    assert!(audit_out.contains("\"verdict\": \"REJECTED_CELL_CYCLE_CONFOUNDED\""));
    assert!(audit_out.contains("\"verdict\": \"REJECTED_LOW_BREADTH\""));
}
