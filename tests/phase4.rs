use std::process::Command;

use epimorph::sweep::{
    generate_lhs_multipliers, run_sweep, EnvelopeVerdict, SweepConfig, SWEEP_PARAMS,
};
use epimorph::{program, run, Tissue, Var};

const BIN: &str = env!("CARGO_BIN_EXE_epimorph");

// --- Phase 4 Exit Criterion 1: Determinism & LHS stratification ---

#[test]
fn lhs_sweep_is_deterministic_and_covers_all_strata() {
    let lhs = generate_lhs_multipliers(50, SWEEP_PARAMS.len(), 0.30, 123);
    assert_eq!(lhs.len(), 50);
    // Every parameter column must visit each of the 50 strata [0.70, 1.30] exactly once.
    let lo = 0.70_f64;
    let span = 0.60_f64;
    for col in 0..SWEEP_PARAMS.len() {
        let mut seen = vec![false; 50];
        for row in &lhs {
            let idx = (((row[col] - lo) / span) * 50.0).floor() as usize;
            assert!(idx < 50);
            seen[idx] = true;
        }
        assert!(seen.iter().all(|&x| x), "LHS column {} missed a stratum", col);
    }

    let cfg = SweepConfig { samples: 60, uncertainty: 0.25, seed: 77, ..SweepConfig::default() };
    let r1 = run_sweep(&program::reference(), Tissue::stump(), cfg);
    let r2 = run_sweep(&program::reference(), Tissue::stump(), cfg);
    assert_eq!(r1, r2, "sweep with identical seed must be bit-identical");
}

// --- Phase 4 Exit Criterion 2: Baseline robustness under +/-25% biological uncertainty ---

#[test]
fn reference_program_is_robust_under_moderate_uncertainty() {
    let cfg = SweepConfig {
        samples: 150,
        uncertainty: 0.25,
        seed: 42,
        min_pass_rate: 0.80,
        max_abort_rate: 0.02,
    };
    let rep = run_sweep(&program::reference(), Tissue::stump(), cfg);
    assert!(
        matches!(rep.verdict, EnvelopeVerdict::Robust { .. }),
        "expected reference program to be Robust at +/-25% uncertainty, got {:?}",
        rep.verdict
    );
    assert_eq!(rep.outcomes.aborted, 0, "expected 0 safety aborts at +/-25%");
}

// --- Phase 4 Exit Criterion 3: Anti-fragility Goodhart gate (catches point-tuned overfitting!) ---

#[test]
fn point_tuned_fragile_program_passes_single_run_but_fails_envelope_sweep() {
    // Construct a razor-thin program: passes nominal single run, but sets Stage 2 Proliferation
    // right at 0.86 (just below the 0.90 abort ceiling) and tightens Stage 1 grace to 1 day.
    let mut fragile = program::reference();
    for e in &mut fragile.stages[1].effects {
        if e.var == Var::Proliferation {
            e.toward = 0.86;
            e.rate_per_day = 0.40;
        }
    }
    // Single nominal run STILL succeeds!
    assert_eq!(
        run(&fragile, Tissue::stump()).result,
        Ok(()),
        "nominal fragile program must pass single run to prove why sweep is needed"
    );

    // Yet under +/-25% uncertainty, Proliferation frequently crosses the 0.90 ceiling -> FragileEnvelope!
    let rep = run_sweep(
        &fragile,
        Tissue::stump(),
        SweepConfig {
            samples: 120,
            uncertainty: 0.25,
            seed: 42,
            min_pass_rate: 0.80,
            max_abort_rate: 0.02,
        },
    );
    match rep.verdict {
        EnvelopeVerdict::FragileEnvelope { abort_rate, .. } => {
            assert!(abort_rate > 0.05, "expected significant abort rate, got {}", abort_rate);
        }
        other => panic!("expected FragileEnvelope rejection for point-tuned program, got {:?}", other),
    }
}

// --- Phase 4 Exit Criterion 4: Global sensitivity attribution accuracy ---

#[test]
fn sensitivity_ranking_identifies_replication_stress_and_proliferation_as_top_instability_drivers() {
    let rep = run_sweep(
        &program::reference(),
        Tissue::stump(),
        SweepConfig {
            samples: 200,
            uncertainty: 0.35,
            seed: 99,
            min_pass_rate: 0.50,
            max_abort_rate: 0.10,
        },
    );
    let top4: Vec<&str> = rep.sensitivities.iter().take(4).map(|s| s.parameter).collect();
    assert!(
        top4.contains(&"coupling_replication_stress") && top4.contains(&"s2_proliferation_target"),
        "expected replication_stress and proliferation_target in top 4 instability drivers, got {:?}",
        top4
    );
    let rep_stress = rep
        .sensitivities
        .iter()
        .find(|s| s.parameter == "coupling_replication_stress")
        .unwrap();
    assert!(
        rep_stress.corr_genomic_instability > 0.15,
        "higher replication stress must positively correlate with genomic instability: {}",
        rep_stress.corr_genomic_instability
    );
}

// --- Phase 4 Exit Criterion 5: End-to-end CLI sweep test ---

#[test]
fn cli_sweep_runs_cleanly_in_json_and_table_modes() {
    let out = Command::new(BIN)
        .args([
            "sweep",
            "--samples",
            "80",
            "--uncertainty",
            "0.25",
            "--seed",
            "42",
            "--format",
            "json",
        ])
        .output()
        .expect("run epimorph sweep");
    assert!(
        out.status.success(),
        "epimorph sweep failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(stdout.contains("\"robust\": true"));
    assert!(stdout.contains("\"top_sensitivities\":"));
}
