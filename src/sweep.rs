//! Deterministic Latin-Hypercube safety-envelope sweep & global sensitivity engine (`R8`, `R9`).
//!
//! Defends against point-tuned simulator overfitting: a program that passes a single nominal run
//! must also survive biological uncertainty across `[hypothesis]` kinetic rates and coupling
//! strengths without incurring unacceptable failure or catastrophic safety-abort rates.

use std::collections::BTreeMap;

use crate::spatial::spearman;
use crate::{run, Coupling, Failure, Program, Tissue, Var};

/// Deterministic SplitMix64 PRNG (zero external dependencies, bit-identical across runs).
#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    /// Uniform float in `[0.0, 1.0)`.
    fn next_f64(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) / ((1u64 << 53) as f64)
    }

    fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next_u64() as usize) % (i + 1);
            slice.swap(i, j);
        }
    }
}

/// The 15 uncertain `[hypothesis]` kinetic, coupling, and stump-variability axes swept in `run_sweep`.
pub const SWEEP_PARAMS: &[&str] = &[
    "s1_fibrosis_clearance",
    "s1_wound_epidermis_rate",
    "s1_reparative_immune_rate",
    "s2_blastema_rate",
    "s2_proliferation_target",
    "s2_lineage_fidelity_target",
    "s3_polarity_rate",
    "s4_outgrowth_size_rate",
    "s4_vascular_rate",
    "s5_hormonal_rate",
    "s6_termination_rate",
    "coupling_replication_stress",
    "coupling_fibrosis_repression",
    "coupling_hypoxia_decay",
    "stump_innervation",
];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SweepConfig {
    pub samples: usize,
    /// Relative perturbation radius around nominal (`0.35` => multipliers in `[0.65, 1.35]`).
    pub uncertainty: f64,
    pub seed: u64,
    /// Minimum fraction of LHS runs that must complete cleanly for `EnvelopeVerdict::Robust`.
    pub min_pass_rate: f64,
    /// Maximum fraction of catastrophic safety `Aborted` runs allowed.
    pub max_abort_rate: f64,
}

impl Default for SweepConfig {
    fn default() -> Self {
        Self {
            samples: 200,
            uncertainty: 0.25,
            seed: 42,
            min_pass_rate: 0.80,
            max_abort_rate: 0.02,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OutcomeCounts {
    pub complete: usize,
    pub blocked: usize,
    pub goodharted: usize,
    pub stalled: usize,
    pub aborted: usize,
    pub incomplete: usize,
}

impl OutcomeCounts {
    pub fn total(&self) -> usize {
        self.complete + self.blocked + self.goodharted + self.stalled + self.aborted + self.incomplete
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ParameterSensitivity {
    pub parameter: &'static str,
    /// Spearman correlation with binary failure (positive = higher multiplier increases failure risk).
    pub corr_failure: f64,
    /// Spearman correlation with final/peak genomic instability.
    pub corr_genomic_instability: f64,
    /// Spearman correlation with total simulated days (across completed runs).
    pub corr_total_days: f64,
}

impl ParameterSensitivity {
    pub fn max_abs_risk_corr(&self) -> f64 {
        self.corr_failure.abs().max(self.corr_genomic_instability.abs())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum EnvelopeVerdict {
    Robust {
        pass_rate: f64,
        abort_rate: f64,
    },
    FragileEnvelope {
        pass_rate: f64,
        min_pass_rate: f64,
        abort_rate: f64,
        max_abort_rate: f64,
        dominant_failure: String,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct SweepReport {
    pub config: SweepConfig,
    pub outcomes: OutcomeCounts,
    pub pass_rate: f64,
    pub abort_rate: f64,
    /// Quantiles `(p10, p50, p90)` of total simulated days across completed runs.
    pub completed_days_quantiles: Option<(u32, u32, u32)>,
    /// Quantiles `(p10, p50, p90)` of final genomic instability across all runs.
    pub genomic_instability_quantiles: (f64, f64, f64),
    /// Breakdown of failure signatures (`"Goodharted:stage:mimic"`, `"Aborted:stage:..."`, etc.).
    pub failure_breakdown: BTreeMap<String, usize>,
    /// Parameters ranked descending by `max(|corr_failure|, |corr_genomic_instability|)`.
    pub sensitivities: Vec<ParameterSensitivity>,
    pub verdict: EnvelopeVerdict,
}

/// Generates an `n_samples x n_params` stratified Latin-Hypercube multiplier matrix in
/// `[max(0.05, 1.0 - uncertainty), 1.0 + uncertainty]`.
pub fn generate_lhs_multipliers(
    n_samples: usize,
    n_params: usize,
    uncertainty: f64,
    seed: u64,
) -> Vec<Vec<f64>> {
    let mut rng = SplitMix64::new(seed);
    let lo = (1.0 - uncertainty).max(0.05);
    let hi = 1.0 + uncertainty;
    let span = hi - lo;

    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(n_params);
    for _ in 0..n_params {
        let mut strata: Vec<f64> = (0..n_samples)
            .map(|i| {
                let u = ((i as f64) + rng.next_f64()) / (n_samples as f64);
                lo + u * span
            })
            .collect();
        rng.shuffle(&mut strata);
        cols.push(strata);
    }

    (0..n_samples)
        .map(|row| (0..n_params).map(|col| cols[col][row]).collect())
        .collect()
}

fn scale_stage_effect_rate(p: &mut Program, stage_name: &str, var: Var, mult: f64) {
    if let Some(st) = p.stages.iter_mut().find(|s| s.name == stage_name) {
        for e in &mut st.effects {
            if e.var == var {
                e.rate_per_day = (e.rate_per_day * mult).clamp(0.005, 0.95);
            }
        }
    }
}

fn scale_stage_effect_toward(p: &mut Program, stage_name: &str, var: Var, mult: f64) {
    if let Some(st) = p.stages.iter_mut().find(|s| s.name == stage_name) {
        for e in &mut st.effects {
            if e.var == var {
                e.toward = (e.toward * mult).clamp(0.0, 1.0);
            }
        }
    }
}

fn apply_multipliers(base: &Program, m: &[f64]) -> Program {
    let mut p = base.clone();
    scale_stage_effect_rate(&mut p, "permissive wound", Var::Fibrosis, m[0]);
    scale_stage_effect_rate(&mut p, "permissive wound", Var::WoundEpidermis, m[1]);
    scale_stage_effect_rate(&mut p, "permissive wound", Var::ProRegenerativeImmune, m[2]);
    scale_stage_effect_rate(&mut p, "blastema", Var::Blastema, m[3]);
    scale_stage_effect_toward(&mut p, "blastema", Var::Proliferation, m[4]);
    scale_stage_effect_toward(&mut p, "blastema", Var::LineageFidelity, m[5]);
    scale_stage_effect_rate(&mut p, "patterning", Var::PositionalPolarity, m[6]);
    scale_stage_effect_rate(&mut p, "outgrowth", Var::Size, m[7]);
    scale_stage_effect_rate(&mut p, "outgrowth", Var::VascularPerfusion, m[8]);
    scale_stage_effect_rate(&mut p, "maturation", Var::HormonalMaturation, m[9]);
    scale_stage_effect_rate(&mut p, "termination", Var::Proliferation, m[10]);
    scale_stage_effect_rate(&mut p, "termination", Var::Blastema, m[10]);

    for c in &mut p.couplings {
        match c {
            Coupling::ReplicationStress { base_rate, fidelity_penalty, pluripotency_penalty, .. } => {
                *base_rate *= m[11];
                *fidelity_penalty *= m[11];
                *pluripotency_penalty *= m[11];
            }
            Coupling::HillRepression { source: Var::Fibrosis, strength, .. } => {
                *strength *= m[12];
            }
            Coupling::SupplyDeficitDecay { strength, .. } => {
                *strength *= m[13];
            }
            _ => {}
        }
    }

    p
}

fn quantile_f64(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx = ((sorted.len() - 1) as f64 * q).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

fn quantile_u32(sorted: &[u32], q: f64) -> u32 {
    if sorted.is_empty() {
        return 0;
    }
    let idx = ((sorted.len() - 1) as f64 * q).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

/// Runs a deterministic Latin-Hypercube safety-envelope & sensitivity sweep over `base_program`.
pub fn run_sweep(base_program: &Program, start: Tissue, config: SweepConfig) -> SweepReport {
    let n = config.samples.max(4);
    let n_params = SWEEP_PARAMS.len();
    let lhs = generate_lhs_multipliers(n, n_params, config.uncertainty, config.seed);

    let mut outcomes = OutcomeCounts::default();
    let mut failure_breakdown: BTreeMap<String, usize> = BTreeMap::new();
    let mut failed_flags: Vec<f64> = Vec::with_capacity(n);
    let mut g_inst_vals: Vec<f64> = Vec::with_capacity(n);
    let mut completed_days: Vec<u32> = Vec::new();
    let mut completed_param_rows: Vec<usize> = Vec::new();

    for (row_idx, mults) in lhs.iter().enumerate() {
        let perturbed = apply_multipliers(base_program, mults);
        let mut perturbed_start = start;
        perturbed_start.set(Var::Innervation, start.get(Var::Innervation) * mults[14]);
        let r = run(&perturbed, perturbed_start);
        g_inst_vals.push(r.end.get(Var::GenomicInstability));

        match r.result {
            Ok(()) => {
                outcomes.complete += 1;
                failed_flags.push(0.0);
                completed_days.push(r.total_days);
                completed_param_rows.push(row_idx);
            }
            Err(f) => {
                failed_flags.push(1.0);
                let key = match &f {
                    Failure::Blocked { stage, .. } => {
                        outcomes.blocked += 1;
                        format!("Blocked:{}", stage)
                    }
                    Failure::Goodharted { stage, mimic, .. } => {
                        outcomes.goodharted += 1;
                        format!("Goodharted:{}:{}", stage, mimic)
                    }
                    Failure::Stalled { stage } => {
                        outcomes.stalled += 1;
                        format!("Stalled:{}", stage)
                    }
                    Failure::Aborted { stage, violated } => {
                        outcomes.aborted += 1;
                        format!("Aborted:{}:{:?}", stage, violated)
                    }
                    Failure::Incomplete { unmet } => {
                        outcomes.incomplete += 1;
                        format!("Incomplete:{:?}", unmet)
                    }
                };
                *failure_breakdown.entry(key).or_insert(0) += 1;
            }
        }
    }

    let pass_rate = (outcomes.complete as f64) / (n as f64);
    let abort_rate = (outcomes.aborted as f64) / (n as f64);

    let mut g_sorted = g_inst_vals.clone();
    g_sorted.sort_by(|a, b| a.total_cmp(b));
    let genomic_instability_quantiles = (
        quantile_f64(&g_sorted, 0.10),
        quantile_f64(&g_sorted, 0.50),
        quantile_f64(&g_sorted, 0.90),
    );

    let completed_days_quantiles = if completed_days.is_empty() {
        None
    } else {
        let mut d_sorted = completed_days.clone();
        d_sorted.sort_unstable();
        Some((
            quantile_u32(&d_sorted, 0.10),
            quantile_u32(&d_sorted, 0.50),
            quantile_u32(&d_sorted, 0.90),
        ))
    };

    let completed_days_f64: Vec<f64> = completed_days.iter().map(|&d| d as f64).collect();
    let mut sensitivities = Vec::with_capacity(n_params);
    for (p_idx, &name) in SWEEP_PARAMS.iter().enumerate() {
        let p_col: Vec<f64> = lhs.iter().map(|row| row[p_idx]).collect();
        let corr_failure = spearman(&p_col, &failed_flags).unwrap_or(0.0);
        let corr_genomic_instability = spearman(&p_col, &g_inst_vals).unwrap_or(0.0);
        let corr_total_days = if completed_param_rows.len() >= 4 {
            let c_col: Vec<f64> = completed_param_rows.iter().map(|&r| lhs[r][p_idx]).collect();
            spearman(&c_col, &completed_days_f64).unwrap_or(0.0)
        } else {
            0.0
        };
        sensitivities.push(ParameterSensitivity {
            parameter: name,
            corr_failure,
            corr_genomic_instability,
            corr_total_days,
        });
    }
    sensitivities.sort_by(|a, b| b.max_abs_risk_corr().total_cmp(&a.max_abs_risk_corr()));

    let verdict = if pass_rate >= config.min_pass_rate && abort_rate <= config.max_abort_rate {
        EnvelopeVerdict::Robust { pass_rate, abort_rate }
    } else {
        let dominant_failure = failure_breakdown
            .iter()
            .max_by_key(|(_, &c)| c)
            .map(|(k, _)| k.clone())
            .unwrap_or_else(|| "none".to_string());
        EnvelopeVerdict::FragileEnvelope {
            pass_rate,
            min_pass_rate: config.min_pass_rate,
            abort_rate,
            max_abort_rate: config.max_abort_rate,
            dominant_failure,
        }
    };

    SweepReport {
        config,
        outcomes,
        pass_rate,
        abort_rate,
        completed_days_quantiles,
        genomic_instability_quantiles,
        failure_breakdown,
        sensitivities,
        verdict,
    }
}
