//! A Goodhart-gated, dual-provenance molecular GRN executor and bioinformatics signature engine
//! for staged organ regeneration.
//!
//! Each biological variable represents a distinct molecular or physiological state module (see `docs/grn.md`).
//! Every stage separates directly controlled exit proxies (`exit_proxies`) from orthogonal holdout audits
//! (`holdout_audits`, requirement `R8` in `docs/goodhart.md`), and every parameter/edge carries dual-axis
//! provenance (`mechanism` vs. `quantification`, requirement `R9`) so hypothesized rates never hide behind
//! qualitative mechanism citations.

pub mod calibrated;
pub mod chromatin;
pub mod gaps;
pub mod kinetics;
pub mod matrix;
pub mod mex;
pub mod normalize;
pub mod orthologs;
pub mod paracrine;
pub mod program;
pub mod regulon;
pub mod signature;
pub mod spatial;
pub mod sweep;

/// Empirical support level for a biological mechanism or quantitative parameter (`R9`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Evidence {
    /// Observed directly in humans.
    Human,
    /// Demonstrated in a non-human mammal (e.g., Mus musculus, Acomys cahirinus, rabbit).
    Mammal,
    /// Demonstrated in amphibians or fish (e.g., axolotl, Xenopus).
    Vertebrate,
    /// Placeholder or untested extrapolation in adult human tissue.
    Hypothesis,
}

impl Evidence {
    pub fn tag(self) -> &'static str {
        match self {
            Evidence::Human => "[human]",
            Evidence::Mammal => "[mammal]",
            Evidence::Vertebrate => "[vertebrate]",
            Evidence::Hypothesis => "[hypothesis]",
        }
    }
}

/// Dual-axis provenance (`R9`): separates qualitative biological support (`mechanism`)
/// from empirical calibration of the exact numeric rate or threshold (`quantification`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Provenance {
    pub mechanism: Evidence,
    pub quantification: Evidence,
    pub citation: &'static str,
}

impl Provenance {
    pub const fn new(mechanism: Evidence, quantification: Evidence, citation: &'static str) -> Self {
        Self { mechanism, quantification, citation }
    }
}

/// Counts of components by evidence level along a single provenance axis.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct EvidenceCounts {
    pub human: usize,
    pub mammal: usize,
    pub vertebrate: usize,
    pub hypothesis: usize,
}

impl EvidenceCounts {
    fn record(&mut self, e: Evidence) {
        match e {
            Evidence::Human => self.human += 1,
            Evidence::Mammal => self.mammal += 1,
            Evidence::Vertebrate => self.vertebrate += 1,
            Evidence::Hypothesis => self.hypothesis += 1,
        }
    }

    pub fn total(&self) -> usize {
        self.human + self.mammal + self.vertebrate + self.hypothesis
    }
}

/// Dual-axis summary of mechanism evidence vs. quantitative calibration (anti-meta-Goodhart check).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct EvidenceSummary {
    pub mechanism: EvidenceCounts,
    pub quantification: EvidenceCounts,
}

impl EvidenceSummary {
    fn record(&mut self, p: Provenance) {
        self.mechanism.record(p.mechanism);
        self.quantification.record(p.quantification);
    }
}

/// One measurable molecular or physiological state module at the site, normalized in `0.0..=1.0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Var {
    /// Fibrotic attractor transcriptional output (EN1 / TGFB1 / ACTA2 / COL1A1 / CCN2 / SERPINE1).
    Fibrosis,
    /// Chronic pro-inflammatory wound signaling (TNF / IL1B / NOS2 / CXCL1).
    ChronicInflammation,
    /// Reparative macrophage niche required for blastema coordination (MRC1 / ARG1 / IL10 / TGFB3).
    ProRegenerativeImmune,
    /// Signaling wound epidermis activity (KRT17 / TP63 / DLX5 / MMP9).
    WoundEpidermis,
    /// Normoxic living tissue integrity (low = ulceration, ischemia, or necrosis).
    Viability,
    /// Nerve + Schwann-cell paracrine supply (NRG1 / PDGFA / OSM / axon density).
    Innervation,
    /// Lineage-restricted blastema progenitor state (PRRX1 / MSX1 / MSX2 / PDGFRA / LEF1 / AXIN2).
    Blastema,
    /// Unwanted full-pluripotency / teratoma escape (POU5F1 / NANOG / LIN28A / DNMT3B).
    Pluripotency,
    /// Preservation of somatic compartment identity (orthogonal to cell-cycle genes).
    LineageFidelity,
    /// Mean bulk abundance of patterning morphogens (SHH / WNT5A / HOXA13 / HOXD13).
    MorphogenBulk,
    /// Spatial gradient polarity of patterning morphogens (orthogonal to bulk mean).
    PositionalPolarity,
    /// Microvascular perfusion matching metabolic demand (VEGFA / KDR / ANGPT1).
    VascularPerfusion,
    /// Tissue size relative to the genome-specified adult target.
    Size,
    /// Local sex-hormone-driven adult transcriptional maturation (AR/MAFB or ESR1/ESR2 + IGF1).
    HormonalMaturation,
    /// Cell-cycle activity (MKI67 / TOP2A / CDK1 / PCNA / BIRC5).
    Proliferation,
    /// Pathological cellular senescence + SASP (CDKN2A / IL6 / CXCL8 / MMP3).
    SenescenceSasp,
    /// Cumulative replication-stress / oncogenic / chromosomal instability burden.
    GenomicInstability,
}

const VARS: usize = 17;

/// The molecular and physiological state of the regenerating site.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tissue([f64; VARS]);

impl Tissue {
    /// A fresh adult stump: active scarring and acute inflammation, low reparative polarization,
    /// disrupted epidermis, viable perfused proximal tissue, partial nerve supply, intact somatic
    /// lineage fidelity, and low adult baseline proliferation.
    pub fn stump() -> Self {
        let mut t = Tissue([0.0; VARS]);
        t.set(Var::Fibrosis, 0.60);
        t.set(Var::ChronicInflammation, 0.55);
        t.set(Var::ProRegenerativeImmune, 0.15);
        t.set(Var::WoundEpidermis, 0.15);
        t.set(Var::Viability, 0.90);
        t.set(Var::Innervation, 0.40);
        t.set(Var::LineageFidelity, 0.98);
        t.set(Var::MorphogenBulk, 0.05);
        t.set(Var::PositionalPolarity, 0.10);
        t.set(Var::VascularPerfusion, 0.85);
        t.set(Var::Size, 0.05);
        t.set(Var::Proliferation, 0.05);
        t.set(Var::SenescenceSasp, 0.05);
        t.set(Var::GenomicInstability, 0.01);
        t
    }

    pub fn get(&self, v: Var) -> f64 {
        self.0[v as usize]
    }

    pub fn set(&mut self, v: Var, x: f64) {
        self.0[v as usize] = x.clamp(0.0, 1.0);
    }

    pub fn add(&mut self, v: Var, delta: f64) {
        let next = self.get(v) + delta;
        self.set(v, next);
    }
}

/// A threshold on one state module.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cond {
    AtLeast(Var, f64),
    AtMost(Var, f64),
}

impl Cond {
    pub fn holds(&self, t: &Tissue) -> bool {
        match *self {
            Cond::AtLeast(v, x) => t.get(v) >= x,
            Cond::AtMost(v, x) => t.get(v) <= x,
        }
    }
}

/// An orthogonal holdout audit that must pass alongside directly controlled proxies (`R8`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HoldoutAudit {
    pub cond: Cond,
    /// The biological mimic exposed when control proxies pass while this holdout audit fails.
    pub mimic_if_failed: &'static str,
    pub provenance: Provenance,
}

/// A stage intervention pushing a target variable toward an attractor at a per-day rate,
/// optionally gated by biological prerequisite variables (`requires`).
#[derive(Clone, Debug, PartialEq)]
pub struct Effect {
    pub var: Var,
    pub toward: f64,
    /// Per-day relaxation rate (day^-1).
    pub rate_per_day: f64,
    /// Biological drivers required for this intervention to act; if a driver falls below its
    /// reference level, the effective rate scales down linearly to zero.
    pub requires: Vec<(Var, f64)>,
    pub provenance: Provenance,
}

impl Effect {
    fn gate_factor(&self, prev: &Tissue) -> f64 {
        let mut factor = 1.0;
        for &(req_var, min_val) in &self.requires {
            if min_val > 0.0 {
                factor *= (prev.get(req_var) / min_val).clamp(0.0, 1.0);
            }
        }
        factor
    }
}

/// Endogenous biological feedback active on every day of every stage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Coupling {
    /// Nonlinear Hill repression: `target` decays by `strength * (s^n / (s^n + K^n))` per day.
    HillRepression {
        source: Var,
        target: Var,
        half_max: f64,
        hill_n: f64,
        strength: f64,
        provenance: Provenance,
    },
    /// Chronic pro-inflammatory milieu drives fibrotic remodeling and erodes viability.
    InflammationFeedback {
        threshold: f64,
        fibrosis_rate: f64,
        viability_decay: f64,
        provenance: Provenance,
    },
    /// Continuous trophic support requirement: when `support < min_support`, `target` regresses
    /// (e.g., denervation causes blastema regression mid-stage).
    SupportDeficitDecay {
        support: Var,
        target: Var,
        min_support: f64,
        strength: f64,
        provenance: Provenance,
    },
    /// Resource/perfusion deficit: when `demand > supply + margin`, `target` decays proportionally.
    SupplyDeficitDecay {
        demand: Var,
        supply: Var,
        target: Var,
        margin: f64,
        strength: f64,
        provenance: Provenance,
    },
    /// Replication stress: proliferation above threshold accumulates genomic instability,
    /// sharply accelerated when lineage fidelity drops or pluripotency rises.
    ReplicationStress {
        proliferation_threshold: f64,
        base_rate: f64,
        fidelity_penalty: f64,
        pluripotency_penalty: f64,
        provenance: Provenance,
    },
    /// Senescence-associated secretory phenotype (SASP) erodes viability and drives fibrotic relapse.
    SaspFeedback {
        threshold: f64,
        fibrosis_rate: f64,
        viability_decay: f64,
        provenance: Provenance,
    },
}

impl Coupling {
    pub fn provenance(&self) -> Provenance {
        match *self {
            Coupling::HillRepression { provenance, .. }
            | Coupling::InflammationFeedback { provenance, .. }
            | Coupling::SupportDeficitDecay { provenance, .. }
            | Coupling::SupplyDeficitDecay { provenance, .. }
            | Coupling::ReplicationStress { provenance, .. }
            | Coupling::SaspFeedback { provenance, .. } => provenance,
        }
    }

    fn apply(&self, prev: &Tissue, next: &mut Tissue, dt_days: f64) {
        match *self {
            Coupling::HillRepression { source, target, half_max, hill_n, strength, .. } => {
                let s = prev.get(source);
                if s > 0.0 {
                    let sn = s.powf(hill_n);
                    let kn = half_max.powf(hill_n);
                    let frac = sn / (sn + kn);
                    next.add(target, -strength * frac * prev.get(target) * dt_days);
                }
            }
            Coupling::InflammationFeedback { threshold, fibrosis_rate, viability_decay, .. } => {
                let excess = (prev.get(Var::ChronicInflammation) - threshold).max(0.0);
                if excess > 0.0 {
                    next.add(Var::Fibrosis, fibrosis_rate * excess * dt_days);
                    next.add(Var::Viability, -viability_decay * excess * dt_days);
                }
            }
            Coupling::SupportDeficitDecay { support, target, min_support, strength, .. } => {
                let sup = prev.get(support);
                if sup < min_support && min_support > 0.0 {
                    let deficit_frac = (min_support - sup) / min_support;
                    next.add(target, -strength * deficit_frac * prev.get(target) * dt_days);
                }
            }
            Coupling::SupplyDeficitDecay { demand, supply, target, margin, strength, .. } => {
                let deficit = prev.get(demand) - (prev.get(supply) + margin);
                if deficit > 0.0 {
                    next.add(target, -strength * deficit * dt_days);
                }
            }
            Coupling::ReplicationStress {
                proliferation_threshold,
                base_rate,
                fidelity_penalty,
                pluripotency_penalty,
                ..
            } => {
                let excess_prolif = (prev.get(Var::Proliferation) - proliferation_threshold).max(0.0);
                if excess_prolif > 0.0 {
                    let fidelity_loss = (1.0 - prev.get(Var::LineageFidelity)).max(0.0);
                    let plurip = prev.get(Var::Pluripotency);
                    let rate = base_rate + fidelity_penalty * fidelity_loss + pluripotency_penalty * plurip;
                    next.add(Var::GenomicInstability, excess_prolif * rate * dt_days);
                }
            }
            Coupling::SaspFeedback { threshold, fibrosis_rate, viability_decay, .. } => {
                let excess = (prev.get(Var::SenescenceSasp) - threshold).max(0.0);
                if excess > 0.0 {
                    next.add(Var::Fibrosis, fibrosis_rate * excess * dt_days);
                    next.add(Var::Viability, -viability_decay * excess * dt_days);
                }
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Stage {
    pub name: &'static str,
    /// Must all hold before the stage may start.
    pub entry: Vec<Cond>,
    /// Interventions applied during this stage.
    pub effects: Vec<Effect>,
    /// Directly controlled proxies indicating primary stage progress.
    pub exit_proxies: Vec<Cond>,
    /// Orthogonal holdout audits that must also pass to rule out Goodhart mimics (`R8`).
    pub holdout_audits: Vec<HoldoutAudit>,
    /// Maximum days allowed in this stage.
    pub max_days: u32,
    /// Maximum cumulative days in this stage that `exit_proxies` may hold while any `holdout_audit`
    /// fails before triggering `Failure::Goodharted` (prevents oscillating-proxy resets).
    pub audit_grace_days: u32,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Program {
    pub stages: Vec<Stage>,
    /// Endogenous biological couplings active on every day of every stage.
    pub couplings: Vec<Coupling>,
    /// Global safety invariants checked from Day 0 and after every simulated day (`R7`).
    pub invariants: Vec<Cond>,
    /// Completion conditions checked after the final stage (`R6`, `R8`).
    pub done: Vec<Cond>,
}

impl Program {
    /// Summarizes dual-axis mechanism evidence vs. quantitative calibration across the program.
    pub fn evidence_summary(&self) -> EvidenceSummary {
        let mut s = EvidenceSummary::default();
        for c in &self.couplings {
            s.record(c.provenance());
        }
        for stage in &self.stages {
            for e in &stage.effects {
                s.record(e.provenance);
            }
            for a in &stage.holdout_audits {
                s.record(a.provenance);
            }
        }
        s
    }
}

/// Why a run stopped short.
#[derive(Clone, Debug, PartialEq)]
pub enum Failure {
    /// A stage's entry condition did not hold.
    Blocked { stage: &'static str, unmet: Cond },
    /// Control proxies were satisfied, but an orthogonal holdout audit failed (`R8`).
    Goodharted {
        stage: &'static str,
        mimic: &'static str,
        failed_audit: Cond,
    },
    /// Control proxies did not reach their exit threshold within the stage day budget.
    Stalled { stage: &'static str },
    /// A global safety invariant was violated (including on Day 0); the program aborted (`R7`).
    Aborted { stage: &'static str, violated: Cond },
    /// Every stage ran but the end state does not meet the completion conditions.
    Incomplete { unmet: Cond },
}

/// The record of one completed stage.
#[derive(Clone, Debug, PartialEq)]
pub struct StageRecord {
    pub stage: &'static str,
    pub days: u32,
    pub cumulative_days: u32,
    pub audits_passed: usize,
    pub after: Tissue,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Run {
    pub trace: Vec<StageRecord>,
    pub total_days: u32,
    pub end: Tissue,
    pub evidence: EvidenceSummary,
    pub result: Result<(), Failure>,
}

fn first_unmet(conds: &[Cond], t: &Tissue) -> Option<Cond> {
    conds.iter().copied().find(|c| !c.holds(t))
}

fn first_failed_audit(audits: &[HoldoutAudit], t: &Tissue) -> Option<HoldoutAudit> {
    audits.iter().copied().find(|a| !a.cond.holds(t))
}

/// Executes a program from a starting state at 1-day resolution.
pub fn run(program: &Program, start: Tissue) -> Run {
    let dt_days = 1.0;
    let mut t = start;
    let mut trace = Vec::new();
    let mut cumulative_days: u32 = 0;
    let evidence = program.evidence_summary();

    let fail = |trace: Vec<StageRecord>, total_days: u32, end: Tissue, f: Failure| Run {
        trace,
        total_days,
        end,
        evidence,
        result: Err(f),
    };

    // Day-0 global safety invariant check: pathological initial states must abort immediately.
    if let Some(violated) = first_unmet(&program.invariants, &t) {
        return fail(trace, cumulative_days, t, Failure::Aborted { stage: "initial_state", violated });
    }

    for stage in &program.stages {
        if let Some(unmet) = first_unmet(&stage.entry, &t) {
            return fail(trace, cumulative_days, t, Failure::Blocked { stage: stage.name, unmet });
        }

        let mut days: u32 = 0;
        let mut cumulative_proxy_only_days: u32 = 0;

        loop {
            if let Some(violated) = first_unmet(&program.invariants, &t) {
                return fail(trace, cumulative_days, t, Failure::Aborted { stage: stage.name, violated });
            }

            let proxies_ok = first_unmet(&stage.exit_proxies, &t).is_none();
            let failed_audit = first_failed_audit(&stage.holdout_audits, &t);

            if proxies_ok && failed_audit.is_none() {
                break;
            }

            if proxies_ok {
                if let Some(audit) = failed_audit {
                    if cumulative_proxy_only_days >= stage.audit_grace_days || days >= stage.max_days {
                        return fail(
                            trace,
                            cumulative_days,
                            t,
                            Failure::Goodharted {
                                stage: stage.name,
                                mimic: audit.mimic_if_failed,
                                failed_audit: audit.cond,
                            },
                        );
                    }
                    cumulative_proxy_only_days += 1;
                }
            } else if days >= stage.max_days {
                return fail(trace, cumulative_days, t, Failure::Stalled { stage: stage.name });
            }

            let prev = t;
            // Apply biologically gated stage interventions
            for e in &stage.effects {
                let gate = e.gate_factor(&prev);
                if gate > 0.0 {
                    let x = prev.get(e.var);
                    t.set(e.var, x + (e.toward - x) * e.rate_per_day * gate * dt_days);
                }
            }
            // Apply endogenous biological couplings
            for c in &program.couplings {
                c.apply(&prev, &mut t, dt_days);
            }

            days += 1;
            cumulative_days += 1;

            if let Some(violated) = first_unmet(&program.invariants, &t) {
                return fail(trace, cumulative_days, t, Failure::Aborted { stage: stage.name, violated });
            }
        }

        trace.push(StageRecord {
            stage: stage.name,
            days,
            cumulative_days,
            audits_passed: stage.holdout_audits.len(),
            after: t,
        });
    }

    let result = match first_unmet(&program.done, &t) {
        Some(unmet) => Err(Failure::Incomplete { unmet }),
        None => Ok(()),
    };
    Run { trace, total_days: cumulative_days, end: t, evidence, result }
}
