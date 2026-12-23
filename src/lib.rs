//! A gated, staged executor for a regeneration program.
//!
//! The tissue state is a handful of dimensionless fractions. A program is an ordered list of stages; each stage
//! has entry conditions, effects that move the state, and exit conditions. Invariants are checked on every step.
//! The executor verifies the logic of a program (ordering, gates, safety), not biology: every rate is a
//! placeholder.

pub mod program;

/// One measurable property of the tissue at the site, each in 0..=1.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Var {
    /// Scar tissue fraction at the wound.
    Fibrosis,
    /// Fraction of cells in the progenitor (blastema) state.
    Progenitors,
    /// Agreement between the bud's positional identity and the target structure.
    Pattern,
    /// Nerve supply relative to the intact adult organ.
    Innervation,
    /// Size relative to the genome-specified adult form.
    Size,
    /// Proliferation rate relative to the safety ceiling's scale.
    Proliferation,
}

const VARS: usize = 6;

/// The state of the site.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tissue([f64; VARS]);

impl Tissue {
    /// A fresh amputation stump: scarring under way, nothing regrown, partial nerve supply.
    pub fn stump() -> Self {
        let mut t = Tissue([0.0; VARS]);
        t.set(Var::Fibrosis, 0.6);
        t.set(Var::Innervation, 0.4);
        t.set(Var::Proliferation, 0.05);
        t
    }

    pub fn get(&self, v: Var) -> f64 {
        self.0[v as usize]
    }

    pub fn set(&mut self, v: Var, x: f64) {
        self.0[v as usize] = x.clamp(0.0, 1.0);
    }
}

/// A threshold on one variable.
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

/// Moves a variable a fixed fraction of the way toward a target on each step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Effect {
    pub var: Var,
    pub toward: f64,
    pub rate: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Stage {
    pub name: &'static str,
    /// Must all hold before the stage may start.
    pub entry: Vec<Cond>,
    pub effects: Vec<Effect>,
    /// The stage ends when all hold.
    pub exit: Vec<Cond>,
    pub max_steps: u32,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Program {
    pub stages: Vec<Stage>,
    /// Checked after every step of every stage.
    pub invariants: Vec<Cond>,
    /// Must all hold after the last stage for the run to count as complete.
    pub done: Vec<Cond>,
}

/// Why a run stopped short.
#[derive(Clone, Debug, PartialEq)]
pub enum Failure {
    /// A stage's entry condition did not hold.
    Blocked { stage: &'static str, unmet: Cond },
    /// A stage did not reach its exit condition within its step budget.
    Stalled { stage: &'static str },
    /// An invariant was violated; the program aborted.
    Aborted { stage: &'static str, violated: Cond },
    /// Every stage ran but the end state does not meet the completion conditions.
    Incomplete { unmet: Cond },
}

/// The record of one completed stage.
#[derive(Clone, Debug, PartialEq)]
pub struct StageRecord {
    pub stage: &'static str,
    pub steps: u32,
    pub after: Tissue,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Run {
    pub trace: Vec<StageRecord>,
    pub end: Tissue,
    pub result: Result<(), Failure>,
}

fn first_unmet(conds: &[Cond], t: &Tissue) -> Option<Cond> {
    conds.iter().copied().find(|c| !c.holds(t))
}

/// Executes a program from a starting state.
pub fn run(program: &Program, start: Tissue) -> Run {
    let mut t = start;
    let mut trace = Vec::new();

    let fail = |trace: Vec<StageRecord>, end: Tissue, f: Failure| Run { trace, end, result: Err(f) };

    for stage in &program.stages {
        if let Some(unmet) = first_unmet(&stage.entry, &t) {
            return fail(trace, t, Failure::Blocked { stage: stage.name, unmet });
        }
        let mut steps = 0;
        while first_unmet(&stage.exit, &t).is_some() {
            if steps == stage.max_steps {
                return fail(trace, t, Failure::Stalled { stage: stage.name });
            }
            for e in &stage.effects {
                let x = t.get(e.var);
                t.set(e.var, x + (e.toward - x) * e.rate);
            }
            steps += 1;
            if let Some(violated) = first_unmet(&program.invariants, &t) {
                return fail(trace, t, Failure::Aborted { stage: stage.name, violated });
            }
        }
        trace.push(StageRecord { stage: stage.name, steps, after: t });
    }

    let result = match first_unmet(&program.done, &t) {
        Some(unmet) => Err(Failure::Incomplete { unmet }),
        None => Ok(()),
    };
    Run { trace, end: t, result }
}
