//! The reference six-stage program (see docs/stages.md).
//!
//! Every threshold and rate here is a placeholder chosen so the program's logic can be exercised.

use crate::Cond::{AtLeast, AtMost};
use crate::Var::*;
use crate::{Effect, Program, Stage};

/// Proliferation above this aborts the run.
pub const PROLIFERATION_CEILING: f64 = 0.9;
/// Proliferation and progenitor fraction must return below this.
pub const ADULT_BASELINE: f64 = 0.1;

fn eff(var: crate::Var, toward: f64, rate: f64) -> Effect {
    Effect { var, toward, rate }
}

pub fn reference() -> Program {
    Program {
        stages: vec![
            Stage {
                name: "permissive wound",
                entry: vec![],
                effects: vec![eff(Fibrosis, 0.0, 0.3)],
                exit: vec![AtMost(Fibrosis, 0.1)],
                max_steps: 50,
            },
            Stage {
                name: "blastema",
                entry: vec![AtMost(Fibrosis, 0.1), AtLeast(Innervation, 0.3)],
                effects: vec![eff(Progenitors, 0.8, 0.25), eff(Proliferation, 0.6, 0.25)],
                exit: vec![AtLeast(Progenitors, 0.6)],
                max_steps: 50,
            },
            Stage {
                name: "patterning",
                entry: vec![AtLeast(Progenitors, 0.6)],
                effects: vec![eff(Pattern, 1.0, 0.2)],
                exit: vec![AtLeast(Pattern, 0.95)],
                max_steps: 100,
            },
            Stage {
                name: "outgrowth",
                entry: vec![AtLeast(Pattern, 0.95), AtLeast(Progenitors, 0.6)],
                effects: vec![eff(Size, 0.5, 0.1), eff(Innervation, 1.0, 0.1)],
                exit: vec![AtLeast(Size, 0.4), AtLeast(Innervation, 0.9)],
                max_steps: 200,
            },
            Stage {
                name: "maturation",
                entry: vec![AtLeast(Size, 0.4), AtLeast(Innervation, 0.9)],
                effects: vec![eff(Size, 1.0, 0.1), eff(Progenitors, 0.2, 0.1)],
                exit: vec![AtLeast(Size, 0.98)],
                max_steps: 200,
            },
            Stage {
                name: "termination",
                entry: vec![AtLeast(Size, 0.98)],
                effects: vec![eff(Proliferation, 0.02, 0.3), eff(Progenitors, 0.0, 0.3)],
                exit: vec![AtMost(Proliferation, ADULT_BASELINE), AtMost(Progenitors, ADULT_BASELINE)],
                max_steps: 100,
            },
        ],
        invariants: vec![AtMost(Proliferation, PROLIFERATION_CEILING)],
        done: vec![
            AtLeast(Size, 0.98),
            AtLeast(Pattern, 0.95),
            AtLeast(Innervation, 0.9),
            AtMost(Fibrosis, 0.1),
            AtMost(Proliferation, ADULT_BASELINE),
            AtMost(Progenitors, ADULT_BASELINE),
        ],
    }
}
