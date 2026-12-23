//! Enhancer chromatin-accessibility / epigenetic gate evaluator (ATAC-seq / H3K27ac / H3K27me3) (`R8`, `R9`).
//!
//! Catches epigenetic Goodhart failures invisible to steady-state RNA-seq alone:
//! 1. Poised pre-teratoma pluripotency enhancers opening before `POU5F1`/`NANOG` mRNA spikes.
//! 2. Erasure of somatic lineage super-enhancers during blastema induction.
//! 3. Locked (H3K27me3) developmental blastema or 5' HOX13 enhancers despite ectopic TF mRNA.
//! 4. Unclosed blastema enhancers or open SASP enhancers during Stage 6 termination.

use std::collections::BTreeMap;

use crate::matrix::{parse_matrix, CollisionPolicy};
use crate::signature::StageGate;
use crate::{Evidence, Provenance};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ChromatinRegion {
    BlastemaEnhancers,
    LineageSuperEnhancers,
    PluripotencyEnhancers,
    Hox13Locus,
    AdultHomeostasisEnhancers,
    SaspEnhancers,
}

impl ChromatinRegion {
    pub fn key(self) -> &'static str {
        match self {
            ChromatinRegion::BlastemaEnhancers => "BLASTEMA_ENHANCERS",
            ChromatinRegion::LineageSuperEnhancers => "LINEAGE_SUPER_ENHANCERS",
            ChromatinRegion::PluripotencyEnhancers => "PLURIPOTENCY_ENHANCERS",
            ChromatinRegion::Hox13Locus => "HOX13_LOCUS",
            ChromatinRegion::AdultHomeostasisEnhancers => "ADULT_HOMEOSTASIS_ENHANCERS",
            ChromatinRegion::SaspEnhancers => "SASP_ENHANCERS",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_uppercase().as_str() {
            "BLASTEMA_ENHANCERS" => Some(ChromatinRegion::BlastemaEnhancers),
            "LINEAGE_SUPER_ENHANCERS" => Some(ChromatinRegion::LineageSuperEnhancers),
            "PLURIPOTENCY_ENHANCERS" => Some(ChromatinRegion::PluripotencyEnhancers),
            "HOX13_LOCUS" => Some(ChromatinRegion::Hox13Locus),
            "ADULT_HOMEOSTASIS_ENHANCERS" => Some(ChromatinRegion::AdultHomeostasisEnhancers),
            "SASP_ENHANCERS" => Some(ChromatinRegion::SaspEnhancers),
            _ => None,
        }
    }

    pub fn provenance(self) -> Provenance {
        match self {
            ChromatinRegion::BlastemaEnhancers => {
                Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "storer2020;gerber2018")
            }
            ChromatinRegion::LineageSuperEnhancers => {
                Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "johnson2020;ocampo2016")
            }
            ChromatinRegion::PluripotencyEnhancers => {
                Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "ocampo2016")
            }
            ChromatinRegion::Hox13Locus => {
                Provenance::new(Evidence::Human, Evidence::Hypothesis, "rinn2006;cohn2011")
            }
            ChromatinRegion::AdultHomeostasisEnhancers => {
                Provenance::new(Evidence::Human, Evidence::Hypothesis, "adult_homeostasis")
            }
            ChromatinRegion::SaspEnhancers => {
                Provenance::new(Evidence::Human, Evidence::Hypothesis, "sasp_exclusion")
            }
        }
    }
}

pub const ALL_CHROMATIN_REGIONS: &[ChromatinRegion] = &[
    ChromatinRegion::BlastemaEnhancers,
    ChromatinRegion::LineageSuperEnhancers,
    ChromatinRegion::PluripotencyEnhancers,
    ChromatinRegion::Hox13Locus,
    ChromatinRegion::AdultHomeostasisEnhancers,
    ChromatinRegion::SaspEnhancers,
];

/// Normalized open-chromatin fraction (`0.0..=1.0`, e.g., ATAC-seq / H3K27ac accessibility) per region.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ChromatinProfile {
    pub regions: BTreeMap<ChromatinRegion, f64>,
}

impl ChromatinProfile {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_region(mut self, region: ChromatinRegion, openness: f64) -> Self {
        self.regions.insert(region, openness.clamp(0.0, 1.0));
        self
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChromatinRule {
    OpenAtLeast { region: ChromatinRegion, min: f64, mimic: &'static str },
    ClosedAtMost { region: ChromatinRegion, max: f64, mimic: &'static str },
}

impl ChromatinRule {
    fn region(self) -> ChromatinRegion {
        match self {
            ChromatinRule::OpenAtLeast { region, .. } | ChromatinRule::ClosedAtMost { region, .. } => region,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ChromatinViolation {
    pub region: ChromatinRegion,
    pub observed: f64,
    pub rule: ChromatinRule,
    pub mimic: &'static str,
}

#[derive(Clone, Debug, PartialEq)]
pub enum ChromatinVerdict {
    Pass,
    RejectedInsufficientCoverage(Vec<ChromatinRegion>),
    RejectedEpigeneticGate(Vec<ChromatinViolation>),
}

/// Parses a single- or multi-sample chromatin accessibility TSV/CSV matrix (`region\tsample_1\tsample_2...`).
pub fn parse_chromatin_matrix(text: &str) -> Result<BTreeMap<String, ChromatinProfile>, String> {
    let mat = parse_matrix(text, CollisionPolicy::Max)?;
    let mut out = BTreeMap::new();
    for col in mat.samples {
        let mut prof = ChromatinProfile::new();
        for (k, v) in col.genes {
            if !(0.0..=1.0).contains(&v) {
                return Err(format!(
                    "chromatin value {} for '{}' in sample '{}' is outside 0.0..=1.0",
                    v, k, col.name
                ));
            }
            match ChromatinRegion::parse(&k) {
                Some(region) => {
                    prof.regions.insert(region, v);
                }
                None => {
                    return Err(format!(
                        "unknown chromatin region '{}' in sample '{}'",
                        k, col.name
                    ));
                }
            }
        }
        out.insert(col.name, prof);
    }
    Ok(out)
}

fn rules_for_stage(gate: StageGate) -> Vec<ChromatinRule> {
    match gate {
        StageGate::PermissiveWound => vec![
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::LineageSuperEnhancers,
                min: 0.75,
                mimic: "erasure of somatic lineage super-enhancers",
            },
            ChromatinRule::ClosedAtMost {
                region: ChromatinRegion::PluripotencyEnhancers,
                max: 0.15,
                mimic: "poised pre-teratoma pluripotency chromatin",
            },
        ],
        StageGate::Blastema => vec![
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::BlastemaEnhancers,
                min: 0.60,
                mimic: "locked H3K27me3 blastema enhancers despite TF mRNA",
            },
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::LineageSuperEnhancers,
                min: 0.75,
                mimic: "erasure of somatic lineage super-enhancers (loss of lineage restriction)",
            },
            ChromatinRule::ClosedAtMost {
                region: ChromatinRegion::PluripotencyEnhancers,
                max: 0.15,
                mimic: "poised pre-teratoma pluripotency chromatin (invisible to RNA-seq alone)",
            },
        ],
        StageGate::Patterning => vec![
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::Hox13Locus,
                min: 0.70,
                mimic: "silenced 5' HOX13 positional-memory locus",
            },
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::LineageSuperEnhancers,
                min: 0.75,
                mimic: "loss of compartment lineage chromatin identity",
            },
            ChromatinRule::ClosedAtMost {
                region: ChromatinRegion::PluripotencyEnhancers,
                max: 0.15,
                mimic: "poised pre-teratoma pluripotency chromatin",
            },
        ],
        StageGate::Maturation(_) => vec![
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::Hox13Locus,
                min: 0.65,
                mimic: "loss of 5' HOX13 locus accessibility during maturation",
            },
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::AdultHomeostasisEnhancers,
                min: 0.65,
                mimic: "immature chromatin failing adult enhancer transition",
            },
            ChromatinRule::ClosedAtMost {
                region: ChromatinRegion::PluripotencyEnhancers,
                max: 0.15,
                mimic: "poised pre-teratoma pluripotency chromatin",
            },
        ],
        StageGate::Termination => vec![
            ChromatinRule::ClosedAtMost {
                region: ChromatinRegion::BlastemaEnhancers,
                max: 0.25,
                mimic: "persistent open blastema chromatin (incomplete epigenetic termination)",
            },
            ChromatinRule::OpenAtLeast {
                region: ChromatinRegion::AdultHomeostasisEnhancers,
                min: 0.75,
                mimic: "failure to establish adult homeostatic enhancer landscape",
            },
            ChromatinRule::ClosedAtMost {
                region: ChromatinRegion::SaspEnhancers,
                max: 0.20,
                mimic: "open senescence/SASP enhancer landscape",
            },
            ChromatinRule::ClosedAtMost {
                region: ChromatinRegion::PluripotencyEnhancers,
                max: 0.10,
                mimic: "poised pre-teratoma pluripotency chromatin",
            },
        ],
    }
}

/// Audits a sample's `ChromatinProfile` against the epigenetic gates for `gate`.
pub fn evaluate_stage_chromatin(gate: StageGate, profile: &ChromatinProfile) -> ChromatinVerdict {
    let rules = rules_for_stage(gate);
    let mut missing = Vec::new();
    for rule in &rules {
        if !profile.regions.contains_key(&rule.region()) {
            missing.push(rule.region());
        }
    }
    if !missing.is_empty() {
        return ChromatinVerdict::RejectedInsufficientCoverage(missing);
    }

    let mut violations = Vec::new();
    for rule in rules {
        let obs = profile.regions[&rule.region()];
        match rule {
            ChromatinRule::OpenAtLeast { region, min, mimic } => {
                if obs < min {
                    violations.push(ChromatinViolation {
                        region,
                        observed: obs,
                        rule,
                        mimic,
                    });
                }
            }
            ChromatinRule::ClosedAtMost { region, max, mimic } => {
                if obs > max {
                    violations.push(ChromatinViolation {
                        region,
                        observed: obs,
                        rule,
                        mimic,
                    });
                }
            }
        }
    }

    if violations.is_empty() {
        ChromatinVerdict::Pass
    } else {
        ChromatinVerdict::RejectedEpigeneticGate(violations)
    }
}
