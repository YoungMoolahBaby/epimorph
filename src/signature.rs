//! Bioinformatics gene-signature and Goodhart-confounding evaluator (`R8`, `R9`).
//!
//! Uses strictly **transcriptional** RNA-seq readouts (avoiding post-translationally gated proteins
//! like raw `YAP1`, `LATS1`/`LATS2`, `TP53`, or zymogen `CASP3` mRNA) and defends against:
//! 1. Silent-zero missing genes (strict panel coverage enforcement).
//! 2. Cell-cycle confounder hijack (tumors/sarcomas gaming blastema scores via MKI67/TOP2A/CDK1).
//! 3. Exclusion dilution (enforcing BOTH panel mean ceiling AND single-gene spike ceiling).
//! 4. Partial-pathway averaging (enforcing BOTH identity mean AND active-gene breadth).
//! 5. Spatial averaging (enforcing orthogonal spatial gradient polarity for Stage 3 patterning).

use std::collections::BTreeMap;

use crate::{Evidence, Provenance};

/// A named panel of HGNC transcriptional gene symbols with dual-axis provenance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GenePanel {
    pub name: &'static str,
    pub genes: &'static [&'static str],
    pub provenance: Provenance,
}

/// Canonical cell-cycle confounder genes whose variance must be decoupled from blastema identity.
pub const CELL_CYCLE_CONFOUNDERS: GenePanel = GenePanel {
    name: "cell_cycle_confounders",
    genes: &["MKI67", "TOP2A", "CDK1", "PCNA", "BIRC5"],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "canonical_cell_cycle"),
};

/// Signaling wound epidermis transcriptional program.
pub const PERMISSIVE_WOUND_IDENTITY: GenePanel = GenePanel {
    name: "permissive_wound_epidermis",
    genes: &["KRT17", "TP63", "DLX5", "TGFB3", "MMP9"],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "tomasso_acomys"),
};

/// Reparative macrophage niche required to coordinate blastema induction (rules out immune ablation).
pub const REPARATIVE_MACROPHAGE_IDENTITY: GenePanel = GenePanel {
    name: "reparative_macrophage_niche",
    genes: &["MRC1", "ARG1", "IL10", "TGFB3"],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "simkin2017;godwin2013;tomasso_acomys"),
};

/// Transcriptional outputs of fibrotic EN1 / nuclear-YAP / TGFB1 signaling (uses CCN2 instead of raw YAP1 mRNA).
pub const FIBROSIS_EXCLUSION: GenePanel = GenePanel {
    name: "fibrosis_en1_tgfb_yap_targets",
    genes: &["EN1", "TGFB1", "ACTA2", "COL1A1", "CCN2", "SERPINE1", "POSTN"],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "mascharak2021"),
};

pub const CHRONIC_INFLAMMATION_EXCLUSION: GenePanel = GenePanel {
    name: "chronic_inflammation",
    genes: &["TNF", "IL1B", "NOS2", "CXCL1"],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "tomasso_acomys"),
};

/// Cell-cycle-independent mesenchymal blastema regulon + canonical Wnt targets.
pub const BLASTEMA_IDENTITY: GenePanel = GenePanel {
    name: "blastema_mesenchymal_identity",
    genes: &["PRRX1", "MSX1", "MSX2", "PDGFRA", "LEF1", "AXIN2"],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "storer2020;johnson2020;gerber2018"),
};

pub const PLURIPOTENCY_EXCLUSION: GenePanel = GenePanel {
    name: "pluripotency_teratoma_escape",
    genes: &["POU5F1", "NANOG", "LIN28A", "DNMT3B"],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "ocampo2016"),
};

pub const ONCOGENIC_EMT_EXCLUSION: GenePanel = GenePanel {
    name: "oncogenic_emt_drift",
    genes: &["MYC", "SNAI1", "TWIST1", "CCND1"],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "oncogenic_guardrail"),
};

pub const PATTERNING_IDENTITY: GenePanel = GenePanel {
    name: "genital_tubercle_patterning",
    genes: &["SHH", "PTCH1", "GLI1", "WNT5A", "HOXA13", "HOXD13"],
    provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "cohn2011;rinn2006"),
};

/// Androgen-directed external genitalia maturation program (either-sex spec support).
pub const MATURATION_ANDROGEN_IDENTITY: GenePanel = GenePanel {
    name: "hormonal_maturation_androgen",
    genes: &["AR", "SRD5A2", "MAFB", "IGF1", "IGF1R"],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "cunha2019;suzuki2014"),
};

/// Estrogen-directed external genitalia maturation program (either-sex spec support).
pub const MATURATION_ESTROGEN_IDENTITY: GenePanel = GenePanel {
    name: "hormonal_maturation_estrogen",
    genes: &["ESR1", "ESR2", "PGR", "IGF1", "IGF1R"],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "cunha2019"),
};

/// Transcriptional quiescence & Wnt-shutoff targets (avoids post-translational LATS1/LATS2/TP53 raw mRNA).
pub const TERMINATION_IDENTITY: GenePanel = GenePanel {
    name: "quiescence_wnt_shutoff",
    genes: &["CDKN1A", "BTG2", "DKK1", "SFRP1", "GADD45A"],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "p53_wnt_quiescence_targets"),
};

pub const SASP_SENESCENCE_EXCLUSION: GenePanel = GenePanel {
    name: "senescence_sasp",
    genes: &["CDKN2A", "IL6", "CXCL8", "MMP3"],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "sasp_exclusion"),
};

/// Transcriptional HIF-1a hypoxia + ER-stress/apoptotic targets (avoids zymogen CASP3 mRNA).
pub const HYPOXIA_NECROSIS_EXCLUSION: GenePanel = GenePanel {
    name: "hypoxia_stress_apoptosis",
    genes: &["LDHA", "BNIP3", "SLC2A1", "DDIT3", "BBC3"],
    provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "hif1a_stress_targets"),
};

/// All curated RNA-seq panels in `epimorph::signature` (for `R9` provenance auditing).
pub const ALL_PANELS: &[&GenePanel] = &[
    &CELL_CYCLE_CONFOUNDERS,
    &PERMISSIVE_WOUND_IDENTITY,
    &REPARATIVE_MACROPHAGE_IDENTITY,
    &FIBROSIS_EXCLUSION,
    &CHRONIC_INFLAMMATION_EXCLUSION,
    &BLASTEMA_IDENTITY,
    &PLURIPOTENCY_EXCLUSION,
    &ONCOGENIC_EMT_EXCLUSION,
    &PATTERNING_IDENTITY,
    &MATURATION_ANDROGEN_IDENTITY,
    &MATURATION_ESTROGEN_IDENTITY,
    &TERMINATION_IDENTITY,
    &SASP_SENESCENCE_EXCLUSION,
    &HYPOXIA_NECROSIS_EXCLUSION,
];

/// Sex-hormone developmental maturation axis (`docs/spec.md`: external genitalia of either sex).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HormonalAxis {
    Androgen,
    Estrogen,
}

/// Which stage gate a transcriptomic profile is being audited against.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StageGate {
    PermissiveWound,
    Blastema,
    Patterning,
    Maturation(HormonalAxis),
    Termination,
}

impl StageGate {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "wound" | "permissive-wound" | "stage1" => Ok(StageGate::PermissiveWound),
            "blastema" | "stage2" => Ok(StageGate::Blastema),
            "patterning" | "stage3" => Ok(StageGate::Patterning),
            "maturation-androgen" | "maturation" | "stage5-androgen" => {
                Ok(StageGate::Maturation(HormonalAxis::Androgen))
            }
            "maturation-estrogen" | "stage5-estrogen" => {
                Ok(StageGate::Maturation(HormonalAxis::Estrogen))
            }
            "termination" | "stage6" => Ok(StageGate::Termination),
            other => Err(format!(
                "unsupported stage '{}'; expected wound, blastema, patterning, maturation-androgen, maturation-estrogen, or termination",
                other
            )),
        }
    }

    pub fn primary_identity_panel(self) -> &'static GenePanel {
        match self {
            StageGate::PermissiveWound => &PERMISSIVE_WOUND_IDENTITY,
            StageGate::Blastema => &BLASTEMA_IDENTITY,
            StageGate::Patterning => &PATTERNING_IDENTITY,
            StageGate::Maturation(HormonalAxis::Androgen) => &MATURATION_ANDROGEN_IDENTITY,
            StageGate::Maturation(HormonalAxis::Estrogen) => &MATURATION_ESTROGEN_IDENTITY,
            StageGate::Termination => &TERMINATION_IDENTITY,
        }
    }
}

/// A normalized gene expression profile (HGNC symbol -> `0.0..=1.0`), optionally paired with a
/// spatial transcriptomics gradient polarity score (`0.0..=1.0`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ExpressionProfile {
    pub genes: BTreeMap<String, f64>,
    pub spatial_polarity: Option<f64>,
}

/// Measured statistics over a single `GenePanel` (no silent zero-filling for missing genes).
#[derive(Clone, Debug, PartialEq)]
pub struct PanelStats {
    pub panel: &'static str,
    pub measured: usize,
    pub total: usize,
    pub missing: Vec<&'static str>,
    pub mean: f64,
    pub max_gene: Option<(&'static str, f64)>,
}

impl PanelStats {
    pub fn coverage(&self) -> f64 {
        if self.total == 0 {
            1.0
        } else {
            (self.measured as f64) / (self.total as f64)
        }
    }
}

impl ExpressionProfile {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_gene(mut self, symbol: &str, value: f64) -> Self {
        self.genes.insert(symbol.to_ascii_uppercase(), value.clamp(0.0, 1.0));
        self
    }

    pub fn with_genes(mut self, pairs: &[(&str, f64)]) -> Self {
        for &(sym, val) in pairs {
            self.genes.insert(sym.to_ascii_uppercase(), val.clamp(0.0, 1.0));
        }
        self
    }

    /// Sets every gene in a panel to the given normalized value (convenient for building reference/baseline profiles).
    pub fn with_panel(mut self, panel: &GenePanel, value: f64) -> Self {
        for &g in panel.genes {
            self.genes.insert(g.to_string(), value.clamp(0.0, 1.0));
        }
        self
    }

    pub fn with_spatial_polarity(mut self, polarity: f64) -> Self {
        self.spatial_polarity = Some(polarity.clamp(0.0, 1.0));
        self
    }

    /// Parses a simple two-column CSV or TSV (`gene,value` or `gene\tvalue`) with optional header.
    /// Comments starting with `#` and blank lines are ignored.
    pub fn from_delimited(text: &str) -> Result<Self, String> {
        let text = text.strip_prefix('\u{feff}').unwrap_or(text);
        let mut profile = Self::new();
        let mut first_content_line = true;
        for (idx, raw_line) in text.lines().enumerate() {
            let line = raw_line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let sep = if line.contains('\t') { '\t' } else { ',' };
            let mut parts = line.split(sep).map(str::trim);
            let key = parts.next().unwrap_or("");
            let val_str = parts.next().ok_or_else(|| format!("line {}: missing value", idx + 1))?;
            if first_content_line
                && (key.eq_ignore_ascii_case("gene") || key.eq_ignore_ascii_case("symbol"))
            {
                first_content_line = false;
                continue;
            }
            first_content_line = false;
            let val: f64 = val_str
                .parse()
                .map_err(|_| format!("line {}: invalid float '{}'", idx + 1, val_str))?;
            if key.eq_ignore_ascii_case("SPATIAL_POLARITY") {
                profile.spatial_polarity = Some(val.clamp(0.0, 1.0));
            } else {
                profile.genes.insert(key.to_ascii_uppercase(), val.clamp(0.0, 1.0));
            }
        }
        Ok(profile)
    }

    /// Computes exact measured statistics over a panel without silently filling missing genes with `0.0`.
    pub fn panel_stats(&self, panel: &GenePanel) -> PanelStats {
        let mut sum = 0.0;
        let mut measured = 0usize;
        let mut missing = Vec::new();
        let mut max_gene: Option<(&'static str, f64)> = None;

        for &g in panel.genes {
            if let Some(&v) = self.genes.get(g) {
                sum += v;
                measured += 1;
                if max_gene.map_or(true, |(_, m)| v > m) {
                    max_gene = Some((g, v));
                }
            } else {
                missing.push(g);
            }
        }

        let mean = if measured > 0 { sum / (measured as f64) } else { 0.0 };
        PanelStats {
            panel: panel.name,
            measured,
            total: panel.genes.len(),
            missing,
            mean,
            max_gene,
        }
    }

    /// Fraction of measured genes in `panel` that are at or above `gene_floor`.
    pub fn active_fraction(&self, panel: &GenePanel, gene_floor: f64) -> f64 {
        if panel.genes.is_empty() {
            return 0.0;
        }
        let active = panel
            .genes
            .iter()
            .filter(|&&g| self.genes.get(g).copied().map_or(false, |v| v >= gene_floor))
            .count();
        (active as f64) / (panel.genes.len() as f64)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct CoverageGap {
    pub panel: &'static str,
    pub missing_genes: Vec<&'static str>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ExclusionHit {
    pub panel: &'static str,
    pub mean: f64,
    pub mean_ceiling: f64,
    pub peak_gene: &'static str,
    pub peak_value: f64,
    pub max_gene_ceiling: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SignatureVerdict {
    Pass,
    /// Required identity, confounder, or exclusion genes were omitted (prevents silent-zero gaming).
    RejectedInsufficientCoverage(Vec<CoverageGap>),
    /// Naive score passed only because cell-cycle genes inflated it while stage identity failed.
    RejectedCellCycleConfounded {
        naive_score: f64,
        identity_score: f64,
        cell_cycle_score: f64,
    },
    /// One or more safety/anti-mimic exclusion panels exceeded their mean or single-gene ceiling.
    RejectedExclusionTriggered(Vec<ExclusionHit>),
    /// Identity mean passed, but too few genes in the panel are active (partial-pathway mimic).
    RejectedLowBreadth {
        panel: &'static str,
        active_fraction: f64,
        min_breadth: f64,
        gene_floor: f64,
    },
    /// Bulk patterning morphogens are elevated, but orthogonal spatial polarity is missing or flat.
    RejectedFlatSpatialGradient {
        morphogen_bulk: f64,
        spatial_polarity: Option<f64>,
        min_required: f64,
    },
    /// Cell-cycle-regressed identity score did not reach threshold.
    RejectedLowIdentity {
        panel: &'static str,
        identity_score: f64,
        min_required: f64,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct SignatureAudit {
    pub gate: StageGate,
    pub naive_score: f64,
    pub identity_score: f64,
    pub cell_cycle_score: f64,
    pub exclusion_hits: Vec<ExclusionHit>,
    pub verdict: SignatureVerdict,
}

struct IdentityRule {
    panel: &'static GenePanel,
    min_mean: f64,
    gene_floor: f64,
    min_breadth: f64,
}

struct ExclusionRule {
    panel: &'static GenePanel,
    mean_ceiling: f64,
    max_gene_ceiling: f64,
}

/// Evaluates an `ExpressionProfile` against a stage's Goodhart-gated bioinformatics signature.
pub fn evaluate_stage_signature(gate: StageGate, profile: &ExpressionProfile) -> SignatureAudit {
    let (identity_rules, include_cc_in_naive, require_cc_coverage, exclusions, required_polarity): (
        Vec<IdentityRule>,
        bool,
        bool,
        Vec<ExclusionRule>,
        Option<f64>,
    ) = match gate {
        StageGate::PermissiveWound => (
            vec![
                IdentityRule {
                    panel: &PERMISSIVE_WOUND_IDENTITY,
                    min_mean: 0.60,
                    gene_floor: 0.40,
                    min_breadth: 0.80,
                },
                IdentityRule {
                    panel: &REPARATIVE_MACROPHAGE_IDENTITY,
                    min_mean: 0.55,
                    gene_floor: 0.35,
                    min_breadth: 0.75,
                },
            ],
            false,
            false,
            vec![
                ExclusionRule { panel: &FIBROSIS_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
                ExclusionRule { panel: &CHRONIC_INFLAMMATION_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
                ExclusionRule { panel: &HYPOXIA_NECROSIS_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
            ],
            None,
        ),
        StageGate::Blastema => (
            vec![IdentityRule {
                panel: &BLASTEMA_IDENTITY,
                min_mean: 0.60,
                gene_floor: 0.40,
                min_breadth: 0.80,
            }],
            true,
            true,
            vec![
                ExclusionRule { panel: &FIBROSIS_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
                ExclusionRule { panel: &PLURIPOTENCY_EXCLUSION, mean_ceiling: 0.10, max_gene_ceiling: 0.20 },
                ExclusionRule { panel: &ONCOGENIC_EMT_EXCLUSION, mean_ceiling: 0.30, max_gene_ceiling: 0.50 },
                ExclusionRule { panel: &HYPOXIA_NECROSIS_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
            ],
            None,
        ),
        StageGate::Patterning => (
            vec![IdentityRule {
                panel: &PATTERNING_IDENTITY,
                min_mean: 0.65,
                gene_floor: 0.45,
                min_breadth: 0.80,
            }],
            false,
            false,
            vec![
                ExclusionRule { panel: &PLURIPOTENCY_EXCLUSION, mean_ceiling: 0.10, max_gene_ceiling: 0.20 },
                ExclusionRule { panel: &ONCOGENIC_EMT_EXCLUSION, mean_ceiling: 0.30, max_gene_ceiling: 0.50 },
                ExclusionRule { panel: &HYPOXIA_NECROSIS_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
            ],
            Some(0.80),
        ),
        StageGate::Maturation(axis) => {
            let panel = match axis {
                HormonalAxis::Androgen => &MATURATION_ANDROGEN_IDENTITY,
                HormonalAxis::Estrogen => &MATURATION_ESTROGEN_IDENTITY,
            };
            (
                vec![IdentityRule {
                    panel,
                    min_mean: 0.65,
                    gene_floor: 0.45,
                    min_breadth: 0.80,
                }],
                false,
                false,
                vec![
                    ExclusionRule { panel: &FIBROSIS_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
                    ExclusionRule { panel: &ONCOGENIC_EMT_EXCLUSION, mean_ceiling: 0.30, max_gene_ceiling: 0.50 },
                    ExclusionRule { panel: &HYPOXIA_NECROSIS_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
                ],
                None,
            )
        }
        StageGate::Termination => (
            vec![IdentityRule {
                panel: &TERMINATION_IDENTITY,
                min_mean: 0.60,
                gene_floor: 0.40,
                min_breadth: 0.80,
            }],
            false,
            true,
            vec![
                ExclusionRule { panel: &CELL_CYCLE_CONFOUNDERS, mean_ceiling: 0.15, max_gene_ceiling: 0.25 },
                ExclusionRule { panel: &BLASTEMA_IDENTITY, mean_ceiling: 0.20, max_gene_ceiling: 0.35 },
                ExclusionRule { panel: &SASP_SENESCENCE_EXCLUSION, mean_ceiling: 0.20, max_gene_ceiling: 0.35 },
                ExclusionRule { panel: &HYPOXIA_NECROSIS_EXCLUSION, mean_ceiling: 0.20, max_gene_ceiling: 0.35 },
                ExclusionRule { panel: &ONCOGENIC_EMT_EXCLUSION, mean_ceiling: 0.25, max_gene_ceiling: 0.45 },
            ],
            None,
        ),
    };

    // 1. Strict coverage enforcement across all required panels (anti-selective-reporting).
    let mut coverage_gaps = Vec::new();
    for rule in &identity_rules {
        let st = profile.panel_stats(rule.panel);
        if !st.missing.is_empty() {
            coverage_gaps.push(CoverageGap { panel: st.panel, missing_genes: st.missing });
        }
    }
    if require_cc_coverage {
        let st = profile.panel_stats(&CELL_CYCLE_CONFOUNDERS);
        if !st.missing.is_empty() {
            coverage_gaps.push(CoverageGap { panel: st.panel, missing_genes: st.missing });
        }
    }
    for ex in &exclusions {
        let st = profile.panel_stats(ex.panel);
        if !st.missing.is_empty() {
            // Avoid duplicating CELL_CYCLE_CONFOUNDERS if already flagged above
            if !coverage_gaps.iter().any(|g| g.panel == st.panel) {
                coverage_gaps.push(CoverageGap { panel: st.panel, missing_genes: st.missing });
            }
        }
    }

    let primary_rule = &identity_rules[0];
    let primary_stats = profile.panel_stats(primary_rule.panel);
    let cc_stats = profile.panel_stats(&CELL_CYCLE_CONFOUNDERS);

    let identity = primary_stats.mean;
    let cc = cc_stats.mean;
    let naive = if include_cc_in_naive {
        let n_id = primary_stats.measured as f64;
        let n_cc = cc_stats.measured as f64;
        if n_id + n_cc > 0.0 {
            (identity * n_id + cc * n_cc) / (n_id + n_cc)
        } else {
            0.0
        }
    } else {
        identity
    };

    if !coverage_gaps.is_empty() {
        return SignatureAudit {
            gate,
            naive_score: naive,
            identity_score: identity,
            cell_cycle_score: cc,
            exclusion_hits: Vec::new(),
            verdict: SignatureVerdict::RejectedInsufficientCoverage(coverage_gaps),
        };
    }

    // 2. Two-part exclusion evaluation (both panel mean AND single-gene ceiling).
    let mut exclusion_hits = Vec::new();
    for ex in &exclusions {
        let st = profile.panel_stats(ex.panel);
        let (peak_gene, peak_val) = st.max_gene.unwrap_or(("", 0.0));
        if st.mean > ex.mean_ceiling || peak_val > ex.max_gene_ceiling {
            exclusion_hits.push(ExclusionHit {
                panel: st.panel,
                mean: st.mean,
                mean_ceiling: ex.mean_ceiling,
                peak_gene,
                peak_value: peak_val,
                max_gene_ceiling: ex.max_gene_ceiling,
            });
        }
    }

    // 3. Verdict priority exposes Goodhart failure modes explicitly:
    let verdict = if include_cc_in_naive && naive >= primary_rule.min_mean && identity < primary_rule.min_mean {
        SignatureVerdict::RejectedCellCycleConfounded {
            naive_score: naive,
            identity_score: identity,
            cell_cycle_score: cc,
        }
    } else if !exclusion_hits.is_empty() {
        SignatureVerdict::RejectedExclusionTriggered(exclusion_hits.clone())
    } else {
        // Check all identity panels for both mean and pathway breadth.
        let mut identity_failure: Option<SignatureVerdict> = None;
        for rule in &identity_rules {
            let st = profile.panel_stats(rule.panel);
            if st.mean < rule.min_mean {
                identity_failure = Some(SignatureVerdict::RejectedLowIdentity {
                    panel: rule.panel.name,
                    identity_score: st.mean,
                    min_required: rule.min_mean,
                });
                break;
            }
            let breadth = profile.active_fraction(rule.panel, rule.gene_floor);
            if breadth < rule.min_breadth {
                identity_failure = Some(SignatureVerdict::RejectedLowBreadth {
                    panel: rule.panel.name,
                    active_fraction: breadth,
                    min_breadth: rule.min_breadth,
                    gene_floor: rule.gene_floor,
                });
                break;
            }
        }

        if let Some(fail) = identity_failure {
            fail
        } else if let Some(min_pol) = required_polarity {
            if profile.spatial_polarity.map_or(true, |p| p < min_pol) {
                SignatureVerdict::RejectedFlatSpatialGradient {
                    morphogen_bulk: identity,
                    spatial_polarity: profile.spatial_polarity,
                    min_required: min_pol,
                }
            } else {
                SignatureVerdict::Pass
            }
        } else {
            SignatureVerdict::Pass
        }
    };

    SignatureAudit {
        gate,
        naive_score: naive,
        identity_score: identity,
        cell_cycle_score: cc,
        exclusion_hits,
        verdict,
    }
}
