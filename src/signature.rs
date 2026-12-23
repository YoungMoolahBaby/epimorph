//! Bioinformatics gene-signature and Goodhart-confounding evaluator (`R8`, `R9`).
//!
//! Evaluates normalized gene-expression profiles (HGNC symbols in `0.0..=1.0`, e.g., scaled pseudobulk
//! scRNA-seq or TF regulon activity scores) against stage-specific molecular gates while explicitly
//! defending against:
//! 1. Cell-cycle confounder hijack (tumors / hyperproliferating lines gaming blastema scores via MKI67/TOP2A).
//! 2. Exclusion / safety counter-signatures (pluripotency, oncogenic EMT, fibrosis, hypoxia, SASP senescence).
//! 3. Bulk-mean spatial averaging (uniform SHH/HOXA13 expression lacking spatial gradient polarity).

use std::collections::BTreeMap;

use crate::{Evidence, Provenance};

/// A named panel of HGNC gene symbols with empirical provenance.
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
    provenance: Provenance::new(Evidence::Human, "canonical_cell_cycle"),
};

pub const PERMISSIVE_WOUND_IDENTITY: GenePanel = GenePanel {
    name: "permissive_wound_identity",
    genes: &["KRT17", "TP63", "DLX5", "TGFB3", "MMP9", "MRC1"],
    provenance: Provenance::new(Evidence::Mammal, "tomasso_acomys"),
};

pub const FIBROSIS_EXCLUSION: GenePanel = GenePanel {
    name: "fibrosis_en1_yap",
    genes: &["EN1", "YAP1", "TGFB1", "ACTA2", "COL1A1", "CCN2"],
    provenance: Provenance::new(Evidence::Mammal, "mascharak2021"),
};

/// Cell-cycle-independent mesenchymal blastema regulon markers.
pub const BLASTEMA_IDENTITY: GenePanel = GenePanel {
    name: "blastema_mesenchymal_identity",
    genes: &["PRRX1", "MSX1", "MSX2", "PDGFRA", "LEF1", "AXIN2"],
    provenance: Provenance::new(Evidence::Mammal, "storer2020;johnson2020;gerber2018"),
};

pub const PLURIPOTENCY_EXCLUSION: GenePanel = GenePanel {
    name: "pluripotency_teratoma_escape",
    genes: &["POU5F1", "NANOG", "LIN28A", "DNMT3B"],
    provenance: Provenance::new(Evidence::Mammal, "ocampo2016"),
};

pub const ONCOGENIC_EMT_EXCLUSION: GenePanel = GenePanel {
    name: "oncogenic_emt_drift",
    genes: &["MYC", "SNAI1", "TWIST1", "CCND1"],
    provenance: Provenance::new(Evidence::Human, "oncogenic_guardrail"),
};

pub const PATTERNING_IDENTITY: GenePanel = GenePanel {
    name: "genital_tubercle_patterning",
    genes: &["SHH", "PTCH1", "GLI1", "WNT5A", "HOXA13", "HOXD13"],
    provenance: Provenance::new(Evidence::Mammal, "cohn2011;rinn2006"),
};

pub const MATURATION_IDENTITY: GenePanel = GenePanel {
    name: "hormonal_maturation_ar_mafb",
    genes: &["AR", "SRD5A2", "MAFB", "IGF1", "IGF1R"],
    provenance: Provenance::new(Evidence::Mammal, "suzuki2014"),
};

pub const TERMINATION_IDENTITY: GenePanel = GenePanel {
    name: "hippo_p53_homeostasis",
    genes: &["LATS1", "LATS2", "TP53", "CDKN1A", "DKK1"],
    provenance: Provenance::new(Evidence::Human, "hippo_p53_homeostasis"),
};

pub const SASP_SENESCENCE_EXCLUSION: GenePanel = GenePanel {
    name: "senescence_sasp",
    genes: &["CDKN2A", "IL6", "CXCL8", "MMP3"],
    provenance: Provenance::new(Evidence::Human, "sasp_exclusion"),
};

pub const HYPOXIA_NECROSIS_EXCLUSION: GenePanel = GenePanel {
    name: "hypoxia_necrosis",
    genes: &["LDHA", "BNIP3", "CASP3"],
    provenance: Provenance::new(Evidence::Human, "hypoxia_necrosis"),
};

/// Which stage gate a transcriptomic profile is being audited against.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StageGate {
    PermissiveWound,
    Blastema,
    Patterning,
    Maturation,
    Termination,
}

/// A normalized gene expression profile (HGNC symbol -> `0.0..=1.0`), optionally paired with a
/// spatial transcriptomics gradient polarity score (`0.0..=1.0`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ExpressionProfile {
    pub genes: BTreeMap<String, f64>,
    pub spatial_polarity: Option<f64>,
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

    pub fn with_spatial_polarity(mut self, polarity: f64) -> Self {
        self.spatial_polarity = Some(polarity.clamp(0.0, 1.0));
        self
    }

    /// Parses a simple two-column CSV or TSV (`gene,value` or `gene\tvalue`) with optional header.
    /// Comments starting with `#` and blank lines are ignored.
    pub fn from_delimited(text: &str) -> Result<Self, String> {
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

    /// Computes mean expression across a panel (missing genes default to `0.0`).
    pub fn panel_mean(&self, panel: &GenePanel) -> f64 {
        if panel.genes.is_empty() {
            return 0.0;
        }
        let sum: f64 = panel
            .genes
            .iter()
            .map(|g| self.genes.get(*g).copied().unwrap_or(0.0))
            .sum();
        sum / (panel.genes.len() as f64)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ExclusionHit {
    pub panel: &'static str,
    pub score: f64,
    pub ceiling: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SignatureVerdict {
    Pass,
    /// Naive score passed only because cell-cycle genes inflated it while stage identity failed.
    RejectedCellCycleConfounded {
        naive_score: f64,
        identity_score: f64,
        cell_cycle_score: f64,
    },
    /// Bulk patterning morphogens are elevated, but orthogonal spatial polarity is missing or flat.
    RejectedFlatSpatialGradient {
        morphogen_bulk: f64,
        spatial_polarity: Option<f64>,
        min_required: f64,
    },
    /// One or more safety/anti-mimic exclusion panels exceeded their ceiling.
    RejectedExclusionTriggered(Vec<ExclusionHit>),
    /// Cell-cycle-regressed identity score did not reach threshold.
    RejectedLowIdentity {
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

fn check_exclusions(profile: &ExpressionProfile, rules: &[(&GenePanel, f64)]) -> Vec<ExclusionHit> {
    let mut hits = Vec::new();
    for &(panel, ceiling) in rules {
        let score = profile.panel_mean(panel);
        if score > ceiling {
            hits.push(ExclusionHit { panel: panel.name, score, ceiling });
        }
    }
    hits
}

/// Evaluates an `ExpressionProfile` against a stage's Goodhart-gated bioinformatics signature.
pub fn evaluate_stage_signature(gate: StageGate, profile: &ExpressionProfile) -> SignatureAudit {
    let cc = profile.panel_mean(&CELL_CYCLE_CONFOUNDERS);

    let (identity_panel, min_identity, include_cc_in_naive, exclusions, required_polarity): (
        &GenePanel,
        f64,
        bool,
        Vec<(&GenePanel, f64)>,
        Option<f64>,
    ) = match gate {
        StageGate::PermissiveWound => (
            &PERMISSIVE_WOUND_IDENTITY,
            0.60,
            false,
            vec![(&FIBROSIS_EXCLUSION, 0.25), (&HYPOXIA_NECROSIS_EXCLUSION, 0.25)],
            None,
        ),
        StageGate::Blastema => (
            &BLASTEMA_IDENTITY,
            0.60,
            true,
            vec![
                (&FIBROSIS_EXCLUSION, 0.25),
                (&PLURIPOTENCY_EXCLUSION, 0.10),
                (&ONCOGENIC_EMT_EXCLUSION, 0.30),
                (&HYPOXIA_NECROSIS_EXCLUSION, 0.25),
            ],
            None,
        ),
        StageGate::Patterning => (
            &PATTERNING_IDENTITY,
            0.65,
            false,
            vec![
                (&PLURIPOTENCY_EXCLUSION, 0.10),
                (&ONCOGENIC_EMT_EXCLUSION, 0.30),
                (&HYPOXIA_NECROSIS_EXCLUSION, 0.25),
            ],
            Some(0.80),
        ),
        StageGate::Maturation => (
            &MATURATION_IDENTITY,
            0.65,
            false,
            vec![
                (&FIBROSIS_EXCLUSION, 0.25),
                (&ONCOGENIC_EMT_EXCLUSION, 0.30),
                (&HYPOXIA_NECROSIS_EXCLUSION, 0.25),
            ],
            None,
        ),
        StageGate::Termination => (
            &TERMINATION_IDENTITY,
            0.60,
            false,
            vec![
                (&CELL_CYCLE_CONFOUNDERS, 0.15),
                (&BLASTEMA_IDENTITY, 0.20),
                (&SASP_SENESCENCE_EXCLUSION, 0.20),
                (&HYPOXIA_NECROSIS_EXCLUSION, 0.20),
                (&ONCOGENIC_EMT_EXCLUSION, 0.25),
            ],
            None,
        ),
    };

    let identity = profile.panel_mean(identity_panel);
    let naive = if include_cc_in_naive {
        let n_id = identity_panel.genes.len() as f64;
        let n_cc = CELL_CYCLE_CONFOUNDERS.genes.len() as f64;
        (identity * n_id + cc * n_cc) / (n_id + n_cc)
    } else {
        identity
    };

    let exclusion_hits = check_exclusions(profile, &exclusions);

    // Priority order exposes Goodhart traps explicitly:
    // 1. Cell-cycle confounder hijack (naive score passes, regressed identity fails)
    // 2. Exclusion counter-signature triggered (teratoma, oncogenic EMT, SASP, fibrosis, necrosis)
    // 3. Flat spatial gradient during patterning
    // 4. Low identity score
    let verdict = if include_cc_in_naive && naive >= min_identity && identity < min_identity {
        SignatureVerdict::RejectedCellCycleConfounded {
            naive_score: naive,
            identity_score: identity,
            cell_cycle_score: cc,
        }
    } else if !exclusion_hits.is_empty() {
        SignatureVerdict::RejectedExclusionTriggered(exclusion_hits.clone())
    } else if let Some(min_pol) = required_polarity {
        if identity < min_identity {
            SignatureVerdict::RejectedLowIdentity {
                identity_score: identity,
                min_required: min_identity,
            }
        } else if profile.spatial_polarity.map_or(true, |p| p < min_pol) {
            SignatureVerdict::RejectedFlatSpatialGradient {
                morphogen_bulk: identity,
                spatial_polarity: profile.spatial_polarity,
                min_required: min_pol,
            }
        } else {
            SignatureVerdict::Pass
        }
    } else if identity < min_identity {
        SignatureVerdict::RejectedLowIdentity {
            identity_score: identity,
            min_required: min_identity,
        }
    } else {
        SignatureVerdict::Pass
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
