//! Scale-invariant bioinformatics normalization and gene-class saturation scaling (`R8`, `R9`).
//!
//! Defends against:
//! 1. Subset-CPM / dead-tissue inflation (requires genome-wide background >= 500 genes or explicit library size).
//! 2. Sequencing-depth drift (multiplying raw counts by 10x or 0.1x produces identical normalized outputs).
//! 3. TF vs. structural ECM abundance mismatch (class-aware `log2(CPM + 1)` ceilings, explicitly tagged
//!    `quantification: Hypothesis` until fitted to reference cohorts).

use std::collections::BTreeMap;

use crate::orthologs::MappedSample;
use crate::signature::ExpressionProfile;
use crate::{Evidence, Provenance};

/// Default minimum background genes required to compute unbiased CPM from raw counts.
pub const DEFAULT_MIN_BACKGROUND_GENES: usize = 500;

/// Explicit input scale contract (never guessed silently).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum InputScale {
    /// Values already normalized to `0.0..=1.0`. Values outside `0.0..=1.0` return an error.
    PreScaled01,
    /// Raw non-negative UMI/read counts; converted via `CPM -> log2(CPM + 1)` -> gene-class scaling.
    RawCounts {
        min_background_genes: usize,
        explicit_library_size: Option<f64>,
    },
    /// Already `log2(CPM + 1)` non-negative values; mapped via gene-class saturation ceilings.
    Log2Cpm,
}

impl InputScale {
    pub fn parse(s: &str, explicit_library_size: Option<f64>) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "pre-scaled" | "prescaled" | "01" => Ok(InputScale::PreScaled01),
            "raw-counts" | "counts" | "raw" => Ok(InputScale::RawCounts {
                min_background_genes: DEFAULT_MIN_BACKGROUND_GENES,
                explicit_library_size,
            }),
            "log2-cpm" | "log2cpm" => Ok(InputScale::Log2Cpm),
            other => Err(format!(
                "unsupported input scale '{}'; expected 'pre-scaled', 'raw-counts', or 'log2-cpm'",
                other
            )),
        }
    }
}

/// Broad transcriptional abundance class used to map `log2(CPM + 1)` onto `0.0..=1.0`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum GeneClass {
    /// Low-to-moderate abundance developmental & lineage transcription factors.
    TranscriptionFactor,
    /// Intermediate abundance secreted ligands, receptors, and signaling feedback effectors.
    SignalingLigandReceptor,
    /// High-abundance ECM, cytoskeletal, cell-cycle, and metabolic stress transcripts.
    StructuralEcmCellCycle,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClassSaturationSpec {
    pub class: GeneClass,
    pub name: &'static str,
    /// `log2(CPM + 1)` level mapped to `1.0`.
    pub saturation_log2_cpm: f64,
    pub provenance: Provenance,
}

/// Gene-class saturation ceilings (explicitly tagged `quantification: Hypothesis` until cohort calibration).
pub const CLASS_SATURATION_SPECS: &[ClassSaturationSpec] = &[
    ClassSaturationSpec {
        class: GeneClass::TranscriptionFactor,
        name: "transcription_factor",
        saturation_log2_cpm: 6.0,
        provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "tf_log2cpm_saturation_prior"),
    },
    ClassSaturationSpec {
        class: GeneClass::SignalingLigandReceptor,
        name: "signaling_ligand_receptor",
        saturation_log2_cpm: 7.5,
        provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "signaling_log2cpm_saturation_prior"),
    },
    ClassSaturationSpec {
        class: GeneClass::StructuralEcmCellCycle,
        name: "structural_ecm_cell_cycle",
        saturation_log2_cpm: 10.0,
        provenance: Provenance::new(Evidence::Human, Evidence::Hypothesis, "ecm_cc_log2cpm_saturation_prior"),
    },
];

/// Returns the biological abundance class for an HGNC gene symbol.
pub fn gene_class(hgnc: &str) -> GeneClass {
    match hgnc {
        // Transcription factors
        "EN1" | "PRRX1" | "MSX1" | "MSX2" | "LEF1" | "POU5F1" | "NANOG" | "HOXA13" | "HOXD13"
        | "AR" | "MAFB" | "ESR1" | "ESR2" | "PGR" | "SNAI1" | "TWIST1" | "MYC" | "GLI1" | "DLX5"
        | "TP63" | "DDIT3" | "TERT" => GeneClass::TranscriptionFactor,
        // Secreted ligands, receptors, cytokines, feedback regulators
        "TGFB1" | "TGFB3" | "SHH" | "PTCH1" | "WNT5A" | "PDGFRA" | "AXIN2" | "IGF1" | "IGF1R"
        | "IL6" | "IL10" | "TNF" | "IL1B" | "CXCL1" | "CXCL8" | "DKK1" | "SFRP1" | "SRD5A2"
        | "MRC1" | "ARG1" | "NOS2" | "ROR2" | "TGFBR2" | "PDGFA" | "OSM" | "OSMR" | "NRG1"
        | "ERBB3" | "FGF10" | "FGFR2" | "VEGFA" | "KDR" | "NGF" | "NTRK1" => {
            GeneClass::SignalingLigandReceptor
        }
        // Structural ECM, cell cycle, metabolic / hypoxia / quiescence effectors
        _ => GeneClass::StructuralEcmCellCycle,
    }
}

pub fn saturation_log2_cpm(hgnc: &str) -> f64 {
    let cls = gene_class(hgnc);
    CLASS_SATURATION_SPECS
        .iter()
        .find(|s| s.class == cls)
        .map(|s| s.saturation_log2_cpm)
        .unwrap_or(10.0)
}

#[derive(Clone, Debug, PartialEq)]
pub enum NormalizationError {
    NonFiniteValue { gene: String },
    NegativeValue { gene: String, value: f64 },
    OutOfPreScaledRange { gene: String, value: f64 },
    InsufficientBackgroundGenes { measured: usize, required: usize },
    ZeroLibrarySize,
    InvalidExplicitLibrarySize(f64),
    ExplicitLibrarySizeBelowObserved { explicit: f64, observed: f64 },
}

impl std::fmt::Display for NormalizationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            NormalizationError::NonFiniteValue { gene } => write!(f, "non-finite value for gene '{}'", gene),
            NormalizationError::NegativeValue { gene, value } => {
                write!(f, "negative value {} for gene '{}'", value, gene)
            }
            NormalizationError::OutOfPreScaledRange { gene, value } => {
                write!(f, "pre-scaled value {} for gene '{}' is outside 0.0..=1.0", value, gene)
            }
            NormalizationError::InsufficientBackgroundGenes { measured, required } => write!(
                f,
                "raw-counts normalization requires >= {} background genes (got {}); pass --library-size to override",
                required, measured
            ),
            NormalizationError::ZeroLibrarySize => write!(f, "total library count is zero"),
            NormalizationError::InvalidExplicitLibrarySize(v) => {
                write!(f, "explicit library size {} must be finite and > 0", v)
            }
            NormalizationError::ExplicitLibrarySizeBelowObserved { explicit, observed } => write!(
                f,
                "explicit library size {} is smaller than observed total counts {} (would produce impossible CPM > 1e6)",
                explicit, observed
            ),
        }
    }
}

/// Normalized output carrying both the `0..=1` `ExpressionProfile` and `log2(CPM + 1)` values when available.
#[derive(Clone, Debug, PartialEq)]
pub struct NormalizedSample {
    pub profile: ExpressionProfile,
    /// `log2(CPM + 1)` map for downstream fold-change comparison against a matched baseline.
    pub log2_cpm: Option<BTreeMap<String, f64>>,
    pub library_size: Option<f64>,
}

/// Normalizes an HGNC-mapped gene expression dictionary according to the explicit `InputScale`.
pub fn normalize_sample(
    genes: &BTreeMap<String, f64>,
    spatial_polarity: Option<f64>,
    scale: InputScale,
) -> Result<NormalizedSample, NormalizationError> {
    for (g, &v) in genes {
        if !v.is_finite() {
            return Err(NormalizationError::NonFiniteValue { gene: g.clone() });
        }
    }

    match scale {
        InputScale::PreScaled01 => {
            let mut out = BTreeMap::new();
            for (g, &v) in genes {
                if !(0.0..=1.0).contains(&v) {
                    return Err(NormalizationError::OutOfPreScaledRange { gene: g.clone(), value: v });
                }
                out.insert(g.clone(), v);
            }
            Ok(NormalizedSample {
                profile: ExpressionProfile {
                    genes: out,
                    spatial_polarity: spatial_polarity.map(|p| p.clamp(0.0, 1.0)),
                },
                log2_cpm: None,
                library_size: None,
            })
        }
        InputScale::RawCounts { min_background_genes, explicit_library_size } => {
            for (g, &v) in genes {
                if v < 0.0 {
                    return Err(NormalizationError::NegativeValue { gene: g.clone(), value: v });
                }
            }
            let observed_sum: f64 = genes.values().sum();
            let lib_size = match explicit_library_size {
                Some(ls) => {
                    if !ls.is_finite() || ls <= 0.0 {
                        return Err(NormalizationError::InvalidExplicitLibrarySize(ls));
                    }
                    if ls + 1e-6 < observed_sum {
                        return Err(NormalizationError::ExplicitLibrarySizeBelowObserved {
                            explicit: ls,
                            observed: observed_sum,
                        });
                    }
                    ls
                }
                None => {
                    if genes.len() < min_background_genes {
                        return Err(NormalizationError::InsufficientBackgroundGenes {
                            measured: genes.len(),
                            required: min_background_genes,
                        });
                    }
                    if observed_sum <= 0.0 {
                        return Err(NormalizationError::ZeroLibrarySize);
                    }
                    observed_sum
                }
            };

            let mut log2_map = BTreeMap::new();
            let mut scaled = BTreeMap::new();
            for (g, &count) in genes {
                let cpm = (count / lib_size) * 1_000_000.0;
                let l2 = (cpm + 1.0).log2();
                let sat = saturation_log2_cpm(g);
                log2_map.insert(g.clone(), l2);
                scaled.insert(g.clone(), (l2 / sat).clamp(0.0, 1.0));
            }
            Ok(NormalizedSample {
                profile: ExpressionProfile {
                    genes: scaled,
                    spatial_polarity: spatial_polarity.map(|p| p.clamp(0.0, 1.0)),
                },
                log2_cpm: Some(log2_map),
                library_size: Some(lib_size),
            })
        }
        InputScale::Log2Cpm => {
            let mut log2_map = BTreeMap::new();
            let mut scaled = BTreeMap::new();
            for (g, &l2) in genes {
                if l2 < 0.0 {
                    return Err(NormalizationError::NegativeValue { gene: g.clone(), value: l2 });
                }
                let sat = saturation_log2_cpm(g);
                log2_map.insert(g.clone(), l2);
                scaled.insert(g.clone(), (l2 / sat).clamp(0.0, 1.0));
            }
            Ok(NormalizedSample {
                profile: ExpressionProfile {
                    genes: scaled,
                    spatial_polarity: spatial_polarity.map(|p| p.clamp(0.0, 1.0)),
                },
                log2_cpm: Some(log2_map),
                library_size: None,
            })
        }
    }
}

/// Normalizes an HGNC-mapped `MappedSample`, preserving exact original gene count and library size
/// so functional-homolog substitutions (e.g., Mouse Cxcl1/Cxcl2 -> CXCL8) never distort CPM.
pub fn normalize_mapped_sample(
    mapped: &MappedSample,
    spatial_polarity: Option<f64>,
    scale: InputScale,
) -> Result<NormalizedSample, NormalizationError> {
    match scale {
        InputScale::RawCounts { min_background_genes, explicit_library_size } => {
            for (g, &v) in &mapped.genes {
                if !v.is_finite() {
                    return Err(NormalizationError::NonFiniteValue { gene: g.clone() });
                }
                if v < 0.0 {
                    return Err(NormalizationError::NegativeValue { gene: g.clone(), value: v });
                }
            }
            let lib_size = match explicit_library_size {
                Some(ls) => {
                    if !ls.is_finite() || ls <= 0.0 {
                        return Err(NormalizationError::InvalidExplicitLibrarySize(ls));
                    }
                    if ls + 1e-6 < mapped.original_total_sum {
                        return Err(NormalizationError::ExplicitLibrarySizeBelowObserved {
                            explicit: ls,
                            observed: mapped.original_total_sum,
                        });
                    }
                    ls
                }
                None => {
                    if mapped.original_gene_count < min_background_genes {
                        return Err(NormalizationError::InsufficientBackgroundGenes {
                            measured: mapped.original_gene_count,
                            required: min_background_genes,
                        });
                    }
                    if mapped.original_total_sum <= 0.0 {
                        return Err(NormalizationError::ZeroLibrarySize);
                    }
                    mapped.original_total_sum
                }
            };

            let mut log2_map = BTreeMap::new();
            let mut scaled = BTreeMap::new();
            for (g, &count) in &mapped.genes {
                let cpm = (count / lib_size) * 1_000_000.0;
                let l2 = (cpm + 1.0).log2();
                let sat = saturation_log2_cpm(g);
                log2_map.insert(g.clone(), l2);
                scaled.insert(g.clone(), (l2 / sat).clamp(0.0, 1.0));
            }
            Ok(NormalizedSample {
                profile: ExpressionProfile {
                    genes: scaled,
                    spatial_polarity: spatial_polarity.map(|p| p.clamp(0.0, 1.0)),
                },
                log2_cpm: Some(log2_map),
                library_size: Some(lib_size),
            })
        }
        other => normalize_sample(&mapped.genes, spatial_polarity, other),
    }
}

/// Computes mean `log2FC = mean(log2(CPM_sample + 1) - log2(CPM_baseline + 1))` over a list of genes.
pub fn panel_mean_log2fc(
    sample_log2: &BTreeMap<String, f64>,
    baseline_log2: &BTreeMap<String, f64>,
    genes: &[&str],
) -> Option<f64> {
    let mut sum = 0.0;
    let mut count = 0usize;
    for &g in genes {
        if let (Some(&s), Some(&b)) = (sample_log2.get(g), baseline_log2.get(g)) {
            sum += s - b;
            count += 1;
        }
    }
    if count > 0 {
        Some(sum / (count as f64))
    } else {
        None
    }
}
