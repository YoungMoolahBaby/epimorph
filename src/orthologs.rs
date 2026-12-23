//! Explicit cross-species gene ortholog registry (Mouse MGI -> Human HGNC) (`R8`, `R9`).
//!
//! Never relies on silent capitalization alone: explicitly distinguishes 1:1 orthologs from
//! functional homolog substitutions (notably mouse lacking `CXCL8`, substituted via `Cxcl1`/`Cxcl2`)
//! and known cross-species regulatory divergences (`Fgf8` in genital tubercle vs. limb AER, `cohn2011`).

use std::collections::BTreeMap;

use crate::matrix::CollisionPolicy;
use crate::{Evidence, Provenance};

/// Supported input species for gene symbol mapping.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Species {
    Human,
    Mouse,
}

impl Species {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "human" | "hgnc" | "hsapiens" => Ok(Species::Human),
            "mouse" | "mgi" | "mmusculus" => Ok(Species::Mouse),
            other => Err(format!("unsupported species '{}'; expected 'human' or 'mouse'", other)),
        }
    }
}

/// Relationship between a non-human gene symbol and its human HGNC counterpart.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OrthologRelation {
    /// Direct 1:1 ortholog across Mouse and Human.
    OneToOne {
        mouse: &'static str,
        human: &'static str,
    },
    /// Target human gene is absent in mouse; mapped via explicit functional homologs with a logged warning.
    FunctionalHomolog {
        mouse: &'static [&'static str],
        human: &'static str,
        note: &'static str,
        provenance: Provenance,
    },
    /// 1:1 gene symbol exists, but its developmental regulatory role diverges across structures/species.
    DivergentWarning {
        mouse: &'static str,
        human: &'static str,
        note: &'static str,
        provenance: Provenance,
    },
}

/// Curated ortholog table for all `epimorph` panel genes plus key divergent developmental markers.
pub const MOUSE_ORTHOLOGS: &[OrthologRelation] = &[
    // Cell cycle confounders
    OrthologRelation::OneToOne { mouse: "Mki67", human: "MKI67" },
    OrthologRelation::OneToOne { mouse: "Top2a", human: "TOP2A" },
    OrthologRelation::OneToOne { mouse: "Cdk1", human: "CDK1" },
    OrthologRelation::OneToOne { mouse: "Pcna", human: "PCNA" },
    OrthologRelation::OneToOne { mouse: "Birc5", human: "BIRC5" },
    // Stage 1: permissive wound epidermis + reparative macrophages
    OrthologRelation::OneToOne { mouse: "Krt17", human: "KRT17" },
    OrthologRelation::OneToOne { mouse: "Trp63", human: "TP63" },
    OrthologRelation::OneToOne { mouse: "Dlx5", human: "DLX5" },
    OrthologRelation::OneToOne { mouse: "Tgfb3", human: "TGFB3" },
    OrthologRelation::OneToOne { mouse: "Mmp9", human: "MMP9" },
    OrthologRelation::OneToOne { mouse: "Mrc1", human: "MRC1" },
    OrthologRelation::OneToOne { mouse: "Arg1", human: "ARG1" },
    OrthologRelation::OneToOne { mouse: "Il10", human: "IL10" },
    // Stage 1 exclusions: fibrosis + chronic inflammation
    OrthologRelation::OneToOne { mouse: "En1", human: "EN1" },
    OrthologRelation::OneToOne { mouse: "Tgfb1", human: "TGFB1" },
    OrthologRelation::OneToOne { mouse: "Acta2", human: "ACTA2" },
    OrthologRelation::OneToOne { mouse: "Col1a1", human: "COL1A1" },
    OrthologRelation::OneToOne { mouse: "Ccn2", human: "CCN2" },
    OrthologRelation::OneToOne { mouse: "Ctgf", human: "CCN2" }, // legacy MGI alias
    OrthologRelation::OneToOne { mouse: "Serpine1", human: "SERPINE1" },
    OrthologRelation::OneToOne { mouse: "Postn", human: "POSTN" },
    OrthologRelation::OneToOne { mouse: "Tnf", human: "TNF" },
    OrthologRelation::OneToOne { mouse: "Il1b", human: "IL1B" },
    OrthologRelation::OneToOne { mouse: "Nos2", human: "NOS2" },
    OrthologRelation::OneToOne { mouse: "Cxcl1", human: "CXCL1" },
    // Stage 2: blastema identity + exclusions
    OrthologRelation::OneToOne { mouse: "Prrx1", human: "PRRX1" },
    OrthologRelation::OneToOne { mouse: "Msx1", human: "MSX1" },
    OrthologRelation::OneToOne { mouse: "Msx2", human: "MSX2" },
    OrthologRelation::OneToOne { mouse: "Pdgfra", human: "PDGFRA" },
    OrthologRelation::OneToOne { mouse: "Lef1", human: "LEF1" },
    OrthologRelation::OneToOne { mouse: "Axin2", human: "AXIN2" },
    OrthologRelation::OneToOne { mouse: "Pou5f1", human: "POU5F1" },
    OrthologRelation::OneToOne { mouse: "Nanog", human: "NANOG" },
    OrthologRelation::OneToOne { mouse: "Lin28a", human: "LIN28A" },
    OrthologRelation::OneToOne { mouse: "Dnmt3b", human: "DNMT3B" },
    OrthologRelation::OneToOne { mouse: "Myc", human: "MYC" },
    OrthologRelation::OneToOne { mouse: "Snai1", human: "SNAI1" },
    OrthologRelation::OneToOne { mouse: "Twist1", human: "TWIST1" },
    OrthologRelation::OneToOne { mouse: "Ccnd1", human: "CCND1" },
    OrthologRelation::OneToOne { mouse: "Mdm2", human: "MDM2" },
    OrthologRelation::OneToOne { mouse: "Cdk4", human: "CDK4" },
    OrthologRelation::OneToOne { mouse: "Tert", human: "TERT" },
    // Stage 3: patterning + divergent FGF8 warning
    OrthologRelation::OneToOne { mouse: "Shh", human: "SHH" },
    OrthologRelation::OneToOne { mouse: "Ptch1", human: "PTCH1" },
    OrthologRelation::OneToOne { mouse: "Gli1", human: "GLI1" },
    OrthologRelation::OneToOne { mouse: "Wnt5a", human: "WNT5A" },
    OrthologRelation::OneToOne { mouse: "Hoxa13", human: "HOXA13" },
    OrthologRelation::OneToOne { mouse: "Hoxd13", human: "HOXD13" },
    OrthologRelation::DivergentWarning {
        mouse: "Fgf8",
        human: "FGF8",
        note: "FGF8 plays a divergent role in genital tubercle vs. limb AER (Cohn 2011); do not extrapolate limb-AER kinetics",
        provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "cohn2011"),
    },
    // Stage 5: androgen & estrogen maturation
    OrthologRelation::OneToOne { mouse: "Ar", human: "AR" },
    OrthologRelation::OneToOne { mouse: "Srd5a2", human: "SRD5A2" },
    OrthologRelation::OneToOne { mouse: "Mafb", human: "MAFB" },
    OrthologRelation::OneToOne { mouse: "Igf1", human: "IGF1" },
    OrthologRelation::OneToOne { mouse: "Igf1r", human: "IGF1R" },
    OrthologRelation::OneToOne { mouse: "Esr1", human: "ESR1" },
    OrthologRelation::OneToOne { mouse: "Esr2", human: "ESR2" },
    OrthologRelation::OneToOne { mouse: "Pgr", human: "PGR" },
    // Stage 6: termination & SASP + mouse CXCL8 functional homolog
    OrthologRelation::OneToOne { mouse: "Cdkn1a", human: "CDKN1A" },
    OrthologRelation::OneToOne { mouse: "Btg2", human: "BTG2" },
    OrthologRelation::OneToOne { mouse: "Dkk1", human: "DKK1" },
    OrthologRelation::OneToOne { mouse: "Sfrp1", human: "SFRP1" },
    OrthologRelation::OneToOne { mouse: "Gadd45a", human: "GADD45A" },
    OrthologRelation::OneToOne { mouse: "Cdkn2a", human: "CDKN2A" },
    OrthologRelation::OneToOne { mouse: "Il6", human: "IL6" },
    OrthologRelation::OneToOne { mouse: "Mmp3", human: "MMP3" },
    OrthologRelation::FunctionalHomolog {
        mouse: &["Cxcl1", "Cxcl2"],
        human: "CXCL8",
        note: "Mus musculus lacks a CXCL8 (IL-8) ortholog; substituted via CXCR2 chemokine functional homologs Cxcl1/Cxcl2",
        provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "mouse_lacks_cxcl8"),
    },
    // Hypoxia & transcriptional stress/apoptosis
    OrthologRelation::OneToOne { mouse: "Ldha", human: "LDHA" },
    OrthologRelation::OneToOne { mouse: "Bnip3", human: "BNIP3" },
    OrthologRelation::OneToOne { mouse: "Slc2a1", human: "SLC2A1" },
    OrthologRelation::OneToOne { mouse: "Ddit3", human: "DDIT3" },
    OrthologRelation::OneToOne { mouse: "Bbc3", human: "BBC3" },
    // Paracrine L-R axes (Stages 1-4)
    OrthologRelation::OneToOne { mouse: "Ror2", human: "ROR2" },
    OrthologRelation::OneToOne { mouse: "Tgfbr2", human: "TGFBR2" },
    OrthologRelation::OneToOne { mouse: "Pdgfa", human: "PDGFA" },
    OrthologRelation::OneToOne { mouse: "Osm", human: "OSM" },
    OrthologRelation::OneToOne { mouse: "Osmr", human: "OSMR" },
    OrthologRelation::OneToOne { mouse: "Nrg1", human: "NRG1" },
    OrthologRelation::OneToOne { mouse: "Erbb3", human: "ERBB3" },
    OrthologRelation::OneToOne { mouse: "Fgf10", human: "FGF10" },
    OrthologRelation::OneToOne { mouse: "Fgfr2", human: "FGFR2" },
    OrthologRelation::OneToOne { mouse: "Vegfa", human: "VEGFA" },
    OrthologRelation::OneToOne { mouse: "Kdr", human: "KDR" },
    OrthologRelation::OneToOne { mouse: "Ngf", human: "NGF" },
    OrthologRelation::OneToOne { mouse: "Ntrk1", human: "NTRK1" },
];

/// Warning emitted when cross-species mapping uses a non-1:1 substitution or encounters a divergent node.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrthologWarning {
    pub human_symbol: String,
    pub kind: &'static str,
    pub message: String,
}

/// Output of mapping a raw gene expression map into HGNC symbols.
#[derive(Clone, Debug, PartialEq)]
pub struct MappedSample {
    pub genes: BTreeMap<String, f64>,
    /// Number of original (non-synthetic) genes present before functional-homolog aliasing.
    pub original_gene_count: usize,
    /// Sum of original (non-synthetic) values before functional-homolog aliasing (exact raw library size).
    pub original_total_sum: f64,
    pub warnings: Vec<OrthologWarning>,
}

fn insert_with_policy(map: &mut BTreeMap<String, f64>, key: String, val: f64, policy: CollisionPolicy) {
    match map.get_mut(&key) {
        Some(existing) => match policy {
            CollisionPolicy::Sum => *existing += val,
            CollisionPolicy::Max => {
                if val > *existing {
                    *existing = val;
                }
            }
        },
        None => {
            map.insert(key, val);
        }
    }
}

/// Maps a species-specific gene map to HGNC human symbols with transparent warnings.
/// Note: in `Species::Mouse`, `Trp63 -> TP63` and `Ctgf -> CCN2` are mapped accurately rather than
/// relying on broken naive uppercasing (`TRP63` would miss `TP63`!).
pub fn map_to_human(
    species: Species,
    raw: &BTreeMap<String, f64>,
    collision_policy: CollisionPolicy,
) -> MappedSample {
    let mut genes = BTreeMap::new();
    let mut warnings = Vec::new();

    match species {
        Species::Human => {
            for (k, &v) in raw {
                let sym = k.to_ascii_uppercase();
                if sym == "FGF8" {
                    warnings.push(OrthologWarning {
                        human_symbol: "FGF8".to_string(),
                        kind: "divergent_regulatory_role",
                        message: "FGF8 plays a divergent role in genital tubercle vs. limb AER (cohn2011)"
                            .to_string(),
                    });
                }
                insert_with_policy(&mut genes, sym, v, collision_policy);
            }
        }
        Species::Mouse => {
            // Case-insensitive lookup for exact 1:1 and divergent MGI symbols.
            let mut one_to_one: BTreeMap<String, (&'static str, Option<&'static str>)> = BTreeMap::new();
            for rel in MOUSE_ORTHOLOGS {
                match *rel {
                    OrthologRelation::OneToOne { mouse, human } => {
                        one_to_one.insert(mouse.to_ascii_uppercase(), (human, None));
                    }
                    OrthologRelation::DivergentWarning { mouse, human, note, .. } => {
                        one_to_one.insert(mouse.to_ascii_uppercase(), (human, Some(note)));
                    }
                    OrthologRelation::FunctionalHomolog { .. } => {}
                }
            }

            // Map every gene present in the sample.
            let mut raw_upper: BTreeMap<String, f64> = BTreeMap::new();
            for (k, &v) in raw {
                let up = k.to_ascii_uppercase();
                insert_with_policy(&mut raw_upper, up.clone(), v, collision_policy);
                if let Some(&(human, note)) = one_to_one.get(&up) {
                    if let Some(msg) = note {
                        warnings.push(OrthologWarning {
                            human_symbol: human.to_string(),
                            kind: "divergent_regulatory_role",
                            message: msg.to_string(),
                        });
                    }
                    insert_with_policy(&mut genes, human.to_string(), v, collision_policy);
                } else {
                    // Non-panel background genes pass through uppercase to preserve library size in raw-counts mode.
                    insert_with_policy(&mut genes, up, v, collision_policy);
                }
            }

            // Handle functional homolog substitutions (e.g., Mouse Cxcl1/Cxcl2 -> Human CXCL8)
            // ONLY when the human symbol itself is not already directly supplied.
            for rel in MOUSE_ORTHOLOGS {
                if let OrthologRelation::FunctionalHomolog { mouse, human, note, .. } = *rel {
                    if genes.contains_key(human) {
                        continue;
                    }
                    let mut vals = Vec::new();
                    let mut matched_names = Vec::new();
                    for &m in mouse {
                        if let Some(&v) = raw_upper.get(&m.to_ascii_uppercase()) {
                            vals.push(v);
                            matched_names.push(m);
                        }
                    }
                    if !vals.is_empty() {
                        // Use max across functional homologs in all modes: avoids double-counting when
                        // both homologs are equal AND prevents a single-homolog spike (e.g. Cxcl2 high,
                        // Cxcl1=0) from being diluted in half under raw-counts mode.
                        let agg_val = vals.into_iter().fold(0.0_f64, f64::max);
                        genes.insert(human.to_string(), agg_val);
                        warnings.push(OrthologWarning {
                            human_symbol: human.to_string(),
                            kind: "functional_homolog_substitution",
                            message: format!("{} (matched: {})", note, matched_names.join(", ")),
                        });
                    }
                }
            }
        }
    }

    let original_gene_count = raw.len();
    let original_total_sum: f64 = raw.values().sum();
    MappedSample {
        genes,
        original_gene_count,
        original_total_sum,
        warnings,
    }
}
