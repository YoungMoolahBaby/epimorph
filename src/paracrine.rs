//! Multi-compartment ligand-receptor (L-R) paracrine verification engine (`R8`, `R9`).
//!
//! Prevents bulk co-expression and autocrine Goodharting by verifying that each required ligand is
//! expressed in the designated **sender** tissue compartment and its cognate receptor is expressed
//! in the designated **receiver** compartment.

use std::collections::BTreeMap;

use crate::signature::ExpressionProfile;
use crate::{Evidence, Provenance};

/// Which regenerative stage's paracrine axes are being audited.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParacrineStage {
    PermissiveWound,
    Blastema,
    Patterning,
    Outgrowth,
}

impl ParacrineStage {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "wound" | "permissive-wound" | "stage1" => Ok(ParacrineStage::PermissiveWound),
            "blastema" | "stage2" => Ok(ParacrineStage::Blastema),
            "patterning" | "stage3" => Ok(ParacrineStage::Patterning),
            "outgrowth" | "stage4" => Ok(ParacrineStage::Outgrowth),
            other => Err(format!(
                "unsupported paracrine stage '{}'; expected wound, blastema, patterning, or outgrowth",
                other
            )),
        }
    }
}

/// A directed ligand->receptor paracrine axis between two distinct tissue compartments.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ParacrineAxis {
    pub stage: ParacrineStage,
    pub name: &'static str,
    pub sender: &'static str,
    pub ligand: &'static str,
    pub receiver: &'static str,
    pub receptor: &'static str,
    pub min_ligand: f64,
    pub min_receptor: f64,
    pub min_coupling: f64,
    pub provenance: Provenance,
}

pub const ALL_PARACRINE_AXES: &[ParacrineAxis] = &[
    // Stage 1: wound epidermis + reparative macrophage signaling to dermal mesenchyme
    ParacrineAxis {
        stage: ParacrineStage::PermissiveWound,
        name: "wound_epidermis_wnt5a_ror2",
        sender: "epithelium",
        ligand: "WNT5A",
        receiver: "mesenchyme",
        receptor: "ROR2",
        min_ligand: 0.50,
        min_receptor: 0.45,
        min_coupling: 0.55,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE143888;tomasso_acomys"),
    },
    ParacrineAxis {
        stage: ParacrineStage::PermissiveWound,
        name: "macrophage_tgfb3_tgfbr2",
        sender: "macrophage",
        ligand: "TGFB3",
        receiver: "mesenchyme",
        receptor: "TGFBR2",
        min_ligand: 0.50,
        min_receptor: 0.45,
        min_coupling: 0.55,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "simkin2017;tomasso_acomys"),
    },
    // Stage 2: Schwann-cell / nerve-derived mitogens -> blastema mesenchyme (johnston2016)
    ParacrineAxis {
        stage: ParacrineStage::Blastema,
        name: "schwann_pdgfa_pdgfra",
        sender: "schwann_nerve",
        ligand: "PDGFA",
        receiver: "mesenchyme",
        receptor: "PDGFRA",
        min_ligand: 0.55,
        min_receptor: 0.55,
        min_coupling: 0.60,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE143888;GSE174712;johnston2016"),
    },
    ParacrineAxis {
        stage: ParacrineStage::Blastema,
        name: "schwann_osm_osmr",
        sender: "schwann_nerve",
        ligand: "OSM",
        receiver: "mesenchyme",
        receptor: "OSMR",
        min_ligand: 0.50,
        min_receptor: 0.50,
        min_coupling: 0.55,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "johnston2016"),
    },
    ParacrineAxis {
        stage: ParacrineStage::Blastema,
        name: "nerve_nrg1_erbb3",
        sender: "schwann_nerve",
        ligand: "NRG1",
        receiver: "mesenchyme",
        receptor: "ERBB3",
        min_ligand: 0.50,
        min_receptor: 0.45,
        min_coupling: 0.55,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "johnston2016;nerve_mitogen"),
    },
    // Stage 3: epithelial SHH organizer <-> mesenchymal FGF10 reciprocal loop (GSE174712; cohn2011)
    // Note: in embryonic genital tubercle, Shh is restricted to the midline endodermal urethral plate
    // (~10-15% of total epithelium), yielding pooled epithelium normalized SHH = 0.38-0.59 (2.86-4.44
    // log2(CPM+1)) vs 0.00 in digit tips and 0.00-0.03 in mesenchyme, with PTCH1 = 0.80-0.91.
    ParacrineAxis {
        stage: ParacrineStage::Patterning,
        name: "epithelium_shh_ptch1",
        sender: "epithelium",
        ligand: "SHH",
        receiver: "mesenchyme",
        receptor: "PTCH1",
        min_ligand: 0.35,
        min_receptor: 0.60,
        min_coupling: 0.55,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE174712;cohn2011"),
    },
    ParacrineAxis {
        stage: ParacrineStage::Patterning,
        name: "mesenchyme_fgf10_fgfr2",
        sender: "mesenchyme",
        ligand: "FGF10",
        receiver: "epithelium",
        receptor: "FGFR2",
        min_ligand: 0.55,
        min_receptor: 0.55,
        min_coupling: 0.60,
        provenance: Provenance::new(Evidence::Mammal, Evidence::Mammal, "GSE143888;GSE174712;cohn2011"),
    },
    // Stage 4: angiogenic & neurotrophic outgrowth coupling
    ParacrineAxis {
        stage: ParacrineStage::Outgrowth,
        name: "mesenchyme_vegfa_kdr",
        sender: "mesenchyme",
        ligand: "VEGFA",
        receiver: "endothelium",
        receptor: "KDR",
        min_ligand: 0.55,
        min_receptor: 0.55,
        min_coupling: 0.60,
        provenance: Provenance::new(Evidence::Human, Evidence::Mammal, "GSE174712;o2_diffusion_limit_200um"),
    },
    ParacrineAxis {
        stage: ParacrineStage::Outgrowth,
        name: "mesenchyme_ngf_ntrk1",
        sender: "mesenchyme",
        ligand: "NGF",
        receiver: "schwann_nerve",
        receptor: "NTRK1",
        min_ligand: 0.50,
        min_receptor: 0.50,
        min_coupling: 0.55,
        provenance: Provenance::new(Evidence::Vertebrate, Evidence::Hypothesis, "murugan2022"),
    },
];

#[derive(Clone, Debug, PartialEq)]
pub enum AxisVerdict {
    Pass,
    RejectedMissingCompartment(&'static str),
    RejectedMissingGene { compartment: &'static str, gene: &'static str },
    RejectedWeakSender { ligand: &'static str, value: f64, min_required: f64 },
    RejectedDeafReceiver { receptor: &'static str, value: f64, min_required: f64 },
    RejectedWeakCoupling { coupling: f64, min_required: f64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct AxisAudit {
    pub axis: &'static str,
    pub sender: &'static str,
    pub ligand: &'static str,
    pub ligand_val: Option<f64>,
    pub receiver: &'static str,
    pub receptor: &'static str,
    pub receptor_val: Option<f64>,
    pub coupling: f64,
    pub verdict: AxisVerdict,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ParacrineReport {
    pub stage: ParacrineStage,
    pub axes: Vec<AxisAudit>,
    pub passed: bool,
}

/// Audits all directed paracrine L-R axes for `stage` against compartment-resolved profiles
/// (keys normalized to lowercase compartment names, e.g. `"epithelium"`, `"mesenchyme"`, `"schwann_nerve"`).
pub fn evaluate_stage_paracrine(
    stage: ParacrineStage,
    compartments: &BTreeMap<String, ExpressionProfile>,
) -> ParacrineReport {
    let mut axes = Vec::new();
    let mut passed = true;

    for ax in ALL_PARACRINE_AXES.iter().filter(|a| a.stage == stage) {
        let sender_prof = match compartments.get(ax.sender) {
            Some(p) => p,
            None => {
                passed = false;
                axes.push(AxisAudit {
                    axis: ax.name,
                    sender: ax.sender,
                    ligand: ax.ligand,
                    ligand_val: None,
                    receiver: ax.receiver,
                    receptor: ax.receptor,
                    receptor_val: None,
                    coupling: 0.0,
                    verdict: AxisVerdict::RejectedMissingCompartment(ax.sender),
                });
                continue;
            }
        };
        let receiver_prof = match compartments.get(ax.receiver) {
            Some(p) => p,
            None => {
                passed = false;
                axes.push(AxisAudit {
                    axis: ax.name,
                    sender: ax.sender,
                    ligand: ax.ligand,
                    ligand_val: sender_prof.genes.get(ax.ligand).copied(),
                    receiver: ax.receiver,
                    receptor: ax.receptor,
                    receptor_val: None,
                    coupling: 0.0,
                    verdict: AxisVerdict::RejectedMissingCompartment(ax.receiver),
                });
                continue;
            }
        };

        let lig = match sender_prof.genes.get(ax.ligand).copied() {
            Some(v) => v,
            None => {
                passed = false;
                axes.push(AxisAudit {
                    axis: ax.name,
                    sender: ax.sender,
                    ligand: ax.ligand,
                    ligand_val: None,
                    receiver: ax.receiver,
                    receptor: ax.receptor,
                    receptor_val: receiver_prof.genes.get(ax.receptor).copied(),
                    coupling: 0.0,
                    verdict: AxisVerdict::RejectedMissingGene {
                        compartment: ax.sender,
                        gene: ax.ligand,
                    },
                });
                continue;
            }
        };

        let rec = match receiver_prof.genes.get(ax.receptor).copied() {
            Some(v) => v,
            None => {
                passed = false;
                axes.push(AxisAudit {
                    axis: ax.name,
                    sender: ax.sender,
                    ligand: ax.ligand,
                    ligand_val: Some(lig),
                    receiver: ax.receiver,
                    receptor: ax.receptor,
                    receptor_val: None,
                    coupling: 0.0,
                    verdict: AxisVerdict::RejectedMissingGene {
                        compartment: ax.receiver,
                        gene: ax.receptor,
                    },
                });
                continue;
            }
        };

        let coupling = (lig * rec).sqrt();
        let verdict = if lig < ax.min_ligand {
            AxisVerdict::RejectedWeakSender {
                ligand: ax.ligand,
                value: lig,
                min_required: ax.min_ligand,
            }
        } else if rec < ax.min_receptor {
            AxisVerdict::RejectedDeafReceiver {
                receptor: ax.receptor,
                value: rec,
                min_required: ax.min_receptor,
            }
        } else if coupling < ax.min_coupling {
            AxisVerdict::RejectedWeakCoupling {
                coupling,
                min_required: ax.min_coupling,
            }
        } else {
            AxisVerdict::Pass
        };

        if verdict != AxisVerdict::Pass {
            passed = false;
        }

        axes.push(AxisAudit {
            axis: ax.name,
            sender: ax.sender,
            ligand: ax.ligand,
            ligand_val: Some(lig),
            receiver: ax.receiver,
            receptor: ax.receptor,
            receptor_val: Some(rec),
            coupling,
            verdict,
        });
    }

    ParacrineReport { stage, axes, passed }
}
