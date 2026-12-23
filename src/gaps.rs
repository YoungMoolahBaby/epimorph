//! Machine-verifiable Cross-Species Regenerative Gap Ledger (Axolotl -> Acomys -> Mus -> Human) (`R8`, `R9`).
//!
//! Links every stage capability to its empirical ceiling across four reference clades, the `epimorph`
//! software gates that audit it, its primary Goodhart shortcut risk, and its falsifiable next milestone.

use crate::Evidence;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CladeStatus {
    /// Occurs spontaneously in adult non-digit organs.
    NativeAdult,
    /// Achieved in adults via targeted molecular or bioreactor intervention.
    DemonstratedIntervention,
    /// Present in embryogenesis or pediatric distal fingertip regrowth, not adult non-digit organs.
    EmbryonicOrPediatricOnly,
    /// Restricted to specialized niches (e.g., mouse P3 digit tip, adult HOX memory) or partial repair.
    AttenuatedOrPartial,
    /// Not demonstrated in adult non-digit organs; blocked by fibrosis, chromatin, or missing circuits.
    AbsentOrEpigeneticallyLocked,
    /// Not yet characterized in this clade.
    Unknown,
}

impl CladeStatus {
    pub fn label(self) -> &'static str {
        match self {
            CladeStatus::NativeAdult => "native-adult",
            CladeStatus::DemonstratedIntervention => "intervention",
            CladeStatus::EmbryonicOrPediatricOnly => "embryo/pediatric",
            CladeStatus::AttenuatedOrPartial => "partial/niche",
            CladeStatus::AbsentOrEpigeneticallyLocked => "locked/absent",
            CladeStatus::Unknown => "unknown",
        }
    }

    pub fn is_adult_human_blocker(self) -> bool {
        matches!(
            self,
            CladeStatus::AbsentOrEpigeneticallyLocked
                | CladeStatus::EmbryonicOrPediatricOnly
                | CladeStatus::Unknown
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GapEntry {
    pub id: &'static str,
    /// Primary stage (`1..=6`, or `0` for cross-stage capabilities).
    pub stage: u8,
    pub capability: &'static str,
    pub axolotl: CladeStatus,
    pub acomys: CladeStatus,
    pub mus: CladeStatus,
    pub adult_human: CladeStatus,
    pub highest_evidence: Evidence,
    pub citations: &'static str,
    pub verifiers: &'static [&'static str],
    pub goodhart_risk: &'static str,
    pub falsifiable_milestone: &'static str,
}

pub const CROSS_SPECIES_LEDGER: &[GapEntry] = &[
    GapEntry {
        id: "scar_suppression_en1_yap",
        stage: 1,
        capability: "Scar suppression (EN1/YAP/TGFB1)",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::NativeAdult,
        mus: CladeStatus::DemonstratedIntervention,
        adult_human: CladeStatus::AbsentOrEpigeneticallyLocked,
        highest_evidence: Evidence::Mammal,
        citations: "mascharak2021;tomasso_acomys;GSE224879;GSE135985",
        verifiers: &["signature:fibrosis_en1_tgfb_yap_targets", "regulon:yap_tead_fibrosis_output", "calibrated:wound"],
        goodhart_risk: "Chronic non-healing ulcer or ischemic wound mimicking low fibrosis",
        falsifiable_milestone: "Convert adult human ex-vivo wound transcriptome to Acomys-like TGFB3>TGFB1 non-EN1 ECM state without viability loss",
    },
    GapEntry {
        id: "signaling_wound_epidermis",
        stage: 1,
        capability: "Signaling wound epidermis (KRT17/TP63/DLX5)",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::NativeAdult,
        mus: CladeStatus::AttenuatedOrPartial,
        adult_human: CladeStatus::EmbryonicOrPediatricOnly,
        highest_evidence: Evidence::Human,
        citations: "tomasso_acomys;pediatric_fingertip",
        verifiers: &["signature:permissive_wound_epidermis", "paracrine:wound_epidermis_wnt5a_ror2"],
        goodhart_risk: "Passive re-epithelialization closing the wound without mesenchymal signaling",
        falsifiable_milestone: "Demonstrate sustained epithelial WNT5A->ROR2 mesenchymal paracrine signaling in adult human wounds",
    },
    GapEntry {
        id: "reparative_macrophage_niche",
        stage: 1,
        capability: "Reparative macrophage niche (MRC1/ARG1/TGFB3)",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::NativeAdult,
        mus: CladeStatus::AttenuatedOrPartial,
        adult_human: CladeStatus::AttenuatedOrPartial,
        highest_evidence: Evidence::Mammal,
        citations: "godwin2013;simkin2017;tomasso_acomys",
        verifiers: &["signature:reparative_macrophage_niche", "paracrine:macrophage_tgfb3_tgfbr2"],
        goodhart_risk: "Total immune/macrophage ablation suppressing inflammation while destroying blastema competence",
        falsifiable_milestone: "Shift adult human wound macrophages to MRC1/ARG1/TGFB3 state while suppressing TNF/IL1B/NOS2",
    },
    GapEntry {
        id: "nerve_schwann_paracrine",
        stage: 2,
        capability: "Nerve/Schwann paracrine support (PDGFA/OSM/NRG1)",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::AttenuatedOrPartial,
        mus: CladeStatus::AttenuatedOrPartial,
        adult_human: CladeStatus::AbsentOrEpigeneticallyLocked,
        highest_evidence: Evidence::Mammal,
        citations: "johnston2016;GSE143888",
        verifiers: &["paracrine:schwann_pdgfa_pdgfra", "paracrine:schwann_osm_osmr", "paracrine:nerve_nrg1_erbb3"],
        goodhart_risk: "Autocrine fibroblast ligand expression masking denervated stump failure",
        falsifiable_milestone: "Quantify human Schwann-cell PDGFA/OSM/NRG1 secretion and mesenchymal receptor coupling in co-culture",
    },
    GapEntry {
        id: "lineage_restricted_blastema",
        stage: 2,
        capability: "Lineage-restricted blastema (PRRX1/MSX1/LEF1)",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::AttenuatedOrPartial,
        mus: CladeStatus::AttenuatedOrPartial,
        adult_human: CladeStatus::AbsentOrEpigeneticallyLocked,
        highest_evidence: Evidence::Mammal,
        citations: "gerber2018;storer2020;johnson2020;GSE106269;GSE135985;GSE143888;GSE99671",
        verifiers: &["signature:blastema_mesenchymal_identity", "calibrated:blastema", "regulon:wnt_lef1_blastema", "sweep"],
        goodhart_risk: "Cell-cycle-confounded sarcoma/dysplasia mimic or quiescent uninjured tissue mimicking active blastema",
        falsifiable_milestone: "Validate calibrated blastema gate on adult human soft-tissue sarcoma & non-digit wound scRNA-seq cohorts (0% FP)",
    },
    GapEntry {
        id: "epigenetic_enhancer_opening",
        stage: 2,
        capability: "Chromatin enhancer opening without pluripotency escape",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::Unknown,
        mus: CladeStatus::DemonstratedIntervention,
        adult_human: CladeStatus::AbsentOrEpigeneticallyLocked,
        highest_evidence: Evidence::Mammal,
        citations: "ocampo2016;storer2020;johnson2020",
        verifiers: &["chromatin:BLASTEMA_ENHANCERS", "chromatin:LINEAGE_SUPER_ENHANCERS", "chromatin:PLURIPOTENCY_ENHANCERS"],
        goodhart_risk: "Poised POU5F1/NANOG pre-teratoma chromatin opening before mRNA rises",
        falsifiable_milestone: "Open PRRX1/MSX1 enhancers in adult human fibroblasts while keeping PLURIPOTENCY_ENHANCERS <= 0.15 and LINEAGE_SUPER_ENHANCERS >= 0.75",
    },
    GapEntry {
        id: "positional_hox13_memory",
        stage: 3,
        capability: "Adult positional HOX13 memory (HOXA13/HOXD13)",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::Unknown,
        mus: CladeStatus::NativeAdult,
        adult_human: CladeStatus::AttenuatedOrPartial,
        highest_evidence: Evidence::Human,
        citations: "rinn2006;cohn2011;GSE174712",
        verifiers: &["chromatin:HOX13_LOCUS", "signature:genital_tubercle_patterning", "calibrated:patterning"],
        goodhart_risk: "Retained baseline HOX transcripts incapable of organizing a spatial gradient",
        falsifiable_milestone: "Verify HOX13_LOCUS accessibility and morphogen responsiveness in adult human genital-region fibroblasts",
    },
    GapEntry {
        id: "polarized_shh_wnt_patterning",
        stage: 3,
        capability: "Polarized SHH<->FGF10/WNT5A spatial patterning",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::AbsentOrEpigeneticallyLocked,
        mus: CladeStatus::EmbryonicOrPediatricOnly,
        adult_human: CladeStatus::EmbryonicOrPediatricOnly,
        highest_evidence: Evidence::Mammal,
        citations: "cohn2011;rinn2006;GSE174712;GSE175498",
        verifiers: &["spatial:stage3_geometry", "paracrine:epithelium_shh_ptch1", "calibrated:patterning", "regulon:shh_gli1_patterning"],
        goodhart_risk: "Uniform ectopic overexpression (flat unpatterned blob) or wrong-organ digit blastema lacking SHH",
        falsifiable_milestone: "Reconstruct epithelial SHH->PTCH1/GLI1 distance decay (rho <= -0.55) and HOXA13 Moran's I >= 0.45 in human organoids",
    },
    GapEntry {
        id: "neurovascular_outgrowth",
        stage: 4,
        capability: "Neuro-vascular coupled outgrowth (VEGFA/NGF)",
        axolotl: CladeStatus::DemonstratedIntervention,
        acomys: CladeStatus::AttenuatedOrPartial,
        mus: CladeStatus::AttenuatedOrPartial,
        adult_human: CladeStatus::AbsentOrEpigeneticallyLocked,
        highest_evidence: Evidence::Mammal,
        citations: "murugan2022;o2_diffusion_limit_200um;GSE174712",
        verifiers: &["paracrine:mesenchyme_vegfa_kdr", "paracrine:mesenchyme_ngf_ntrk1", "program:outgrowth"],
        goodhart_risk: "Edematous or ischemic unperfused mass expanding faster than angiogenesis/axon growth",
        falsifiable_milestone: "Couple microvascular perfusion (VEGFA->KDR) and axon ingrowth to tissue expansion without LDHA/BNIP3 hypoxia",
    },
    GapEntry {
        id: "localized_hormonal_maturation",
        stage: 5,
        capability: "Localized sex-hormone maturation (AR/MAFB or ESR1/PGR)",
        axolotl: CladeStatus::AbsentOrEpigeneticallyLocked,
        acomys: CladeStatus::Unknown,
        mus: CladeStatus::EmbryonicOrPediatricOnly,
        adult_human: CladeStatus::EmbryonicOrPediatricOnly,
        highest_evidence: Evidence::Human,
        citations: "cunha2019;suzuki2014;GSE174712",
        verifiers: &["signature:hormonal_maturation_androgen", "signature:hormonal_maturation_estrogen", "calibrated:maturation", "regulon:ar_mafb_maturation"],
        goodhart_risk: "Unliganded AR/SRD5A2 mRNA (expressed in both sexes) or XY/XX karyotype leakage masking failed hormonal execution",
        falsifiable_milestone: "Demonstrate local AR->MAFB or ESR1->PGR transcriptional maturation in adult regenerated stroma without systemic endocrine drift",
    },
    GapEntry {
        id: "non_senescent_termination",
        stage: 6,
        capability: "Non-senescent size sensing & Hippo/p53 termination",
        axolotl: CladeStatus::NativeAdult,
        acomys: CladeStatus::NativeAdult,
        mus: CladeStatus::AttenuatedOrPartial,
        adult_human: CladeStatus::AbsentOrEpigeneticallyLocked,
        highest_evidence: Evidence::Human,
        citations: "p53_wnt_quiescence_targets;sasp_exclusion;GSE135985",
        verifiers: &["signature:quiescence_wnt_shutoff", "calibrated:termination", "regulon:p53_homeostatic_quiescence", "chromatin:SASP_ENHANCERS"],
        goodhart_risk: "Pathological CDKN2A/SASP senescence or apoptosis/necrosis mimicking proliferation arrest",
        falsifiable_milestone: "Demonstrate reversible arrest activating CDKN1A/BTG2/DKK1 and closing BLASTEMA_ENHANCERS with SASP <= 0.15",
    },
    GapEntry {
        id: "longitudinal_holdout_monitoring",
        stage: 0,
        capability: "Non-destructive longitudinal holdout monitoring",
        axolotl: CladeStatus::Unknown,
        acomys: CladeStatus::Unknown,
        mus: CladeStatus::Unknown,
        adult_human: CladeStatus::AbsentOrEpigeneticallyLocked,
        highest_evidence: Evidence::Hypothesis,
        citations: "r8_goodhart_monitoring",
        verifiers: &["cli:audit", "cli:spatial", "cli:paracrine"],
        goodhart_risk: "Serial invasive biopsy re-wounding the site and re-triggering fibrotic scarring",
        falsifiable_milestone: "Validate non-destructive cfRNA/cfDNA/imaging correlates of tissue-level holdout audits across stages",
    },
];

pub fn adult_human_blockers() -> Vec<&'static GapEntry> {
    CROSS_SPECIES_LEDGER
        .iter()
        .filter(|g| g.adult_human.is_adult_human_blocker())
        .collect()
}
