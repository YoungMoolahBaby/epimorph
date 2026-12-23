use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::process;

use epimorph::calibrated::{
    evaluate_calibrated_blastema, evaluate_calibrated_maturation, evaluate_calibrated_patterning,
    evaluate_calibrated_permissive_wound, evaluate_calibrated_termination,
    CalibratedMaturationVerdict, CalibratedPatterningVerdict, CalibratedTerminationVerdict,
    CalibratedVerdict, CalibratedWoundVerdict, TissueAge, CALIBRATED_MATURATION_PROVENANCE,
    CALIBRATED_PATTERNING_PROVENANCE, CALIBRATED_PROVENANCE, CALIBRATED_TERMINATION_PROVENANCE,
    CALIBRATED_WOUND_PROVENANCE,
};
use epimorph::chromatin::{
    evaluate_stage_chromatin, parse_chromatin_matrix, ChromatinProfile, ChromatinVerdict,
    ALL_CHROMATIN_REGIONS,
};
use epimorph::gaps::{adult_human_blockers, CROSS_SPECIES_LEDGER};
use epimorph::kinetics::{
    audit_simulator_kinetics, fit_empirical_geo_kinetics, KineticsVerdict,
    HUMAN_TIMESCALE_PROVENANCE, KINETICS_PROVENANCE,
};
use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::mex::{aggregate_mex_compartments, aggregate_mex_whole, COMPARTMENTS};
use epimorph::normalize::{
    normalize_mapped_sample, panel_mean_log2fc, InputScale, CLASS_SATURATION_SPECS,
};
use epimorph::orthologs::{map_to_human, OrthologRelation, Species, MOUSE_ORTHOLOGS};
use epimorph::paracrine::{
    evaluate_stage_paracrine, AxisVerdict, ParacrineStage, ALL_PARACRINE_AXES,
};
use epimorph::regulon::{evaluate_stage_regulons, RegulonAudit, RegulonVerdict, ALL_REGULONS};
use epimorph::signature::{
    evaluate_stage_signature, ExpressionProfile, HormonalAxis, SignatureAudit, SignatureVerdict,
    StageGate, ALL_PANELS, FIBROSIS_EXCLUSION, HYPOXIA_NECROSIS_EXCLUSION,
    ONCOGENIC_EMT_EXCLUSION, PLURIPOTENCY_EXCLUSION,
};
use epimorph::spatial::{
    evaluate_stage3_spatial, parse_spatial_spots, SpatialVerdict, SPATIAL_GEOMETRY_PROVENANCE,
};
use epimorph::sweep::{run_sweep, EnvelopeVerdict, SweepConfig};
use epimorph::{program, run, Evidence, Tissue, Var};

fn print_usage() {
    eprintln!(
        "\
epimorph — Goodhart-gated molecular GRN simulator & bioinformatics auditor

USAGE:
  epimorph [simulate]
  epimorph sweep [--samples 200] [--uncertainty 0.25] [--seed 42] [--min-pass 0.80] [--max-abort 0.02] [--format table|json]
  epimorph audit <file.tsv|csv> --stage <stage> [OPTIONS]
  epimorph calibrated-wound <file.tsv|csv> [--species human|mouse] [--format table|json]
  epimorph calibrated-blastema <file.tsv|csv> [--species human|mouse] [--baseline <sample>] [--format table|json]
  epimorph calibrated-patterning <compartments.tsv|csv> [--species human|mouse] [--age adult|embryonic] [--format table|json]
  epimorph calibrated-maturation <file.tsv|csv> --axis <androgen|estrogen> [--species human|mouse] [--age adult|embryonic] [--format table|json]
  epimorph calibrated-termination <file.tsv|csv> [--species human|mouse] [--format table|json]
  epimorph spatial <spots.tsv|csv> [--format table|json]
  epimorph paracrine <compartments.tsv|csv> --stage <wound|blastema|patterning|outgrowth> [OPTIONS]
  epimorph gaps [--stage <0..6>] [--blockers-only] [--format table|json]
  epimorph kinetics [--root <dir>] [--format table|json]
  epimorph mex-pseudobulk --mode <whole|compartments> [--scale raw-counts|log2-cpm] [--panel-only] --out <out.tsv> <spec...>
  epimorph provenance

AUDIT OPTIONS:
  --stage <wound|blastema|patterning|maturation-androgen|maturation-estrogen|termination>
  --species <human|mouse>                   (default: human)
  --scale <pre-scaled|raw-counts|log2-cpm>  (default: pre-scaled)
  --library-size <N>                        (optional override for raw-counts mode)
  --baseline <sample_name>                  (optional matched baseline column for log2FC readout)
  --regulons                                (also enforce signed TF->target regulon & discordance gates)
  --chromatin <file.tsv|csv>                (optional ATAC/enhancer accessibility matrix paired by sample)
  --format <table|json>                     (default: table)

EXIT CODES:
  0  success (all audited samples/axes passed)
  1  usage / parse / normalization error
  2  one or more gates rejected by Goodhart, spatial, paracrine, regulon, chromatin, or exclusion checks"
    );
}

fn cmd_simulate() -> i32 {
    let p = program::reference();
    let r = run(&p, Tissue::stump());

    println!(
        "{:<18} {:>4} {:>5}  {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>6}",
        "stage", "days", "total", "fibr", "m2im", "w.epi", "blast", "polar", "vasc", "nerv", "size", "prol", "g.inst"
    );
    for rec in &r.trace {
        let t = &rec.after;
        println!(
            "{:<18} {:>4} {:>5}  {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>6.3}",
            rec.stage,
            rec.days,
            rec.cumulative_days,
            t.get(Var::Fibrosis),
            t.get(Var::ProRegenerativeImmune),
            t.get(Var::WoundEpidermis),
            t.get(Var::Blastema),
            t.get(Var::PositionalPolarity),
            t.get(Var::VascularPerfusion),
            t.get(Var::Innervation),
            t.get(Var::Size),
            t.get(Var::Proliferation),
            t.get(Var::GenomicInstability),
        );
    }

    let m = r.evidence.mechanism;
    let q = r.evidence.quantification;
    println!(
        "\ndual-axis provenance audit (R9): components={}\n  mechanism      : [human]={} [mammal]={} [vertebrate]={} [hypothesis]={}\n  quantification : [human]={} [mammal]={} [vertebrate]={} [hypothesis]={}",
        m.total(),
        m.human,
        m.mammal,
        m.vertebrate,
        m.hypothesis,
        q.human,
        q.mammal,
        q.vertebrate,
        q.hypothesis
    );

    let sarcoma_mimic = ExpressionProfile::new()
        .with_panel(&FIBROSIS_EXCLUSION, 0.10)
        .with_panel(&PLURIPOTENCY_EXCLUSION, 0.01)
        .with_panel(&ONCOGENIC_EMT_EXCLUSION, 0.20)
        .with_panel(&HYPOXIA_NECROSIS_EXCLUSION, 0.10)
        .with_genes(&[
            ("MKI67", 0.98),
            ("TOP2A", 0.96),
            ("CDK1", 0.95),
            ("PCNA", 0.94),
            ("BIRC5", 0.92),
            ("PRRX1", 0.50),
            ("MSX1", 0.35),
            ("MSX2", 0.25),
            ("PDGFRA", 0.50),
            ("LEF1", 0.20),
            ("AXIN2", 0.20),
        ]);
    let audit = evaluate_stage_signature(StageGate::Blastema, &sarcoma_mimic);
    println!(
        "goodhart bioinfo check (sarcoma mimic @ blastema): naive={:.2}, cc_regressed_id={:.2}, cc={:.2} => {:?}",
        audit.naive_score, audit.identity_score, audit.cell_cycle_score, audit.verdict
    );

    match r.result {
        Ok(()) => {
            println!("status: complete ({} simulated days; all holdout audits passed)", r.total_days);
            0
        }
        Err(f) => {
            println!("status: failed: {:?}", f);
            1
        }
    }
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

fn verdict_label(v: &SignatureVerdict) -> &'static str {
    match v {
        SignatureVerdict::Pass => "PASS",
        SignatureVerdict::RejectedInsufficientCoverage(_) => "REJECTED_COVERAGE",
        SignatureVerdict::RejectedCellCycleConfounded { .. } => "REJECTED_CELL_CYCLE_CONFOUNDED",
        SignatureVerdict::RejectedExclusionTriggered(_) => "REJECTED_EXCLUSION",
        SignatureVerdict::RejectedLowBreadth { .. } => "REJECTED_LOW_BREADTH",
        SignatureVerdict::RejectedFlatSpatialGradient { .. } => "REJECTED_FLAT_SPATIAL",
        SignatureVerdict::RejectedLowIdentity { .. } => "REJECTED_LOW_IDENTITY",
    }
}

fn verdict_detail(v: &SignatureVerdict) -> String {
    match v {
        SignatureVerdict::Pass => "ok".to_string(),
        SignatureVerdict::RejectedInsufficientCoverage(gaps) => {
            let parts: Vec<String> = gaps
                .iter()
                .map(|g| format!("{}[{}]", g.panel, g.missing_genes.join(",")))
                .collect();
            format!("missing: {}", parts.join("; "))
        }
        SignatureVerdict::RejectedCellCycleConfounded {
            naive_score,
            identity_score,
            cell_cycle_score,
        } => format!(
            "naive={:.2} fooled by cell_cycle={:.2} (regressed_id={:.2})",
            naive_score, cell_cycle_score, identity_score
        ),
        SignatureVerdict::RejectedExclusionTriggered(hits) => {
            let parts: Vec<String> = hits
                .iter()
                .map(|h| {
                    format!(
                        "{}(mean={:.2}/{:.2}, peak {}={:.2}/{:.2})",
                        h.panel, h.mean, h.mean_ceiling, h.peak_gene, h.peak_value, h.max_gene_ceiling
                    )
                })
                .collect();
            parts.join("; ")
        }
        SignatureVerdict::RejectedLowBreadth {
            panel,
            active_fraction,
            min_breadth,
            gene_floor,
        } => format!(
            "{}: active={:.2} < {:.2} (floor={:.2})",
            panel, active_fraction, min_breadth, gene_floor
        ),
        SignatureVerdict::RejectedFlatSpatialGradient {
            spatial_polarity,
            min_required,
            ..
        } => format!("spatial_polarity={:?} < {:.2}", spatial_polarity, min_required),
        SignatureVerdict::RejectedLowIdentity {
            panel,
            identity_score,
            min_required,
        } => format!("{}: {:.2} < {:.2}", panel, identity_score, min_required),
    }
}

fn regulon_failure_summary(audits: &[RegulonAudit]) -> Option<(&'static str, String)> {
    for a in audits {
        match &a.verdict {
            RegulonVerdict::Pass => {}
            RegulonVerdict::RejectedDiscordant { regulon, tf, tf_expr, activity } => {
                return Some((
                    "REJECTED_REGULON_DISCORDANT",
                    format!("{}: {} mRNA={:.2} but target activity={:.2}", regulon, tf, tf_expr, activity),
                ));
            }
            RegulonVerdict::RejectedMissingTargets { regulon, missing } => {
                return Some((
                    "REJECTED_REGULON_COVERAGE",
                    format!("{} missing targets [{}]", regulon, missing.join(",")),
                ));
            }
            RegulonVerdict::RejectedEssentialTargetFailed {
                regulon,
                target,
                contribution,
                min_required,
            } => {
                return Some((
                    "REJECTED_REGULON_ESSENTIAL",
                    format!(
                        "{}: essential target {} contrib={:.2} < {:.2}",
                        regulon, target, contribution, min_required
                    ),
                ));
            }
            RegulonVerdict::RejectedActivityOutOfBounds { regulon, activity, requirement } => {
                return Some((
                    "REJECTED_REGULON",
                    format!("{}: activity={:.2} failed {:?}", regulon, activity, requirement),
                ));
            }
        }
    }
    None
}

fn chromatin_failure_summary(v: &ChromatinVerdict) -> Option<(&'static str, String)> {
    match v {
        ChromatinVerdict::Pass => None,
        ChromatinVerdict::RejectedInsufficientCoverage(regions) => {
            let keys: Vec<&str> = regions.iter().map(|r| r.key()).collect();
            Some(("REJECTED_CHROMATIN_COVERAGE", format!("missing [{}]", keys.join(","))))
        }
        ChromatinVerdict::RejectedEpigeneticGate(viols) => {
            let parts: Vec<String> = viols
                .iter()
                .map(|x| format!("{}={:.2} ({})", x.region.key(), x.observed, x.mimic))
                .collect();
            Some(("REJECTED_CHROMATIN", parts.join("; ")))
        }
    }
}

struct SampleReport {
    name: String,
    audit: SignatureAudit,
    final_label: &'static str,
    final_detail: String,
    baseline_log2fc: Option<f64>,
    warnings: Vec<String>,
}

fn cmd_audit(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing input file path");
        print_usage();
        return 1;
    }

    let mut file_path: Option<String> = None;
    let mut stage_str: Option<String> = None;
    let mut species_str = "human".to_string();
    let mut scale_str = "pre-scaled".to_string();
    let mut library_size: Option<f64> = None;
    let mut baseline_name: Option<String> = None;
    let mut check_regulons = false;
    let mut chromatin_path: Option<String> = None;
    let mut format = "table".to_string();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--stage" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --stage requires a value");
                    return 1;
                }
                stage_str = Some(args[i].clone());
            }
            "--species" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --species requires a value");
                    return 1;
                }
                species_str = args[i].clone();
            }
            "--scale" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --scale requires a value");
                    return 1;
                }
                scale_str = args[i].clone();
            }
            "--library-size" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --library-size requires a numeric value");
                    return 1;
                }
                match args[i].parse::<f64>() {
                    Ok(v) => library_size = Some(v),
                    Err(_) => {
                        eprintln!("error: invalid --library-size '{}'", args[i]);
                        return 1;
                    }
                }
            }
            "--baseline" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --baseline requires a sample name");
                    return 1;
                }
                baseline_name = Some(args[i].clone());
            }
            "--regulons" => {
                check_regulons = true;
            }
            "--chromatin" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --chromatin requires a file path");
                    return 1;
                }
                chromatin_path = Some(args[i].clone());
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            "-h" | "--help" => {
                print_usage();
                return 0;
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            path => {
                if file_path.is_none() {
                    file_path = Some(path.to_string());
                } else {
                    eprintln!("error: unexpected extra argument '{}'", path);
                    return 1;
                }
            }
        }
        i += 1;
    }

    let path = match file_path {
        Some(p) => p,
        None => {
            eprintln!("error: missing input file path");
            return 1;
        }
    };
    let stage = match stage_str.as_deref() {
        Some(s) => match StageGate::parse(s) {
            Ok(g) => g,
            Err(e) => {
                eprintln!("error: {}", e);
                return 1;
            }
        },
        None => {
            eprintln!("error: --stage is required");
            return 1;
        }
    };
    let species = match Species::parse(&species_str) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {}", e);
            return 1;
        }
    };
    let scale = match InputScale::parse(&scale_str, library_size) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {}", e);
            return 1;
        }
    };

    let content = match fs::read_to_string(&path) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("error reading '{}': {}", path, e);
            return 1;
        }
    };

    let chromatin_map: Option<BTreeMap<String, ChromatinProfile>> = match chromatin_path {
        Some(ref cpath) => {
            let ctext = match fs::read_to_string(cpath) {
                Ok(c) => c,
                Err(e) => {
                    eprintln!("error reading chromatin file '{}': {}", cpath, e);
                    return 1;
                }
            };
            match parse_chromatin_matrix(&ctext) {
                Ok(m) => Some(m),
                Err(e) => {
                    eprintln!("chromatin parse error: {}", e);
                    return 1;
                }
            }
        }
        None => None,
    };

    let collision_policy = CollisionPolicy::for_scale(scale);
    let matrix = match parse_matrix(&content, collision_policy) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("parse error: {}", e);
            return 1;
        }
    };

    let mut mapped_norm = Vec::with_capacity(matrix.samples.len());
    for col in &matrix.samples {
        let mapped = map_to_human(species, &col.genes, collision_policy);
        let norm = match normalize_mapped_sample(&mapped, col.spatial_polarity, scale) {
            Ok(n) => n,
            Err(e) => {
                eprintln!("normalization error in sample '{}': {}", col.name, e);
                return 1;
            }
        };
        let mut warns: Vec<String> = mapped
            .warnings
            .iter()
            .map(|w| format!("[{}:{}] {}", w.kind, w.human_symbol, w.message))
            .collect();
        for c in &matrix.collisions {
            warns.push(format!(
                "[duplicate_gene:{}] {} rows aggregated via {:?}",
                c.gene, c.occurrences, c.policy
            ));
        }
        mapped_norm.push((col.name.clone(), norm, warns));
    }

    let baseline_log2 = if let Some(ref bname) = baseline_name {
        match mapped_norm.iter().find(|(n, _, _)| n == bname) {
            Some((_, norm, _)) => match &norm.log2_cpm {
                Some(l2) => Some(l2.clone()),
                None => {
                    eprintln!("error: --baseline requires --scale raw-counts or log2-cpm");
                    return 1;
                }
            },
            None => {
                eprintln!("error: baseline sample '{}' not found in matrix", bname);
                return 1;
            }
        }
    } else {
        None
    };

    let primary_panel = stage.primary_identity_panel();
    let mut reports = Vec::with_capacity(mapped_norm.len());
    let mut any_failed = false;

    for (name, norm, warnings) in mapped_norm {
        let audit = evaluate_stage_signature(stage, &norm.profile);
        let mut final_label = verdict_label(&audit.verdict);
        let mut final_detail = verdict_detail(&audit.verdict);

        // If RNA-seq panel passed, enforce optional Phase 2 signed regulon and chromatin gates.
        if audit.verdict == SignatureVerdict::Pass && check_regulons {
            let reg_audits = evaluate_stage_regulons(stage, &norm.profile);
            if let Some((lbl, det)) = regulon_failure_summary(&reg_audits) {
                final_label = lbl;
                final_detail = det;
            }
        }
        if final_label == "PASS" {
            if let Some(ref cmap) = chromatin_map {
                let empty = ChromatinProfile::new();
                let cprof = cmap.get(&name).unwrap_or(&empty);
                let cv = evaluate_stage_chromatin(stage, cprof);
                if let Some((lbl, det)) = chromatin_failure_summary(&cv) {
                    final_label = lbl;
                    final_detail = det;
                }
            }
        }

        if final_label != "PASS" {
            any_failed = true;
        }
        let fc = match (&norm.log2_cpm, &baseline_log2) {
            (Some(s), Some(b)) => panel_mean_log2fc(s, b, primary_panel.genes),
            _ => None,
        };
        reports.push(SampleReport {
            name,
            audit,
            final_label,
            final_detail,
            baseline_log2fc: fc,
            warnings,
        });
    }

    if format == "json" {
        println!("{{");
        println!("  \"stage\": \"{:?}\",", stage);
        println!("  \"species\": \"{:?}\",", species);
        println!("  \"samples\": [");
        for (idx, rep) in reports.iter().enumerate() {
            let comma = if idx + 1 < reports.len() { "," } else { "" };
            let fc_json = match rep.baseline_log2fc {
                Some(v) => format!("{:.4}", v),
                None => "null".to_string(),
            };
            let warns_json: Vec<String> = rep
                .warnings
                .iter()
                .map(|w| format!("\"{}\"", json_escape(w)))
                .collect();
            println!(
                "    {{\"sample\": \"{}\", \"naive\": {:.4}, \"identity\": {:.4}, \"cell_cycle\": {:.4}, \"baseline_log2fc\": {}, \"verdict\": \"{}\", \"detail\": \"{}\", \"warnings\": [{}]}}{}",
                json_escape(&rep.name),
                rep.audit.naive_score,
                rep.audit.identity_score,
                rep.audit.cell_cycle_score,
                fc_json,
                rep.final_label,
                json_escape(&rep.final_detail),
                warns_json.join(", "),
                comma
            );
        }
        println!("  ]");
        println!("}}");
    } else {
        println!(
            "{:<26} {:>6} {:>6} {:>6} {:>8}  {:<30} {}",
            "sample", "naive", "ident", "cc", "log2fc", "verdict", "detail"
        );
        for rep in &reports {
            let fc_str = match rep.baseline_log2fc {
                Some(v) => format!("{:+.2}", v),
                None => "-".to_string(),
            };
            println!(
                "{:<26} {:>6.2} {:>6.2} {:>6.2} {:>8}  {:<30} {}",
                rep.name,
                rep.audit.naive_score,
                rep.audit.identity_score,
                rep.audit.cell_cycle_score,
                fc_str,
                rep.final_label,
                rep.final_detail
            );
        }
        let mut printed_warnings: Vec<&str> = Vec::new();
        for rep in &reports {
            for w in &rep.warnings {
                if !printed_warnings.contains(&w.as_str()) {
                    printed_warnings.push(w.as_str());
                }
            }
        }
        if !printed_warnings.is_empty() {
            println!("\nwarnings:");
            for w in printed_warnings {
                println!("  - {}", w);
            }
        }
    }

    if any_failed {
        2
    } else {
        0
    }
}

fn cmd_provenance() -> i32 {
    let p = program::reference();
    let ev = p.evidence_summary();

    println!("=== epimorph R9 Dual-Axis Provenance & Hypothesis Debt Ledger ===\n");
    println!(
        "1. Simulator GRN & Holdout Audits ({} components)\n   mechanism      : [human]={} [mammal]={} [vertebrate]={} [hypothesis]={}\n   quantification : [human]={} [mammal]={} [vertebrate]={} [hypothesis]={}",
        ev.mechanism.total(),
        ev.mechanism.human,
        ev.mechanism.mammal,
        ev.mechanism.vertebrate,
        ev.mechanism.hypothesis,
        ev.quantification.human,
        ev.quantification.mammal,
        ev.quantification.vertebrate,
        ev.quantification.hypothesis
    );

    println!("\n2. Bioinformatics RNA-seq Gene Panels ({} panels)", ALL_PANELS.len());
    for panel in ALL_PANELS {
        println!(
            "   - {:<32} mech={:<12} quant={:<12} genes={:<2} cite={}",
            panel.name,
            panel.provenance.mechanism.tag(),
            panel.provenance.quantification.tag(),
            panel.genes.len(),
            panel.provenance.citation
        );
    }

    println!("\n3. Signed TF->Target Regulons ({} regulons)", ALL_REGULONS.len());
    for reg in ALL_REGULONS {
        println!(
            "   - {:<28} tf={:<6} mech={:<12} quant={:<12} targets={:<2} cite={}",
            reg.name,
            reg.tf,
            reg.provenance.mechanism.tag(),
            reg.provenance.quantification.tag(),
            reg.targets.len(),
            reg.provenance.citation
        );
    }

    println!("\n4. Chromatin / Enhancer Accessibility Gates ({} regions)", ALL_CHROMATIN_REGIONS.len());
    for &region in ALL_CHROMATIN_REGIONS {
        let prov = region.provenance();
        println!(
            "   - {:<28} mech={:<12} quant={:<12} cite={}",
            region.key(),
            prov.mechanism.tag(),
            prov.quantification.tag(),
            prov.citation
        );
    }

    println!("\n5. Normalization Gene-Class Saturation Priors ({} classes)", CLASS_SATURATION_SPECS.len());
    for spec in CLASS_SATURATION_SPECS {
        println!(
            "   - {:<28} log2(CPM+1)_sat={:<5.1} mech={:<12} quant={:<12} cite={}",
            spec.name,
            spec.saturation_log2_cpm,
            spec.provenance.mechanism.tag(),
            spec.provenance.quantification.tag(),
            spec.provenance.citation
        );
    }

    println!("\n6. Multi-Compartment Paracrine L-R Axes ({} axes)", ALL_PARACRINE_AXES.len());
    for ax in ALL_PARACRINE_AXES {
        println!(
            "   - {:<28} {}:{} -> {}:{} mech={:<12} quant={:<12} cite={}",
            ax.name,
            ax.sender,
            ax.ligand,
            ax.receiver,
            ax.receptor,
            ax.provenance.mechanism.tag(),
            ax.provenance.quantification.tag(),
            ax.provenance.citation
        );
    }

    println!(
        "\n7. Stage 3 Spatial Geometry, Real-GEO Calibrated Auditors & Longitudinal Kinetics:\n   - spatial_stage3         mech={} quant={} cite={}\n   - calibrated_wound       mech={} quant={} cite={}\n   - calibrated_blastema    mech={} quant={} cite={}\n   - calibrated_patterning  mech={} quant={} cite={}\n   - calibrated_maturation  mech={} quant={} cite={}\n   - calibrated_termination mech={} quant={} cite={}\n   - longitudinal_kinetics  mech={} quant={} cite={}\n   - human_allometric_scale mech={} quant={} cite={}",
        SPATIAL_GEOMETRY_PROVENANCE.mechanism.tag(),
        SPATIAL_GEOMETRY_PROVENANCE.quantification.tag(),
        SPATIAL_GEOMETRY_PROVENANCE.citation,
        CALIBRATED_WOUND_PROVENANCE.mechanism.tag(),
        CALIBRATED_WOUND_PROVENANCE.quantification.tag(),
        CALIBRATED_WOUND_PROVENANCE.citation,
        CALIBRATED_PROVENANCE.mechanism.tag(),
        CALIBRATED_PROVENANCE.quantification.tag(),
        CALIBRATED_PROVENANCE.citation,
        CALIBRATED_PATTERNING_PROVENANCE.mechanism.tag(),
        CALIBRATED_PATTERNING_PROVENANCE.quantification.tag(),
        CALIBRATED_PATTERNING_PROVENANCE.citation,
        CALIBRATED_MATURATION_PROVENANCE.mechanism.tag(),
        CALIBRATED_MATURATION_PROVENANCE.quantification.tag(),
        CALIBRATED_MATURATION_PROVENANCE.citation,
        CALIBRATED_TERMINATION_PROVENANCE.mechanism.tag(),
        CALIBRATED_TERMINATION_PROVENANCE.quantification.tag(),
        CALIBRATED_TERMINATION_PROVENANCE.citation,
        KINETICS_PROVENANCE.mechanism.tag(),
        KINETICS_PROVENANCE.quantification.tag(),
        KINETICS_PROVENANCE.citation,
        HUMAN_TIMESCALE_PROVENANCE.mechanism.tag(),
        HUMAN_TIMESCALE_PROVENANCE.quantification.tag(),
        HUMAN_TIMESCALE_PROVENANCE.citation
    );

    println!("\n8. Cross-Species Ortholog Substitutions & Divergent Warnings");
    for rel in MOUSE_ORTHOLOGS {
        match *rel {
            OrthologRelation::FunctionalHomolog { mouse, human, note, provenance } => {
                println!(
                    "   - [homolog]   mouse {:?} -> {} mech={} quant={} | {}",
                    mouse,
                    human,
                    provenance.mechanism.tag(),
                    provenance.quantification.tag(),
                    note
                );
            }
            OrthologRelation::DivergentWarning { mouse, human, note, provenance } => {
                println!(
                    "   - [divergent] mouse {} -> {} mech={} quant={} | {}",
                    mouse,
                    human,
                    provenance.mechanism.tag(),
                    provenance.quantification.tag(),
                    note
                );
            }
            OrthologRelation::OneToOne { .. } => {}
        }
    }

    let mut hyp_mechanisms = Vec::new();
    for stage in &p.stages {
        for e in &stage.effects {
            if e.provenance.mechanism == Evidence::Hypothesis {
                hyp_mechanisms.push(format!("{}:{:?} ({})", stage.name, e.var, e.provenance.citation));
            }
        }
    }
    println!("\n9. Unproven Mechanism Debt ([hypothesis] mechanisms: {})", hyp_mechanisms.len());
    for item in hyp_mechanisms {
        println!("   - {}", item);
    }

    0
}

fn cmd_spatial(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing spatial spots file path");
        print_usage();
        return 1;
    }
    let mut path: Option<String> = None;
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'", format);
                    return 1;
                }
            }
            "-h" | "--help" => {
                print_usage();
                return 0;
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            p => {
                if path.is_none() {
                    path = Some(p.to_string());
                } else {
                    eprintln!("error: unexpected extra argument '{}'", p);
                    return 1;
                }
            }
        }
        i += 1;
    }

    let p = match path {
        Some(p) => p,
        None => {
            eprintln!("error: missing spatial spots file path");
            return 1;
        }
    };
    let text = match fs::read_to_string(&p) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("error reading '{}': {}", p, e);
            return 1;
        }
    };
    let ds = match parse_spatial_spots(&text) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("spatial parse error: {}", e);
            return 1;
        }
    };
    let audit = evaluate_stage3_spatial(&ds);
    let passed = audit.verdict == SpatialVerdict::Pass;

    if format == "json" {
        let p_dec = audit
            .ptch1_decay_spearman
            .map_or("null".to_string(), |v| format!("{:.4}", v));
        let g_dec = audit
            .gli1_decay_spearman
            .map_or("null".to_string(), |v| format!("{:.4}", v));
        println!(
            "{{\"spots\": {}, \"epi_shh\": {:.4}, \"mes_shh\": {:.4}, \"ptch1_decay_rho\": {}, \"gli1_decay_rho\": {}, \"derived_spatial_polarity\": {:.4}, \"passed\": {}, \"verdict\": \"{}\"}}",
            audit.spot_count,
            audit.epi_shh_mean,
            audit.mes_shh_mean,
            p_dec,
            g_dec,
            audit.derived_spatial_polarity,
            passed,
            json_escape(&format!("{:?}", audit.verdict))
        );
    } else {
        println!(
            "{:<8} {:>6} {:>8} {:>9} {:>9}",
            "gene", "mean", "var", "morans_I", "pd_rho"
        );
        for m in &audit.gene_metrics {
            let mi = m.morans_i.map_or("NA".to_string(), |v| format!("{:+.3}", v));
            let pd = m.pd_spearman.map_or("NA".to_string(), |v| format!("{:+.3}", v));
            println!("{:<8} {:>6.3} {:>8.4} {:>9} {:>9}", m.gene, m.mean, m.variance, mi, pd);
        }
        println!(
            "\norganizer SHH: epi={:.2} vs mes={:.2} | decay_rho: PTCH1={:?}, GLI1={:?} | derived_polarity={:.2}",
            audit.epi_shh_mean,
            audit.mes_shh_mean,
            audit.ptch1_decay_spearman,
            audit.gli1_decay_spearman,
            audit.derived_spatial_polarity
        );
        println!("verdict: {:?}", audit.verdict);
    }

    if passed {
        0
    } else {
        2
    }
}

fn cmd_paracrine(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing compartments matrix file path");
        print_usage();
        return 1;
    }
    let mut file_path: Option<String> = None;
    let mut stage_str: Option<String> = None;
    let mut species_str = "human".to_string();
    let mut scale_str = "pre-scaled".to_string();
    let mut library_size: Option<f64> = None;
    let mut format = "table".to_string();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--stage" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --stage requires a value");
                    return 1;
                }
                stage_str = Some(args[i].clone());
            }
            "--species" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --species requires a value");
                    return 1;
                }
                species_str = args[i].clone();
            }
            "--scale" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --scale requires a value");
                    return 1;
                }
                scale_str = args[i].clone();
            }
            "--library-size" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --library-size requires a value");
                    return 1;
                }
                match args[i].parse::<f64>() {
                    Ok(v) => library_size = Some(v),
                    Err(_) => {
                        eprintln!("error: invalid --library-size '{}'", args[i]);
                        return 1;
                    }
                }
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            "-h" | "--help" => {
                print_usage();
                return 0;
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            p => {
                if file_path.is_none() {
                    file_path = Some(p.to_string());
                } else {
                    eprintln!("error: unexpected extra argument '{}'", p);
                    return 1;
                }
            }
        }
        i += 1;
    }

    let path = match file_path {
        Some(p) => p,
        None => {
            eprintln!("error: missing compartments matrix file path");
            return 1;
        }
    };
    let stage = match stage_str.as_deref() {
        Some(s) => match ParacrineStage::parse(s) {
            Ok(st) => st,
            Err(e) => {
                eprintln!("error: {}", e);
                return 1;
            }
        },
        None => {
            eprintln!("error: --stage is required");
            return 1;
        }
    };
    let species = match Species::parse(&species_str) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {}", e);
            return 1;
        }
    };
    let scale = match InputScale::parse(&scale_str, library_size) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {}", e);
            return 1;
        }
    };
    let content = match fs::read_to_string(&path) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("error reading '{}': {}", path, e);
            return 1;
        }
    };
    let policy = CollisionPolicy::for_scale(scale);
    let mat = match parse_matrix(&content, policy) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("parse error: {}", e);
            return 1;
        }
    };

    let mut compartments = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(species, &col.genes, policy);
        let norm = match normalize_mapped_sample(&mapped, col.spatial_polarity, scale) {
            Ok(n) => n,
            Err(e) => {
                eprintln!("normalization error in compartment '{}': {}", col.name, e);
                return 1;
            }
        };
        compartments.insert(col.name.to_ascii_lowercase(), norm.profile);
    }

    let rep = evaluate_stage_paracrine(stage, &compartments);
    if format == "json" {
        println!("{{");
        println!("  \"stage\": \"{:?}\",", rep.stage);
        println!("  \"passed\": {},", rep.passed);
        println!("  \"axes\": [");
        for (idx, ax) in rep.axes.iter().enumerate() {
            let comma = if idx + 1 < rep.axes.len() { "," } else { "" };
            println!(
                "    {{\"axis\": \"{}\", \"sender\": \"{}\", \"ligand\": \"{}\", \"receiver\": \"{}\", \"receptor\": \"{}\", \"coupling\": {:.4}, \"verdict\": \"{}\"}}{}",
                ax.axis,
                ax.sender,
                ax.ligand,
                ax.receiver,
                ax.receptor,
                ax.coupling,
                json_escape(&format!("{:?}", ax.verdict)),
                comma
            );
        }
        println!("  ]");
        println!("}}");
    } else {
        println!(
            "{:<28} {:<16} {:>6} {:<16} {:>6} {:>8}  {}",
            "axis", "sender:lig", "val", "receiver:rec", "val", "coupling", "verdict"
        );
        for ax in &rep.axes {
            let lv = ax.ligand_val.map_or("NA".to_string(), |v| format!("{:.2}", v));
            let rv = ax.receptor_val.map_or("NA".to_string(), |v| format!("{:.2}", v));
            println!(
                "{:<28} {:<16} {:>6} {:<16} {:>6} {:>8.2}  {}",
                ax.axis,
                format!("{}:{}", ax.sender, ax.ligand),
                lv,
                format!("{}:{}", ax.receiver, ax.receptor),
                rv,
                ax.coupling,
                if ax.verdict == AxisVerdict::Pass {
                    "PASS".to_string()
                } else {
                    format!("{:?}", ax.verdict)
                }
            );
        }
    }

    if rep.passed {
        0
    } else {
        2
    }
}

fn cmd_sweep(args: &[String]) -> i32 {
    let mut cfg = SweepConfig::default();
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--samples" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --samples requires a positive integer");
                    return 1;
                }
                match args[i].parse::<usize>() {
                    Ok(v) if v >= 4 => cfg.samples = v,
                    _ => {
                        eprintln!("error: --samples must be an integer >= 4");
                        return 1;
                    }
                }
            }
            "--uncertainty" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --uncertainty requires a float in (0, 1)");
                    return 1;
                }
                match args[i].parse::<f64>() {
                    Ok(v) if v > 0.0 && v < 1.0 => cfg.uncertainty = v,
                    _ => {
                        eprintln!("error: --uncertainty must be in (0.0, 1.0)");
                        return 1;
                    }
                }
            }
            "--seed" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --seed requires an integer");
                    return 1;
                }
                match args[i].parse::<u64>() {
                    Ok(v) => cfg.seed = v,
                    Err(_) => {
                        eprintln!("error: invalid --seed '{}'", args[i]);
                        return 1;
                    }
                }
            }
            "--min-pass" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --min-pass requires a float in [0, 1]");
                    return 1;
                }
                match args[i].parse::<f64>() {
                    Ok(v) if (0.0..=1.0).contains(&v) => cfg.min_pass_rate = v,
                    _ => {
                        eprintln!("error: --min-pass must be in [0.0, 1.0]");
                        return 1;
                    }
                }
            }
            "--max-abort" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --max-abort requires a float in [0, 1]");
                    return 1;
                }
                match args[i].parse::<f64>() {
                    Ok(v) if (0.0..=1.0).contains(&v) => cfg.max_abort_rate = v,
                    _ => {
                        eprintln!("error: --max-abort must be in [0.0, 1.0]");
                        return 1;
                    }
                }
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'", format);
                    return 1;
                }
            }
            "-h" | "--help" => {
                print_usage();
                return 0;
            }
            other => {
                eprintln!("error: unknown sweep argument '{}'", other);
                return 1;
            }
        }
        i += 1;
    }

    let rep = run_sweep(&program::reference(), Tissue::stump(), cfg);
    let robust = matches!(rep.verdict, EnvelopeVerdict::Robust { .. });

    if format == "json" {
        let sens_json: Vec<String> = rep
            .sensitivities
            .iter()
            .take(6)
            .map(|s| {
                format!(
                    "{{\"parameter\": \"{}\", \"corr_failure\": {:.4}, \"corr_genomic_instability\": {:.4}, \"corr_total_days\": {:.4}}}",
                    s.parameter, s.corr_failure, s.corr_genomic_instability, s.corr_total_days
                )
            })
            .collect();
        println!(
            "{{\"samples\": {}, \"uncertainty\": {:.3}, \"seed\": {}, \"pass_rate\": {:.4}, \"abort_rate\": {:.4}, \"complete\": {}, \"goodharted\": {}, \"stalled\": {}, \"blocked\": {}, \"aborted\": {}, \"robust\": {}, \"verdict\": \"{}\", \"top_sensitivities\": [{}]}}",
            rep.outcomes.total(),
            rep.config.uncertainty,
            rep.config.seed,
            rep.pass_rate,
            rep.abort_rate,
            rep.outcomes.complete,
            rep.outcomes.goodharted,
            rep.outcomes.stalled,
            rep.outcomes.blocked,
            rep.outcomes.aborted,
            robust,
            json_escape(&format!("{:?}", rep.verdict)),
            sens_json.join(", ")
        );
    } else {
        println!(
            "=== LHS Safety-Envelope Sweep (n={}, uncertainty=+/-{:.0}%, seed={}) ===",
            rep.outcomes.total(),
            rep.config.uncertainty * 100.0,
            rep.config.seed
        );
        println!(
            "outcomes: complete={} ({:.1}%) | goodharted={} | stalled={} | blocked={} | aborted={} ({:.1}%)",
            rep.outcomes.complete,
            rep.pass_rate * 100.0,
            rep.outcomes.goodharted,
            rep.outcomes.stalled,
            rep.outcomes.blocked,
            rep.outcomes.aborted,
            rep.abort_rate * 100.0
        );
        if let Some((p10, p50, p90)) = rep.completed_days_quantiles {
            println!("completed duration (days): p10={} p50={} p90={}", p10, p50, p90);
        }
        let (g10, g50, g90) = rep.genomic_instability_quantiles;
        println!(
            "genomic instability quantiles: p10={:.3} p50={:.3} p90={:.3}",
            g10, g50, g90
        );
        println!("\ntop sensitivity drivers (Spearman rho):");
        println!("  {:<28} {:>9} {:>10} {:>9}", "parameter", "r_fail", "r_g_inst", "r_days");
        for s in rep.sensitivities.iter().take(6) {
            println!(
                "  {:<28} {:>+9.3} {:>+10.3} {:>+9.3}",
                s.parameter, s.corr_failure, s.corr_genomic_instability, s.corr_total_days
            );
        }
        if !rep.failure_breakdown.is_empty() {
            println!("\nfailure breakdown:");
            for (k, v) in &rep.failure_breakdown {
                println!("  - {:>4}x {}", v, k);
            }
        }
        println!("\nverdict: {:?}", rep.verdict);
    }

    if robust {
        0
    } else {
        2
    }
}

fn cmd_gaps(args: &[String]) -> i32 {
    let mut stage_filter: Option<u8> = None;
    let mut blockers_only = false;
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--stage" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --stage requires an integer 0..=6");
                    return 1;
                }
                match args[i].parse::<u8>() {
                    Ok(v) if v <= 6 => stage_filter = Some(v),
                    _ => {
                        eprintln!("error: --stage must be an integer 0..=6");
                        return 1;
                    }
                }
            }
            "--blockers-only" => blockers_only = true,
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'", format);
                    return 1;
                }
            }
            "-h" | "--help" => {
                print_usage();
                return 0;
            }
            other => {
                eprintln!("error: unknown gaps argument '{}'", other);
                return 1;
            }
        }
        i += 1;
    }

    let entries: Vec<_> = CROSS_SPECIES_LEDGER
        .iter()
        .filter(|g| stage_filter.map_or(true, |st| g.stage == st))
        .filter(|g| !blockers_only || g.adult_human.is_adult_human_blocker())
        .collect();

    if format == "json" {
        println!("{{");
        println!("  \"total_entries\": {},", entries.len());
        println!("  \"adult_human_blockers\": {},", adult_human_blockers().len());
        println!("  \"entries\": [");
        for (idx, g) in entries.iter().enumerate() {
            let comma = if idx + 1 < entries.len() { "," } else { "" };
            let vers: Vec<String> = g
                .verifiers
                .iter()
                .map(|v| format!("\"{}\"", json_escape(v)))
                .collect();
            println!(
                "    {{\"id\": \"{}\", \"stage\": {}, \"capability\": \"{}\", \"axolotl\": \"{}\", \"acomys\": \"{}\", \"mus\": \"{}\", \"adult_human\": \"{}\", \"blocker\": {}, \"citations\": \"{}\", \"verifiers\": [{}], \"goodhart_risk\": \"{}\", \"milestone\": \"{}\"}}{}",
                g.id,
                g.stage,
                json_escape(g.capability),
                g.axolotl.label(),
                g.acomys.label(),
                g.mus.label(),
                g.adult_human.label(),
                g.adult_human.is_adult_human_blocker(),
                json_escape(g.citations),
                vers.join(", "),
                json_escape(g.goodhart_risk),
                json_escape(g.falsifiable_milestone),
                comma
            );
        }
        println!("  ]");
        println!("}}");
    } else {
        println!(
            "=== Cross-Species Regenerative Gap Ledger (entries={}, adult-human blockers={}/{}) ===\n",
            entries.len(),
            adult_human_blockers().len(),
            CROSS_SPECIES_LEDGER.len()
        );
        println!(
            "{:<5} {:<44} {:<13} {:<13} {:<16} {:<16}",
            "stg", "capability", "axolotl", "acomys", "mus", "adult_human"
        );
        for g in &entries {
            let stg = if g.stage == 0 {
                "all".to_string()
            } else {
                g.stage.to_string()
            };
            println!(
                "{:<5} {:<44} {:<13} {:<13} {:<16} {:<16}",
                stg,
                g.capability,
                g.axolotl.label(),
                g.acomys.label(),
                g.mus.label(),
                g.adult_human.label()
            );
        }
    }
    0
}

fn panel_gene_set_upper() -> std::collections::BTreeSet<String> {
    let mut set = std::collections::BTreeSet::new();
    for panel in ALL_PANELS {
        for &g in panel.genes {
            set.insert(g.to_ascii_uppercase());
        }
    }
    for rel in MOUSE_ORTHOLOGS {
        match *rel {
            OrthologRelation::OneToOne { mouse, human }
            | OrthologRelation::DivergentWarning { mouse, human, .. } => {
                set.insert(mouse.to_ascii_uppercase());
                set.insert(human.to_ascii_uppercase());
            }
            OrthologRelation::FunctionalHomolog { mouse, human, .. } => {
                set.insert(human.to_ascii_uppercase());
                for &m in mouse {
                    set.insert(m.to_ascii_uppercase());
                }
            }
        }
    }
    set
}

fn cmd_mex_pseudobulk(args: &[String]) -> i32 {
    let mut mode = "whole".to_string();
    let mut out_scale = "log2-cpm".to_string();
    let mut panel_only = false;
    let mut out_path: Option<String> = None;
    let mut provenance_note = "10x_mex_pseudobulk".to_string();
    let mut specs: Vec<String> = Vec::new();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--mode" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --mode requires 'whole' or 'compartments'");
                    return 1;
                }
                mode = args[i].to_ascii_lowercase();
            }
            "--scale" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --scale requires 'raw-counts' or 'log2-cpm'");
                    return 1;
                }
                out_scale = args[i].to_ascii_lowercase();
            }
            "--panel-only" => panel_only = true,
            "--out" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --out requires a file path");
                    return 1;
                }
                out_path = Some(args[i].clone());
            }
            "--note" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --note requires a string");
                    return 1;
                }
                provenance_note = args[i].clone();
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown mex-pseudobulk flag '{}'", other);
                return 1;
            }
            spec => specs.push(spec.to_string()),
        }
        i += 1;
    }

    let out_file = match out_path {
        Some(p) => p,
        None => {
            eprintln!("error: --out <path> is required");
            return 1;
        }
    };
    if specs.is_empty() {
        eprintln!("error: provide one or more input specs");
        return 1;
    }

    let keep_set = panel_gene_set_upper();
    let mut out = String::new();
    out.push_str(&format!("# PROVENANCE: {}\n", provenance_note));
    out.push_str(&format!("# Scale: {} (computed over exact genome-wide library UMI sums)\n", out_scale));

    if mode == "whole" {
        // Each spec: name|genes.tsv|matrix.mtx
        let mut names = Vec::new();
        let mut results = Vec::new();
        for s in &specs {
            let parts: Vec<&str> = s.split('|').collect();
            if parts.len() != 3 {
                eprintln!("error: whole-mode spec must be 'name|genes.tsv|matrix.mtx', got '{}'", s);
                return 1;
            }
            let res = match aggregate_mex_whole(std::path::Path::new(parts[1]), std::path::Path::new(parts[2])) {
                Ok(r) => r,
                Err(e) => {
                    eprintln!("mex error on '{}': {}", parts[0], e);
                    return 1;
                }
            };
            out.push_str(&format!(
                "# Sample {}: cells={}, total_umis={}\n",
                parts[0], res.total_cells, res.total_umis
            ));
            names.push(parts[0].to_string());
            results.push(res);
        }

        let mut all_genes: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
        for r in &results {
            for g in r.counts.keys() {
                if !panel_only || keep_set.contains(&g.to_ascii_uppercase()) {
                    all_genes.insert(g.clone());
                }
            }
        }

        out.push_str("gene");
        for n in &names {
            out.push('\t');
            out.push_str(n);
        }
        out.push('\n');

        for g in all_genes {
            out.push_str(&g);
            for r in &results {
                let cnt = r.counts.get(&g).copied().unwrap_or(0);
                out.push('\t');
                if out_scale == "raw-counts" {
                    out.push_str(&cnt.to_string());
                } else {
                    let cpm = if r.total_umis > 0 {
                        (cnt as f64 / r.total_umis as f64) * 1_000_000.0
                    } else {
                        0.0
                    };
                    let l2 = (cpm + 1.0).log2();
                    out.push_str(&format!("{:.4}", l2));
                }
            }
            out.push('\n');
        }
    } else if mode == "compartments" {
        // Spec: genes.tsv|matrix.mtx
        let parts: Vec<&str> = specs[0].split('|').collect();
        if parts.len() != 2 {
            eprintln!("error: compartments-mode spec must be 'genes.tsv|matrix.mtx', got '{}'", specs[0]);
            return 1;
        }
        let res = match aggregate_mex_compartments(std::path::Path::new(parts[0]), std::path::Path::new(parts[1])) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("mex error: {}", e);
                return 1;
            }
        };
        out.push_str(&format!("# Total cells in matrix: {}\n", res.total_cells));
        for &c in COMPARTMENTS {
            out.push_str(&format!(
                "# Compartment {}: cells={}, total_umis={}\n",
                c, res.compartment_cells[c], res.compartment_umis[c]
            ));
        }

        let mut all_genes: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
        for g in res.counts[COMPARTMENTS[0]].keys() {
            if !panel_only || keep_set.contains(&g.to_ascii_uppercase()) {
                all_genes.insert(g.clone());
            }
        }

        out.push_str("gene");
        for &c in COMPARTMENTS {
            out.push('\t');
            out.push_str(c);
        }
        out.push('\n');

        for g in all_genes {
            out.push_str(&g);
            for &c in COMPARTMENTS {
                let cnt = res.counts[c].get(&g).copied().unwrap_or(0);
                let tot = res.compartment_umis[c];
                out.push('\t');
                if out_scale == "raw-counts" {
                    out.push_str(&cnt.to_string());
                } else {
                    let cpm = if tot > 0 {
                        (cnt as f64 / tot as f64) * 1_000_000.0
                    } else {
                        0.0
                    };
                    let l2 = (cpm + 1.0).log2();
                    out.push_str(&format!("{:.4}", l2));
                }
            }
            out.push('\n');
        }
    } else {
        eprintln!("error: unsupported --mode '{}'; expected 'whole' or 'compartments'", mode);
        return 1;
    }

    if let Some(parent) = std::path::Path::new(&out_file).parent() {
        if !parent.as_os_str().is_empty() {
            let _ = fs::create_dir_all(parent);
        }
    }
    if let Err(e) = fs::write(&out_file, out) {
        eprintln!("error writing '{}': {}", out_file, e);
        return 1;
    }
    println!("wrote {}", out_file);
    0
}

fn cmd_calibrated_blastema(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing log2-cpm file path");
        print_usage();
        return 1;
    }
    let mut file_path: Option<String> = None;
    let mut species_str = "mouse".to_string();
    let mut baseline_name: Option<String> = None;
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--species" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --species requires 'human' or 'mouse'");
                    return 1;
                }
                species_str = args[i].clone();
            }
            "--baseline" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --baseline requires a sample name");
                    return 1;
                }
                baseline_name = Some(args[i].clone());
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            p => file_path = Some(p.to_string()),
        }
        i += 1;
    }
    let path = match file_path {
        Some(p) => p,
        None => {
            eprintln!("error: missing log2-cpm file path");
            return 1;
        }
    };
    let species = match Species::parse(&species_str) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("error: {}", e);
            return 1;
        }
    };
    let text = match fs::read_to_string(&path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("error reading '{}': {}", path, e);
            return 1;
        }
    };
    let mat = match parse_matrix(&text, CollisionPolicy::Max) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("parse error: {}", e);
            return 1;
        }
    };
    let mut mapped_cols = Vec::new();
    for col in &mat.samples {
        let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
        mapped_cols.push((col.name.clone(), mapped.genes));
    }
    let baseline_map = match baseline_name.as_ref() {
        Some(b) => match mapped_cols.iter().find(|(n, _)| n == b).map(|(_, g)| g.clone()) {
            Some(g) => Some(g),
            None => {
                eprintln!("error: baseline sample '{}' not found in matrix", b);
                return 1;
            }
        },
        None => None,
    };

    let mut any_failed = false;
    if format == "json" {
        println!("{{");
        println!(
            "  \"provenance\": {{\"mechanism\": \"{}\", \"quantification\": \"{}\", \"citation\": \"{}\"}},",
            CALIBRATED_PROVENANCE.mechanism.tag(),
            CALIBRATED_PROVENANCE.quantification.tag(),
            CALIBRATED_PROVENANCE.citation
        );
        println!("  \"samples\": [");
        for (idx, (name, genes)) in mapped_cols.iter().enumerate() {
            let aud = evaluate_calibrated_blastema(genes, baseline_map.as_ref());
            let pass = aud.verdict == CalibratedVerdict::Pass;
            if !pass {
                any_failed = true;
            }
            let comma = if idx + 1 < mapped_cols.len() { "," } else { "" };
            let hyp_json = match aud.max_hypoxia_delta {
                Some(d) => format!("{:.3}", d),
                None => "null".to_string(),
            };
            println!(
                "    {{\"sample\": \"{}\", \"core_mean\": {:.3}, \"cc_mean\": {:.3}, \"en1\": {:.3}, \"msx1\": {:.3}, \"prrx1\": {:.3}, \"max_hypoxia_delta\": {}, \"passed\": {}, \"verdict\": \"{}\"}}{}",
                json_escape(name),
                aud.blastema_core_mean,
                aud.cell_cycle_mean,
                aud.en1,
                aud.msx1,
                aud.prrx1,
                hyp_json,
                pass,
                json_escape(&format!("{:?}", aud.verdict)),
                comma
            );
        }
        println!("  ]");
        println!("}}");
    } else {
        println!(
            "{:<22} {:>6} {:>6} {:>6} {:>6} {:>6}  {}",
            "sample", "core", "cc", "en1", "msx1", "prrx1", "verdict"
        );
        for (name, genes) in &mapped_cols {
            let aud = evaluate_calibrated_blastema(genes, baseline_map.as_ref());
            if aud.verdict != CalibratedVerdict::Pass {
                any_failed = true;
            }
            println!(
                "{:<22} {:>6.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2}  {:?}",
                name, aud.blastema_core_mean, aud.cell_cycle_mean, aud.en1, aud.msx1, aud.prrx1, aud.verdict
            );
        }
    }

    if any_failed { 2 } else { 0 }
}

fn cmd_calibrated_wound(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing log2-cpm file path");
        return 1;
    }
    let mut file_path: Option<String> = None;
    let mut species_str = "mouse".to_string();
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--species" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --species requires 'human' or 'mouse'");
                    return 1;
                }
                species_str = args[i].clone();
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            p => file_path = Some(p.to_string()),
        }
        i += 1;
    }
    let path = match file_path { Some(p) => p, None => return 1 };
    let species = match Species::parse(&species_str) { Ok(s) => s, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let text = match fs::read_to_string(&path) { Ok(t) => t, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let mat = match parse_matrix(&text, CollisionPolicy::Max) { Ok(m) => m, Err(e) => { eprintln!("error: {}", e); return 1; } };

    let mut any_failed = false;
    if format == "json" {
        println!("{{");
        println!("  \"provenance\": {{\"mechanism\": \"{}\", \"quantification\": \"{}\", \"citation\": \"{}\"}},",
            CALIBRATED_WOUND_PROVENANCE.mechanism.tag(),
            CALIBRATED_WOUND_PROVENANCE.quantification.tag(),
            CALIBRATED_WOUND_PROVENANCE.citation);
        println!("  \"samples\": [");
        for (idx, col) in mat.samples.iter().enumerate() {
            let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
            let aud = evaluate_calibrated_permissive_wound(&mapped.genes);
            let pass = aud.verdict == CalibratedWoundVerdict::Pass;
            if !pass { any_failed = true; }
            let comma = if idx + 1 < mat.samples.len() { "," } else { "" };
            println!(
                "    {{\"sample\": \"{}\", \"tgfb3\": {:.3}, \"tgfb1\": {:.3}, \"krt17\": {:.3}, \"mrc1\": {:.3}, \"en1\": {:.3}, \"passed\": {}, \"verdict\": \"{}\"}}{}",
                json_escape(&col.name), aud.tgfb3, aud.tgfb1, aud.krt17, aud.mrc1, aud.en1, pass,
                json_escape(&format!("{:?}", aud.verdict)), comma
            );
        }
        println!("  ]\n}}");
    } else {
        println!("{:<26} {:>6} {:>6} {:>6} {:>6} {:>6}  {}", "sample", "tgfb3", "tgfb1", "krt17", "mrc1", "en1", "verdict");
        for col in &mat.samples {
            let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
            let aud = evaluate_calibrated_permissive_wound(&mapped.genes);
            if aud.verdict != CalibratedWoundVerdict::Pass { any_failed = true; }
            println!("{:<26} {:>6.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2}  {:?}",
                col.name, aud.tgfb3, aud.tgfb1, aud.krt17, aud.mrc1, aud.en1, aud.verdict);
        }
    }
    if any_failed { 2 } else { 0 }
}

fn cmd_calibrated_termination(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing log2-cpm file path");
        return 1;
    }
    let mut file_path: Option<String> = None;
    let mut species_str = "mouse".to_string();
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--species" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --species requires 'human' or 'mouse'");
                    return 1;
                }
                species_str = args[i].clone();
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            p => file_path = Some(p.to_string()),
        }
        i += 1;
    }
    let path = match file_path { Some(p) => p, None => return 1 };
    let species = match Species::parse(&species_str) { Ok(s) => s, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let text = match fs::read_to_string(&path) { Ok(t) => t, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let mat = match parse_matrix(&text, CollisionPolicy::Max) { Ok(m) => m, Err(e) => { eprintln!("error: {}", e); return 1; } };

    let mut any_failed = false;
    if format == "json" {
        println!("{{");
        println!("  \"provenance\": {{\"mechanism\": \"{}\", \"quantification\": \"{}\", \"citation\": \"{}\"}},",
            CALIBRATED_TERMINATION_PROVENANCE.mechanism.tag(),
            CALIBRATED_TERMINATION_PROVENANCE.quantification.tag(),
            CALIBRATED_TERMINATION_PROVENANCE.citation);
        println!("  \"samples\": [");
        for (idx, col) in mat.samples.iter().enumerate() {
            let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
            let aud = evaluate_calibrated_termination(&mapped.genes);
            let pass = aud.verdict == CalibratedTerminationVerdict::Pass;
            if !pass { any_failed = true; }
            let comma = if idx + 1 < mat.samples.len() { "," } else { "" };
            println!(
                "    {{\"sample\": \"{}\", \"cc_mean\": {:.3}, \"quiescence\": {:.3}, \"en1\": {:.3}, \"cdkn2a\": {:.3}, \"hoxa13\": {:.3}, \"passed\": {}, \"verdict\": \"{}\"}}{}",
                json_escape(&col.name), aud.cell_cycle_mean, aud.quiescence_mean, aud.en1, aud.cdkn2a, aud.hoxa13, pass,
                json_escape(&format!("{:?}", aud.verdict)), comma
            );
        }
        println!("  ]\n}}");
    } else {
        println!("{:<22} {:>6} {:>6} {:>6} {:>6} {:>6}  {}", "sample", "cc", "quies", "en1", "p16", "hox13", "verdict");
        for col in &mat.samples {
            let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
            let aud = evaluate_calibrated_termination(&mapped.genes);
            if aud.verdict != CalibratedTerminationVerdict::Pass { any_failed = true; }
            println!("{:<22} {:>6.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2}  {:?}",
                col.name, aud.cell_cycle_mean, aud.quiescence_mean, aud.en1, aud.cdkn2a, aud.hoxa13, aud.verdict);
        }
    }
    if any_failed { 2 } else { 0 }
}

fn cmd_calibrated_patterning(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing compartments log2-cpm file path");
        return 1;
    }
    let mut file_path: Option<String> = None;
    let mut species_str = "mouse".to_string();
    let mut age_str = "adult".to_string();
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--species" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --species requires 'human' or 'mouse'");
                    return 1;
                }
                species_str = args[i].clone();
            }
            "--age" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --age requires 'adult' or 'embryonic'");
                    return 1;
                }
                age_str = args[i].clone();
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            p => file_path = Some(p.to_string()),
        }
        i += 1;
    }
    let path = match file_path { Some(p) => p, None => return 1 };
    let species = match Species::parse(&species_str) { Ok(s) => s, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let age = match TissueAge::parse(&age_str) { Ok(a) => a, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let text = match fs::read_to_string(&path) { Ok(t) => t, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let mat = match parse_matrix(&text, CollisionPolicy::Max) { Ok(m) => m, Err(e) => { eprintln!("error: {}", e); return 1; } };

    let mut comps: BTreeMap<String, BTreeMap<String, f64>> = BTreeMap::new();
    for col in &mat.samples {
        let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
        comps.insert(col.name.to_ascii_lowercase(), mapped.genes);
    }
    let epi = match comps.get("epithelium") {
        Some(e) => e,
        None => { eprintln!("error: missing 'epithelium' compartment column"); return 1; }
    };
    let mes = match comps.get("mesenchyme") {
        Some(m) => m,
        None => { eprintln!("error: missing 'mesenchyme' compartment column"); return 1; }
    };
    let aud = evaluate_calibrated_patterning(epi, mes, age);
    let pass = aud.verdict == CalibratedPatterningVerdict::Pass;

    if format == "json" {
        println!("{{");
        println!("  \"provenance\": {{\"mechanism\": \"{}\", \"quantification\": \"{}\", \"citation\": \"{}\"}},",
            CALIBRATED_PATTERNING_PROVENANCE.mechanism.tag(),
            CALIBRATED_PATTERNING_PROVENANCE.quantification.tag(),
            CALIBRATED_PATTERNING_PROVENANCE.citation);
        println!("  \"age\": \"{:?}\", \"epi_shh\": {:.3}, \"mes_shh\": {:.3}, \"mes_ptch1\": {:.3}, \"mes_gli1\": {:.3}, \"mes_wnt5a\": {:.3}, \"mes_hoxa13\": {:.3}, \"mes_hoxd13\": {:.3}, \"passed\": {}, \"verdict\": \"{}\"",
            age, aud.epi_shh, aud.mes_shh, aud.mes_ptch1, aud.mes_gli1, aud.mes_wnt5a, aud.mes_hoxa13, aud.mes_hoxd13,
            pass, json_escape(&format!("{:?}", aud.verdict)));
        println!("}}");
    } else {
        println!("{:>7} {:>7} {:>6} {:>6} {:>6} {:>6} {:>6}  {}", "epi_shh", "mes_shh", "ptch1", "gli1", "wnt5a", "hoxa13", "hoxd13", "verdict");
        println!("{:>7.2} {:>7.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2}  {:?}",
            aud.epi_shh, aud.mes_shh, aud.mes_ptch1, aud.mes_gli1, aud.mes_wnt5a, aud.mes_hoxa13, aud.mes_hoxd13, aud.verdict);
    }
    if pass { 0 } else { 2 }
}

fn cmd_calibrated_maturation(args: &[String]) -> i32 {
    if args.is_empty() {
        eprintln!("error: missing log2-cpm file path");
        return 1;
    }
    let mut file_path: Option<String> = None;
    let mut axis_str: Option<String> = None;
    let mut species_str = "mouse".to_string();
    let mut age_str = "adult".to_string();
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--axis" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --axis requires 'androgen' or 'estrogen'");
                    return 1;
                }
                axis_str = Some(args[i].clone());
            }
            "--species" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --species requires 'human' or 'mouse'");
                    return 1;
                }
                species_str = args[i].clone();
            }
            "--age" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --age requires 'adult' or 'embryonic'");
                    return 1;
                }
                age_str = args[i].clone();
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            other if other.starts_with("--") => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
            p => file_path = Some(p.to_string()),
        }
        i += 1;
    }
    let path = match file_path { Some(p) => p, None => return 1 };
    let axis = match axis_str.as_deref().map(|s| s.to_ascii_lowercase()).as_deref() {
        Some("androgen") | Some("male") => HormonalAxis::Androgen,
        Some("estrogen") | Some("female") => HormonalAxis::Estrogen,
        Some(other) => { eprintln!("error: unsupported --axis '{}'; expected 'androgen' or 'estrogen'", other); return 1; }
        None => { eprintln!("error: --axis <androgen|estrogen> is required"); return 1; }
    };
    let species = match Species::parse(&species_str) { Ok(s) => s, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let age = match TissueAge::parse(&age_str) { Ok(a) => a, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let text = match fs::read_to_string(&path) { Ok(t) => t, Err(e) => { eprintln!("error: {}", e); return 1; } };
    let mat = match parse_matrix(&text, CollisionPolicy::Max) { Ok(m) => m, Err(e) => { eprintln!("error: {}", e); return 1; } };

    let mut any_failed = false;
    if format == "json" {
        println!("{{");
        println!("  \"provenance\": {{\"mechanism\": \"{}\", \"quantification\": \"{}\", \"citation\": \"{}\"}},",
            CALIBRATED_MATURATION_PROVENANCE.mechanism.tag(),
            CALIBRATED_MATURATION_PROVENANCE.quantification.tag(),
            CALIBRATED_MATURATION_PROVENANCE.citation);
        println!("  \"axis\": \"{:?}\", \"age\": \"{:?}\",", axis, age);
        println!("  \"samples\": [");
        for (idx, col) in mat.samples.iter().enumerate() {
            let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
            let aud = evaluate_calibrated_maturation(axis, &mapped.genes, age);
            let pass = aud.verdict == CalibratedMaturationVerdict::Pass;
            if !pass { any_failed = true; }
            let comma = if idx + 1 < mat.samples.len() { "," } else { "" };
            println!(
                "    {{\"sample\": \"{}\", \"ar\": {:.3}, \"srd5a2\": {:.3}, \"esr1\": {:.3}, \"mafb\": {:.3}, \"pgr\": {:.3}, \"cc\": {:.3}, \"passed\": {}, \"verdict\": \"{}\"}}{}",
                json_escape(&col.name), aud.ar, aud.srd5a2, aud.esr1, aud.mafb, aud.pgr, aud.cell_cycle_mean, pass,
                json_escape(&format!("{:?}", aud.verdict)), comma
            );
        }
        println!("  ]\n}}");
    } else {
        println!("{:<22} {:>6} {:>6} {:>6} {:>6} {:>6} {:>6}  {}", "sample", "ar", "5ar2", "esr1", "mafb", "pgr", "cc", "verdict");
        for col in &mat.samples {
            let mapped = map_to_human(species, &col.genes, CollisionPolicy::Max);
            let aud = evaluate_calibrated_maturation(axis, &mapped.genes, age);
            if aud.verdict != CalibratedMaturationVerdict::Pass { any_failed = true; }
            println!("{:<22} {:>6.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2} {:>6.2}  {:?}",
                col.name, aud.ar, aud.srd5a2, aud.esr1, aud.mafb, aud.pgr, aud.cell_cycle_mean, aud.verdict);
        }
    }
    if any_failed { 2 } else { 0 }
}

fn cmd_kinetics(args: &[String]) -> i32 {
    let mut root = ".".to_string();
    let mut format = "table".to_string();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--root" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --root requires a directory path");
                    return 1;
                }
                root = args[i].clone();
            }
            "--format" => {
                i += 1;
                if i >= args.len() {
                    eprintln!("error: --format requires 'table' or 'json'");
                    return 1;
                }
                format = args[i].to_ascii_lowercase();
                if format != "table" && format != "json" {
                    eprintln!("error: unsupported --format '{}'; expected 'table' or 'json'", format);
                    return 1;
                }
            }
            other => {
                eprintln!("error: unknown flag '{}'", other);
                return 1;
            }
        }
        i += 1;
    }

    let rates = match fit_empirical_geo_kinetics(std::path::Path::new(&root)) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("kinetics error: {}", e);
            return 1;
        }
    };
    let start = Tissue::stump();
    let sim = run(&program::reference(), start.clone());
    let report = audit_simulator_kinetics(&sim, &start, rates);
    let passed = report.verdict == KineticsVerdict::Pass;

    if format == "json" {
        println!("{{");
        println!(
            "  \"empirical_provenance\": {{\"mechanism\": \"{}\", \"quantification\": \"{}\", \"citation\": \"{}\"}},",
            report.empirical_provenance.mechanism.tag(),
            report.empirical_provenance.quantification.tag(),
            report.empirical_provenance.citation
        );
        println!(
            "  \"human_scaling_provenance\": {{\"mechanism\": \"{}\", \"quantification\": \"{}\", \"citation\": \"{}\"}},",
            report.human_scaling_provenance.mechanism.tag(),
            report.human_scaling_provenance.quantification.tag(),
            report.human_scaling_provenance.citation
        );
        println!("  \"passed\": {},", passed);
        println!("  \"empirical_rates\": [");
        for (idx, r) in report.empirical_rates.iter().enumerate() {
            let comma = if idx + 1 < report.empirical_rates.len() { "," } else { "" };
            println!(
                "    {{\"id\": \"{}\", \"stage\": {}, \"dataset\": \"{}\", \"metric\": \"{}\", \"t_start\": {:.1}, \"t_end\": {:.1}, \"val_start\": {:.4}, \"val_end\": {:.4}, \"slope_per_day\": {:.4}}}{}",
                r.id, r.stage, r.dataset, json_escape(r.metric), r.t_start_days, r.t_end_days, r.val_start, r.val_end, r.slope_per_day, comma
            );
        }
        println!("  ],");
        println!("  \"alignment_checks\": [");
        for (idx, c) in report.alignment_checks.iter().enumerate() {
            let comma = if idx + 1 < report.alignment_checks.len() { "," } else { "" };
            println!(
                "    {{\"id\": \"{}\", \"stage\": {}, \"observed_sim_delta\": {:.4}, \"expected_sign\": {}, \"passed\": {}, \"dataset\": \"{}\"}}{}",
                c.id, c.stage, c.observed_sim_delta, c.expected_sign, c.passed, c.dataset, comma
            );
        }
        println!("  ]");
        println!("}}");
    } else {
        println!("=== Empirical Mammalian Longitudinal Kinetics ([mammal] via real NCBI GEO) ===");
        println!(
            "{:<38} {:>3} {:<10} {:>11} {:>7} {:>7} {:>10}",
            "rate_id", "stg", "dataset", "window(d)", "start", "end", "slope/day"
        );
        for r in &report.empirical_rates {
            println!(
                "{:<38} {:>3} {:<10} {:>4.1}->{:<5.1} {:>7.2} {:>7.2} {:>+10.4}",
                r.id, r.stage, r.dataset, r.t_start_days, r.t_end_days, r.val_start, r.val_end, r.slope_per_day
            );
        }
        println!("\n=== Simulator-to-Empirical Trajectory Sign Alignment (R8) ===");
        println!("{:<40} {:>3} {:>9} {:>6}  {}", "check_id", "stg", "sim_delta", "status", "dataset");
        for c in &report.alignment_checks {
            println!(
                "{:<40} {:>3} {:>+9.3} {:>6}  {}",
                c.id,
                c.stage,
                c.observed_sim_delta,
                if c.passed { "PASS" } else { "FAIL" },
                c.dataset
            );
        }
        println!(
            "\nverdict: {:?} | empirical={} | adult_human_timescale={}",
            report.verdict,
            report.empirical_provenance.quantification.tag(),
            report.human_scaling_provenance.quantification.tag()
        );
    }

    if passed { 0 } else { 2 }
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let code = match args.first().map(String::as_str) {
        None | Some("simulate") => cmd_simulate(),
        Some("sweep") => cmd_sweep(&args[1..]),
        Some("audit") => cmd_audit(&args[1..]),
        Some("calibrated-wound") => cmd_calibrated_wound(&args[1..]),
        Some("calibrated-blastema") => cmd_calibrated_blastema(&args[1..]),
        Some("calibrated-patterning") => cmd_calibrated_patterning(&args[1..]),
        Some("calibrated-maturation") => cmd_calibrated_maturation(&args[1..]),
        Some("calibrated-termination") => cmd_calibrated_termination(&args[1..]),
        Some("spatial") => cmd_spatial(&args[1..]),
        Some("paracrine") => cmd_paracrine(&args[1..]),
        Some("gaps") => cmd_gaps(&args[1..]),
        Some("kinetics") => cmd_kinetics(&args[1..]),
        Some("mex-pseudobulk") => cmd_mex_pseudobulk(&args[1..]),
        Some("provenance") => cmd_provenance(),
        Some("-h") | Some("--help") | Some("help") => {
            print_usage();
            0
        }
        Some(other) => {
            eprintln!("error: unknown subcommand '{}'", other);
            print_usage();
            1
        }
    };
    process::exit(code);
}
