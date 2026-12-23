use std::env;
use std::fs;
use std::process;

use epimorph::matrix::{parse_matrix, CollisionPolicy};
use epimorph::normalize::{
    normalize_mapped_sample, panel_mean_log2fc, InputScale, CLASS_SATURATION_SPECS,
};
use epimorph::orthologs::{map_to_human, OrthologRelation, Species, MOUSE_ORTHOLOGS};
use epimorph::signature::{
    evaluate_stage_signature, ExpressionProfile, SignatureAudit, SignatureVerdict, StageGate,
    ALL_PANELS, FIBROSIS_EXCLUSION, HYPOXIA_NECROSIS_EXCLUSION, ONCOGENIC_EMT_EXCLUSION,
    PLURIPOTENCY_EXCLUSION,
};
use epimorph::{program, run, Evidence, Tissue, Var};

fn print_usage() {
    eprintln!(
        "\
epimorph — Goodhart-gated molecular GRN simulator & bioinformatics auditor

USAGE:
  epimorph [simulate]
  epimorph audit <file.tsv|csv> --stage <stage> [OPTIONS]
  epimorph provenance

AUDIT OPTIONS:
  --stage <wound|blastema|patterning|maturation-androgen|maturation-estrogen|termination>
  --species <human|mouse>            (default: human)
  --scale <pre-scaled|raw-counts|log2-cpm>  (default: pre-scaled)
  --library-size <N>                 (optional override for raw-counts mode)
  --baseline <sample_name>           (optional matched baseline column for log2FC readout)
  --format <table|json>              (default: table)

EXIT CODES:
  0  success (all audited samples passed)
  1  usage / parse / normalization error
  2  one or more audited samples rejected by Goodhart or exclusion gates"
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
        } => format!(
            "spatial_polarity={:?} < {:.2}",
            spatial_polarity, min_required
        ),
        SignatureVerdict::RejectedLowIdentity {
            panel,
            identity_score,
            min_required,
        } => format!("{}: {:.2} < {:.2}", panel, identity_score, min_required),
    }
}

struct SampleReport {
    name: String,
    audit: SignatureAudit,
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

    let collision_policy = CollisionPolicy::for_scale(scale);
    let matrix = match parse_matrix(&content, collision_policy) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("parse error: {}", e);
            return 1;
        }
    };

    // Map and normalize every sample first so optional --baseline can be referenced cleanly.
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
        if audit.verdict != SignatureVerdict::Pass {
            any_failed = true;
        }
        let fc = match (&norm.log2_cpm, &baseline_log2) {
            (Some(s), Some(b)) => panel_mean_log2fc(s, b, primary_panel.genes),
            _ => None,
        };
        reports.push(SampleReport {
            name,
            audit,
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
                verdict_label(&rep.audit.verdict),
                json_escape(&verdict_detail(&rep.audit.verdict)),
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
                verdict_label(&rep.audit.verdict),
                verdict_detail(&rep.audit.verdict)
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

    println!("\n3. Normalization Gene-Class Saturation Priors ({} classes)", CLASS_SATURATION_SPECS.len());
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

    println!("\n4. Cross-Species Ortholog Substitutions & Divergent Warnings");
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
    println!("\n5. Unproven Mechanism Debt ([hypothesis] mechanisms: {})", hyp_mechanisms.len());
    for item in hyp_mechanisms {
        println!("   - {}", item);
    }

    0
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let code = match args.first().map(String::as_str) {
        None | Some("simulate") => cmd_simulate(),
        Some("audit") => cmd_audit(&args[1..]),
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
