use epimorph::signature::{
    evaluate_stage_signature, ExpressionProfile, StageGate, FIBROSIS_EXCLUSION, HYPOXIA_NECROSIS_EXCLUSION,
    ONCOGENIC_EMT_EXCLUSION, PLURIPOTENCY_EXCLUSION,
};
use epimorph::{program, run, Tissue, Var};

fn main() {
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

    // Live bioinformatics Goodhart check: sarcoma profile with full panel coverage.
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
        Ok(()) => println!("status: complete ({} simulated days; all holdout audits passed)", r.total_days),
        Err(f) => {
            println!("status: failed: {:?}", f);
            std::process::exit(1);
        }
    }
}
