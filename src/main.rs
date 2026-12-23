use epimorph::signature::{evaluate_stage_signature, ExpressionProfile, StageGate};
use epimorph::{program, run, Tissue, Var};

fn main() {
    let p = program::reference();
    let r = run(&p, Tissue::stump());

    println!(
        "{:<18} {:>4} {:>5}  {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>5} {:>6}",
        "stage", "days", "total", "fibr", "w.epi", "blast", "polar", "vasc", "nerv", "size", "prol", "sasp", "g.inst"
    );
    for rec in &r.trace {
        let t = &rec.after;
        println!(
            "{:<18} {:>4} {:>5}  {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>5.2} {:>6.3}",
            rec.stage,
            rec.days,
            rec.cumulative_days,
            t.get(Var::Fibrosis),
            t.get(Var::WoundEpidermis),
            t.get(Var::Blastema),
            t.get(Var::PositionalPolarity),
            t.get(Var::VascularPerfusion),
            t.get(Var::Innervation),
            t.get(Var::Size),
            t.get(Var::Proliferation),
            t.get(Var::SenescenceSasp),
            t.get(Var::GenomicInstability),
        );
    }

    let ev = r.evidence;
    println!(
        "\nprovenance audit (R9): total={} | [human]={} [mammal]={} [vertebrate]={} [hypothesis]={}",
        ev.total(),
        ev.human,
        ev.mammal,
        ev.vertebrate,
        ev.hypothesis
    );

    // Quick bioinformatics Goodhart demonstration: a cell-cycle-driven tumor transcriptome
    // achieves a high naive blastema score but is caught by cell-cycle regression.
    let sarcoma_mimic = ExpressionProfile::new().with_genes(&[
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
        ("MYC", 0.85),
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
