use epimorph::{program, run, Tissue, Var};

fn main() {
    let r = run(&program::reference(), Tissue::stump());

    println!("{:<18} {:>5}  {:>8} {:>8} {:>8} {:>8} {:>8} {:>8}",
        "stage", "steps", "fibrosis", "progen.", "pattern", "nerves", "size", "prolif.");
    for rec in &r.trace {
        let t = &rec.after;
        println!("{:<18} {:>5}  {:>8.2} {:>8.2} {:>8.2} {:>8.2} {:>8.2} {:>8.2}",
            rec.stage, rec.steps,
            t.get(Var::Fibrosis), t.get(Var::Progenitors), t.get(Var::Pattern),
            t.get(Var::Innervation), t.get(Var::Size), t.get(Var::Proliferation));
    }
    match r.result {
        Ok(()) => println!("complete"),
        Err(f) => {
            println!("failed: {:?}", f);
            std::process::exit(1);
        }
    }
}
