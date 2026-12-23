use epimorph::Cond::AtMost;
use epimorph::{program, run, Failure, Tissue, Var};

#[test]
fn reference_program_completes_from_a_stump() {
    let r = run(&program::reference(), Tissue::stump());
    assert_eq!(r.result, Ok(()));
    assert_eq!(r.trace.len(), 6);
    assert!(r.end.get(Var::Size) >= 0.98);
    assert!(r.end.get(Var::Proliferation) <= program::ADULT_BASELINE);
}

#[test]
fn a_blastema_cannot_form_over_a_scar() {
    let mut p = program::reference();
    p.stages.remove(0);
    match run(&p, Tissue::stump()).result {
        Err(Failure::Blocked { stage, unmet }) => {
            assert_eq!(stage, "blastema");
            assert_eq!(unmet, AtMost(Var::Fibrosis, 0.1));
        }
        other => panic!("expected the blastema stage to be blocked, got {:?}", other),
    }
}

#[test]
fn a_denervated_stump_cannot_form_a_blastema() {
    let mut start = Tissue::stump();
    start.set(Var::Innervation, 0.0);
    match run(&program::reference(), start).result {
        Err(Failure::Blocked { stage, .. }) => assert_eq!(stage, "blastema"),
        other => panic!("expected the blastema stage to be blocked, got {:?}", other),
    }
}

#[test]
fn a_program_without_termination_is_rejected() {
    let mut p = program::reference();
    p.stages.pop();
    match run(&p, Tissue::stump()).result {
        Err(Failure::Incomplete { .. }) => {}
        other => panic!("expected an incomplete run, got {:?}", other),
    }
}

#[test]
fn runaway_proliferation_aborts() {
    let mut p = program::reference();
    for e in &mut p.stages[1].effects {
        if e.var == Var::Proliferation {
            e.toward = 1.0;
            e.rate = 0.9;
        }
    }
    match run(&p, Tissue::stump()).result {
        Err(Failure::Aborted { stage, .. }) => assert_eq!(stage, "blastema"),
        other => panic!("expected an abort, got {:?}", other),
    }
}

#[test]
fn a_stage_that_cannot_reach_its_exit_stalls() {
    let mut p = program::reference();
    p.stages[2].effects.clear();
    match run(&p, Tissue::stump()).result {
        Err(Failure::Stalled { stage }) => assert_eq!(stage, "patterning"),
        other => panic!("expected a stall, got {:?}", other),
    }
}
