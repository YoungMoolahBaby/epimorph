# epimorph

A specification of in-place organ regeneration, written as a staged program with explicit gates, plus a toy
simulator that executes it.

**Status: speculative.** No part of this can be performed on a human today. Nothing here is medical advice or a
laboratory protocol. The repository exists to state the target precisely, so that each missing capability has a
name, an entry condition and an exit condition.

## The target

> Regrow the organ in place, from the patient's own cells, by re-running the developmental program that built it
> originally, to the adult form the genome specifies, connected to the patient's own nerves and blood supply, and
> then stop.

The technical name is *controlled, scar-free epimorphic regeneration*. The reference organ is the external
genitalia, because the embryonic patterning of the genital tubercle is comparatively well mapped and the
structure shares much of its program with the distal limb, the best-studied regenerating structure in
vertebrates.

`docs/spec.md` turns that sentence into numbered requirements. `docs/stages.md` describes the six stages.
`docs/open-problems.md` lists what is missing.

## The program

| # | Stage | Exit condition |
|---|-------|----------------|
| 1 | Permissive wound | Fibrosis suppressed; a signalling wound epidermis is present |
| 2 | Blastema | A nerve-supported bud of lineage-restricted progenitors has formed |
| 3 | Patterning | The bud carries the correct positional identity |
| 4 | Outgrowth | Tissue has grown out with nerves and vessels growing in alongside |
| 5 | Maturation | Hormone-driven growth to adult size and tissue composition |
| 6 | Termination | Proliferation and progenitor fraction are back at adult baseline |

A stage may not start until the previous stage's exit condition holds. Safety invariants are checked on every
step, in every stage.

## The code

A dependency-free Rust crate.

- `src/lib.rs`: the tissue state, conditions, stages, and the gated executor.
- `src/program.rs`: the reference six-stage program as data.
- `src/main.rs`: runs the reference program and prints the trace.
- `tests/program.rs`: the properties the program must have (order is enforced, a denervated stump cannot form a
  blastema, a program without termination is rejected, runaway proliferation aborts).

```bash
cargo run
```

```bash
cargo test
```

The state variables are dimensionless fractions and every rate is a placeholder. The simulator checks the
*logic* of the program (ordering, gates, invariants), not biology. Replacing a placeholder with a measured
quantity is the intended way to contribute.

## Evidence tags

Every biological claim in `docs/` carries one of:

- `[human]` observed in humans
- `[mammal]` shown in a non-human mammal
- `[vertebrate]` shown in amphibians or fish
- `[hypothesis]` not demonstrated

## License

MIT.
