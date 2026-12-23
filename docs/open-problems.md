# Open problems

Ordered by how much of the program each one blocks.

1. **Scar suppression at an adult mammalian wound.** Blocks every later stage. Known modulators reduce scarring;
   none converts a wound to a regenerative one.
2. **Blastema induction.** Controlled, partial, reversible dedifferentiation of local cells in a living adult,
   without loss of lineage identity.
3. **Termination.** How a regenerate measures its own size and stops. This is also the safety case: the program
   is not acceptable without a proven off switch.
4. **Positional memory in adult human tissue.** Whether stump cells retain enough of their positional code to
   pattern a bud, or whether the pattern must be supplied.
5. **The human patterning map.** The genital tubercle program is characterised in the mouse; the human timing
   and dosage are not.
6. **Delivery.** Timed, local, sequenced delivery of several signals over weeks to months.
7. **Local hormonal maturation** without systemic effects.
8. **Gonads.** Germ cells from the patient's own stem cells; a separate program (see `spec.md`, Scope).

## How to contribute

- Replace a placeholder rate or threshold in `src/program.rs` with a measured quantity and cite the source in
  `docs/`.
- Split a stage when the biology shows it is two steps with a gate between them.
- Add an invariant, with a test that shows the executor aborts when it is violated.
- Tag every new biological claim with its evidence level.
