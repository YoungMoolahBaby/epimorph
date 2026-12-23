# Specification

The target sentence, clause by clause. Each requirement names the failure it rules out.

| Id | Requirement | Rules out |
|----|-------------|-----------|
| R1 | **In place.** The organ grows attached to the stump. | Organs built elsewhere and connected surgically, where nerve hookup limits sensation. |
| R2 | **Autologous.** Every cell derives from the patient. | Rejection and lifelong immunosuppression. |
| R3 | **Developmental.** Tissue arises by the embryonic sequence: bud, patterning, outgrowth, hormone-driven maturation. | Substitutes that lack some tissue types (erectile tissue, glans, urethra, specialised nerve endings). |
| R4 | **Genome-specified form.** Final size and structure are set by the patient's own positional and hormonal programs. | Arbitrary or externally imposed morphology. |
| R5 | **Integrated.** Sensory, autonomic and vascular supply are native and continuous with the body's. | A structurally correct organ without sensation or function. |
| R6 | **Terminating.** Growth signalling returns to adult baseline when the form is complete. | Overgrowth and malignancy. |
| R7 | **Abortable.** The process can be halted safely at any stage. | A one-way procedure with no recovery from a bad intermediate state. |
| R8 | **Goodhart-gated.** Every stage transition and completion claim must pass orthogonal holdout audits in addition to directly controlled proxies, and must reject biological mimics. | Marker cargo-culting: ulcers passing a low-fibrosis gate, sarcomas passing a blastema gate, flat-gradient overexpression passing patterning, edema passing size, or senescence passing termination. |
| R9 | **Evidence-typed.** Every biological claim, regulatory edge, parameter, and gene signature carries an explicit evidence tag (`[human]`, `[mammal]`, `[vertebrate]`, `[hypothesis]`) and source citation when measured. | Silent conflation of placeholder kinetics or cross-species extrapolation with validated human biology. |

## Scope

- The reference organ is the external genitalia of either sex. The stages are organ-agnostic; stage 3 (the
  patterning signals) and stage 5 (the hormone program) are the organ-specific parts.
- This repository focuses on the **molecular biology, gene regulatory networks (GRNs), bioinformatics
  verification, and Goodhart-resistant stage gating** required to specify and test the program computationally.
- Gonads are out of scope for the in-place route. Germ cells are set aside early in embryonic life and are not
  regenerated from local tissue; restoring them requires germ cells derived from the patient's stem cells
  (in vitro gametogenesis), which is a separate program.

## Non-goals

- Enhancement beyond the genome-specified form.
- Wet-lab or clinical protocols that could be attempted with present-day tools.
- Optimizing single-marker or uncoupled proxy scores without orthogonal biological validation.
