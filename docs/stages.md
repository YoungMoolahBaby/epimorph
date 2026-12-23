# Stages

Each stage lists its goal, what is known, and its exit condition. Evidence tags are defined in the README.

## 1. Permissive wound

**Goal.** Prevent the fibrotic scar that ends regeneration in mammals, and establish a wound epidermis that
signals to the tissue beneath it.

- Salamanders close an amputation with a thin signalling epidermis instead of a scar; suturing full skin over the
  stump blocks regeneration. `[vertebrate]`
- Spiny mice (*Acomys*) shed and regrow skin with hair follicles and little scarring. `[mammal]`
- Fingertip regrowth in children occurs when the wound is left open and fails when it is closed with a skin
  flap. `[human]`

**Exit.** Fibrosis below threshold.

## 2. Blastema

**Goal.** Form a bud of proliferating, lineage-restricted progenitor cells at the stump.

- Blastema cells keep their tissue of origin: muscle makes muscle, connective tissue makes connective tissue.
  They are not fully pluripotent. `[vertebrate]`
- Blastema growth requires nerve supply; a denervated limb stump does not regenerate. `[vertebrate]`
- Deer regrow antlers each year from a population of blastema-like progenitors. `[mammal]`
- Mouse digit tips regenerate from a blastema, dependent on Wnt signalling in the nail bed. `[mammal]`
- Brief, cyclic expression of reprogramming factors rejuvenates cells without erasing identity; continuous
  expression produces teratomas. `[mammal]`
- Inducing a blastema at a non-regenerating mammalian site. `[hypothesis]`

**Entry.** Stage 1 exit, and a minimum nerve supply at the stump.
**Exit.** Progenitor fraction above threshold.

## 3. Patterning

**Goal.** Give the bud the positional identity of the missing structure.

- The genital tubercle requires Sonic hedgehog from the urethral epithelium for outgrowth; without it the
  external genitalia do not form. `[mammal]`
- HOXA13 and HOXD13 are required; the same genes specify the distal limb. HOXA13 mutations cause combined hand,
  foot and genital malformations. `[mammal]` `[human]`
- Wnt/beta-catenin and FGF signalling act with Shh in the outgrowth. `[mammal]`
- Adult fibroblasts retain a HOX expression pattern that reflects their body position. `[human]`
- Stump tissue that still carries its positional code can pattern a blastema without external instruction, as
  in the salamander. In a mammal this is unproven, and externally delivered signals may be needed. `[hypothesis]`

**Exit.** Pattern fidelity above threshold.

## 4. Outgrowth

**Goal.** Grow the patterned bud into the juvenile structure, with nerves and vessels extending as it grows.

- In regenerating limbs, nerves and vessels grow into the blastema as it extends, and the regenerate is
  innervated without surgery. `[vertebrate]`
- A wearable bioreactor delivering a five-drug cocktail for 24 hours triggered months of hindlimb regrowth in
  adult frogs, which do not normally regenerate limbs. `[vertebrate]`

**Exit.** Juvenile size reached; innervation above threshold.

## 5. Maturation

**Goal.** Grow from juvenile to adult form under hormonal control.

- Masculinisation of the genital tubercle depends on androgen signalling during a defined developmental window,
  and adult size is reached under pubertal androgens. `[human]`
- Engineered erectile tissue seeded with autologous cells restored function in rabbits. `[mammal]`
- Replaying a local hormonal growth phase in adult regenerated tissue. `[hypothesis]`

**Exit.** Adult size reached.

## 6. Termination

**Goal.** Return proliferation and progenitor fraction to adult baseline.

- Regenerating limbs stop at the correct size; the mechanism is not fully understood. `[vertebrate]`
- The pathways used in stages 2 to 4 (Wnt, Shh, FGF, reprogramming factors) are oncogenic when active
  without limit. `[human]`

**Exit.** Proliferation and progenitor fraction at baseline, with size and innervation retained.

## Invariants (all stages)

- Proliferation never exceeds the safety ceiling.
- Any violation aborts the program (R7).
