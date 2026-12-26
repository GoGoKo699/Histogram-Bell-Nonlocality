# Thirty milestones for histogram Bell tests

[Overview](../README.md) · [Reading bridge](BELL_BRIDGE.md) · [Source review](https://arxiv.org/abs/1303.2849v3)

The first twelve targets build the language of Bell tests, counts and fluctuation models. The remaining eighteen follow the two lifts, the finite computation and the detector predictions. The extra space for the second phase lets each step from integer constraints to a physical simulation have its own purpose. The map tracks conceptual dependencies. The linked proofs supply the estimates.

## Background and preliminaries

### M01 · What is one input?

Separate a laboratory’s choice from the tuple of settings seen by the referee. Start with one shot and identify the observed context. [Experiment](../science/model.md)

### M02 · What does a quantum box supply?

Use a state and one local measurement per chosen setting to obtain a joint law. Build on M01. The Born rule ties probabilities to a common physical realization. [Proof](../science/scalar-lift.md)

### M03 · What is the classical alternative?

Build one deterministic response table and randomize it before settings arrive. Build on M01. Shared randomness permits arbitrary dependence across entries. [Experiment](../science/model.md)

### M04 · How does a score separate models?

Bound the change of a unit-interval score by total variation. Build on M03. A single score can witness a gap in a probability law. [Experiment](../science/model.md)

### M05 · Why minimize the worst context?

Use a single mixture for every setting tuple and interpret the finite minimax formula. Build on M03, M04. Several good pairwise fits may be mutually incompatible. [Experiment](../science/model.md)

### M06 · What does batching lose?

Construct two shot records with different pairing and identical local histograms. Build on M01, M02. Independence of shots determines the remaining observable law. [Experiment](../science/model.md)

### M07 · How are counts streamed?

Replace one local outcome with a zero step and restore its count from the total. Build on M06. Local processing is the bridge to modular counters. [Solver](../code/README.md)

### M08 · What is a support lattice?

Generate all integer differences from one supported step and distinguish their real span. Build on M07. Feasible counts occupy one translate but may have holes. [Proof](../science/scalar-lift.md)

### M09 · What is common to all quantum fluctuations?

Obtain the real covariance matrix from centered projectors on the same state. Build on M02, M08. Incompatible settings can have compatible second moments. [Proof](../science/scalar-lift.md)

### M10 · Why is a Gaussian insufficient?

Compare the parity of an integer sum to the information in its scaled weak limit. Build on M06, M09. Exact counts constrain classical explanations beyond second moments. [Square](../science/magic-square.md)

### M11 · Which integer constraints survive projection?

Distinguish a full-rank subgroup from the whole lattice by its index. Build on M08. A finite quotient can encode a missing class of reports. [Proof](../science/scalar-lift.md)

### M12 · What must a simulation achieve?

Combine a common fluctuation, simultaneous integer consistency and the worst-context metric. Build on M05, M10, M11. This is the full problem a counting rule has to solve. [Experiment](../science/model.md)

## Narrative and innovation

### M13 · How are the equations coupled?

Intersect inverse images of the context lattices to obtain H and its projections. Build on M08, M11. The same integer entries recur in several measurement choices. [Proof](../science/scalar-lift.md)

### M14 · Why are the projected indices finite?

Show that each projected Gaussian fills the entire real fluctuation space of its context. Build on M09, M13. This excludes a loss of real directions even under singular global covariance. [Proof](../science/scalar-lift.md)

### M15 · What determines the modulus?

Extract the torsion exponents for individual projections and simultaneous constraints. Build on M11, M14. Smith form turns support data into a finite counter design. [Solver](../code/README.md)

### M16 · Why check subsets of contexts?

Identify the contexts in which one deterministic residue table is supported. Build on M03, M15. A competing classical strategy may sacrifice some contexts. [Proof](../science/scalar-lift.md)

### M17 · How is a table lifted?

Use real feasibility and modular compatibility to solve the stacked integer equations. Build on M15, M16. Matching a class is weaker than reproducing every residue. [Proof](../science/scalar-lift.md)

### M18 · Why center the lift?

Move by a full lattice of homogeneous solutions to within bounded distance of the mean. Build on M17. The same displacement becomes small on the fluctuation scale. [Proof](../science/scalar-lift.md)

### M19 · How do local probabilities enter?

Apply Stirling’s formula to the positive joint categories and sum the absolute errors. Build on M08, M09. A pointwise expansion must control the whole distribution. [Proof](../science/scalar-lift.md)

### M20 · Which rounding respects a projection?

Extend lifts of a basis by an integer kernel basis and track the volume factor. Build on M11, M19. Lattice index fixes the normalization of a conditional density. [Proof](../science/scalar-lift.md)

### M21 · How can one rounding serve every setting?

Add a uniform shift in each projection kernel and integrate out one shift at a time. Build on M14, M18, M20. The proof works without a joint density on the entire table space. [Proof](../science/scalar-lift.md)

### M22 · Where is the optimal distance recovered?

Compare overlap class by class, then mix the lifted deterministic tables. Build on M05, M21. One physical local model is compared with every context at once. [Proof](../science/scalar-lift.md)

### M23 · Why are the limits periodic?

Follow the random walk obtained by subtracting one supported step modulo the counter size. Build on M15, M22. The translated uniform laws depend on the batch remainder. [Proof](../science/scalar-lift.md)

### M24 · How is the limit computed?

Average over global lattice translations and solve the finite overlap program. Build on M05, M23. Symmetry reduces offline enumeration while the detector streams counts. [Solver](../code/README.md)

### M25 · When does the entire gap vanish?

Extend each supported event to a compatible signed integer table and test the converse. Build on M17, M23. The same condition explains bipartite binary decay. [Criterion](../science/interpretation.md)

### M26 · How does the square expose parity?

Derive the nine Pauli correlations, invert word counts and count the unavoidable odd defect. Build on M02, M10, M22. A one-cell defect gives the optimal asymptotic gap. [Square](../science/magic-square.md)

### M27 · Why can equal efficiencies disagree?

Use a bound allowing setting-dependent local click totals and contrast independent flags. Build on M05, M26. Shared loss preserves a common random batch size. Relate counting each miss to the detection loophole in VII.B.1 of the [review](https://arxiv.org/pdf/1303.2849v3). [Square](../science/magic-square.md)

### M28 · What happens near a support change?

Convert independent replacements into parity flips and couple the nine mismatch bits. Build on M19, M23, M26. Changing noise with batch size requires a separate estimate. Explain how canceling the unseen line corrections sharpens that estimate. [Noise](../science/replacements.md) · [Correction](../science/tilt.md)

### M29 · Where does a missed word hide a discrepancy?

Construct the score for incomplete lines and the matching distribution of potential row and column flags. Build on M04, M19, M27, M28. Explain why one exclusive click makes a parity fair yet shifts a conditional count, and how the binomial width controls that error. [Loss law](../science/independent-loss.md)

### M30 · What can a finite detector certify?

Use a score saturating the full distance to explain why four reports are exhausted by clean parities. Build on M05, M12, M24, M25, M29. Contrast an absorbing fifth state with every fixed modulus under rare loss. Reconcile this with the fixed-law theorem and its boundary for nonsignaling boxes. Separate a persistent gap from exact finite membership. [Detector memory](../science/detector-memory.md) · [Criterion](../science/interpretation.md)
