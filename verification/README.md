# Reproducing the checks

[Overview](../README.md) · [Proof](../science/scalar-lift.md) · [Solver interface](../code/README.md)

From the repository root, in an environment with Python 3.12, run

```bash
python3 -m pip install numpy==2.3.5 sympy==1.14.0 scipy==1.17.0
python3 verification/run_all.py
```

These versions were tested together. The [runner](run_all.py) invokes each component in a separate interpreter with assertions enabled. The checks use no downloads, random samples or external data after installation.

## Expected observations

| Component | Check | Expected result |
|---|---|---|
| [Square realization](verify_square.py) | Joint projectors applied to the two-pair state | All 144 probabilities equal 0 or 1/8 |
| Same script | Invert every legal histogram through eight clicks | The four original counts are recovered |
| Same script | Enumerate all nine-cell parity masks, separately for the two total parities | 512 masks, 16 label tables each, two completions per observed legal pair |
| [Signed correction](verify_tilt.py) | Two shots with replacement probability 1/2 | 160 label tables, 363,904 joint atoms and nine exact projections |
| [Independent loss](verify_loss.py) | Enumerate all 15,625 deterministic five-symbol strategies, check the loss score and solve nine local distance programs | Minimum summed loss one for odd batches, predictions within 1e-7 |
| Same script | Conditional count law, clean parity encodings and wraparound events | TV 3/16, 24 bijections per side, exact common components for moduli 2 and 4 |
| [Six unit tests](../code/test_residue.py) | Integer lattices, streaming, local optimization, singular cases and invalid support | All pass |
| [Counter solver](../code/residue.py) | Modulus, index and limiting distance by remainder | Values below within absolute error 1e-9 |

```text
ideal         M = 2    index = 1    gaps = 0, 1/9
shared        M = 2    index = 2    gaps = 1/18, 1/18
independent   M = 1    index = 1    gap  = 0
```

The solver calls the ideal case `none` and prints decimal values. It uses integer Smith and Hermite forms for the groups and floating-point linear programming for the distances. The tests also use a three-party GHZ example whose four deterministic parity constraints are incompatible on odd batches. The [analytical square argument](../science/magic-square.md) derives its fractions independently of this solver.

## What the finite checks measure

The Pauli calculation uses exactly representable dyadic entries. The two-shot calculation uses integer masses. It compares a signed joint law against direct two-shot word enumeration before removing its negative part. The largest negative mass among the conditional tables is 9,503,481 / 15,625,000. Thus the clipping step is consequential at small sizes. The test checks its exact change in half the sum of absolute differences. It does not claim zero error for the resulting positive model.

The [loss check](verify_loss.py) propagates legal word pairs through two absorbing detectors shot by shot. Its linear program uses all 225 context and output probabilities. It optimizes over unrestricted local assignments independently of the coupling in the [loss theorem](../science/independent-loss.md). With symmetric one-shot efficiency 0.83 and no replacements the numerical distance is 0.013833333. At efficiency 0.80 it falls to zero. Forcing the sets of incomplete rows and columns to be independent in a hidden table would predict at least 0.017777778 at that second point. The exact flag law only constrains each observed pair. At three shots, efficiencies 0.98 and 0.965 and replacement probability 0.011, the five-symbol distance is approximately 0.047228443.

A separate one-shot calculation at Alice efficiency 0.85 and perfect Bob gives distance 0.061111111. Folding Alice's miss into word 000 lowers the distance to 0.036111111. This tests a particular four-output receiver.

The conditional check demonstrates the error of treating one exclusive click as if it gave exact independence. The finite encoding check enumerates maps from four clean parity words. The [four-symbol converse](../science/detector-memory.md#all-four-symbols-are-already-occupied) must additionally handle maps using all histogram counts. The wraparound events test the shared masses used in the proof, without approximating the whole local polytope of large histograms.

The checks cannot prove a uniform tail estimate, convergence for arbitrary boxes, optimal memory, or exact finite-size locality. See the [signed correction](../science/tilt.md) for the tail bound and the [simultaneous lift](../science/scalar-lift.md) for the general rate.
