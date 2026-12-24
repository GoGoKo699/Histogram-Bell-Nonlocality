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

The checks cannot prove a uniform tail estimate, convergence for arbitrary boxes, optimal memory, or exact finite-size locality. See the [signed correction](../science/tilt.md) for the tail bound and the [simultaneous lift](../science/scalar-lift.md) for the general rate.
