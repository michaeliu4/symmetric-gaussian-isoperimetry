# Symmetric Gaussian isoperimetry in prescribed dimension

Computational data, proofs of the numerical estimates, and verification programs for the paper [*Symmetric Gaussian isoperimetry in prescribed dimension*](https://doi.org/10.5281/zenodo.25380907).

The [contact table](contact-ledger.csv) lists all 284 rank and dimension pairs that remain after the first reductions. A dimension bound excludes 32. The other 252 divide into three groups. Every check applies to a region of parameters or an explicitly bounded list of cases.

| Part of the proof | Cases | Where to start |
|---|---:|---|
| Pressure and trace exclusions | 32 | [Dimension bounds](release/checks/cap/) |
| §12, ranks 9 through 13 | 153 | [Source table](release/checks/low/sources.csv) |
| §13, ranks 14 through 16 | 78 | [Source table](release/checks/high/sources.csv) |
| §14, ranks 16 and 17 in dimensions 28 through 48 | 21 | [Regression estimates](reports/regression16.md) |

## Run the checks

Use Python 3.12 with assertions enabled. From a fresh checkout, run

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B verify.py --last
```

The last command checks the table and runs both §14 calculations. [The spectral calculation](gap.py) verifies the odd spectral gap throughout the required pressure interval. [The iteration](iterate.py) bounds four quantities at the same hypothetical contact. After 35 steps the exterior estimate gives **y > 0.81195** and the dimension bound gives **y < 0.79184**. The decisions use rational arithmetic. The displayed decimals summarize the [gap check](gap.txt) and [each step](replay.txt).

Run `python3 -B verify.py` for additional checks, including the eight pressure windows, the 36 and 12 terminal comparisons for small pressure, the dimension bound, the trace correction, the ten-dimensional comparison and the initial domains in §13. This command does not regenerate every individual certificate. The analytical reductions and coverage arguments in the paper and its supporting notes are essential.

## Find a calculation

- [Verification index](VERIFIER-INDEX.md) maps the paper's sections to programs, inputs and expected results, including the outer phases and the ranges of small pressure.
- [Reproduction instructions](REPLAY.md) cover the additional software used in the original programs, file names and corrections.
- [Detailed checks](CHECKS.md) distinguish a fresh numerical replay from a comparison of recorded outputs. Use a separate writable copy when rerunning a driver that appends checkpoints.
- [Source notes](src/), [comparison reports](reports/), [replay files](replays/) and [verification code](release/checks/) retain the relative paths used by the calculations.

The 40 rows of the corrected trace calculation cover 36 distinct pairs. Earlier implementations and intermediate estimates are included to make the numerical work auditable. The current routes are identified by the `selected` column of the table. In particular, the 21 rows marked `regression16` use the two rational checks above. The earlier R294 calculations and their binary floating-point assumptions are retained only as historical comparisons.

The optional command `python3 -B tests.py` checks selected archived computations, including previous implementations. Passing any of these programs establishes the particular comparisons described in the index. The geometric arguments require separate mathematical verification.
