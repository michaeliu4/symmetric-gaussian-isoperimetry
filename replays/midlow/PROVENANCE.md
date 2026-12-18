# Pinned reads and replay adapters

All remote text was fetched from `the archived sources`, reference `base-edition`, directory `src/`.

Returned Git blob SHAs (local text copies may normalize the final newline):

| Filename | Remote Git blob SHA |
|---|---|
| S98zzzp.md | ec64f2f0151e0ecde123471535ca4e5baae4985d |
| R216.md | 77c4ff1616671917642a30fce340fde2942faf66 |
| S98zr.md | 704f8afb7f1e6f5ded8eb513723a4703d0a67487 |
| R309.md | f20751919656cb49b50cd57577f31352e624000c |
| S98zzzb-WORKING-CENTERED-FRAME-SCALAR-REDUCTION.md | def9826e220a33c0c13f45d3dd3cd88dfb519979 |
| V206.md | 19ff47e08fc2b101297ea126b78d4a11c02057e1 |
| T213.md | 894e028a3f0f85023d47761f8bf3cbe0f3ad325d |
| V204.md | 2f16b7c3bc3cb8571b44c91f6b2fbbbb5ae77c47 |
| V202.md | f4c6aea7c6591ada6ae9805e5e612d5de77e2bf1 |
| V233.md | 9cc34ac86f7ff802284bb3f85e1cdc65b3b77191 |
| V197-N21-POLAR-SCHUR.md | 17aa70078344da6c6a489a4eee89ddb5ac9fa085 |
| S98zo-CUBIC-ODD-GRADIENT-CANCELLATION.md | 794b18ebb873dae0ea53e4b57f52b2c03510bf29 |
| S98zzzq.md | 6bb3c6353b8473bb8faa13eb990554cb457c7891 |

The actual basenames `S98zzzb.md` and `V197.md` return 404; the longer names above resolve their content. `R231.py`, `G284.py`, and the cited `G285-replay.md` also return 404. The available operative moment script is `G285.py`.

Local source copies S99v.py, T238.py, G285.py, R232.py, R233.py, V245a.py and V245.py preserve source bytes; SHA-256 and local Git blob hashes are in manifest.json. The source directory was not modified.

R232-portable.py and R233-portable.py change only parsing: `QQ(decimal_string)` becomes `QQ(Fraction(decimal_string).numerator, Fraction(decimal_string).denominator)`. Installed python-flint rejects the former spelling before the certificate runs. The latter specifies exactly the same rational numbers; polynomial coefficients and the sign tests are unchanged. Both original failure logs are retained.

V245-exact.py and V245a-exact.py additionally repair a substantive certificate implementation defect identified by the parent auditor: `max(0,...)/2` produces floating-point 0.0 when its zero branch wins. The corrected expression is `max(q(0),...)/q(2)`. The rational backend is changed to flint.fmpq, with exact Fraction decimal parsing, and accepted A,J values are asserted to be fmpq or integer. The original V245a completion is insufficient as an exact certificate; the incomplete original V245 run was deliberately terminated after the defect was identified. All original logs are retained.

All certificate processes run sequentially with OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1. The original continuation waiter was terminated before stopping V245; the corrected runner executes independent checks, V244 symbolic elimination, V245a-exact, V245-exact, and the two portable R scripts in sequence. No simultaneous mathematical computation is launched by this audit.
