# Independent validation of the bounded FLINT ring adapter

**PASS for the API used by the six planned outer34 consumers.** The adapter and supplied validator were copied unchanged from the frozen outer34 files into this directory. `ring-backend-manifest.json` pins their SHA-256 hashes. No outer34 source or active replay was changed, and no full consumer certificate was rerun by this check.

The six reviewed consumers are the `.python-rationals.py` copies of V059-adapted, V061-independent, V062-rational-sign-replay-1, V063-rational-sign-replay-2, V064-rational-sign-replay-2, and V066-rational-sign-replay-2. Their polynomial calls are addition, subtraction, negation, multiplication, nonnegative integer power, scalar division, derivative in x, degree comparison with N, and clear_denoms followed by integer-coefficient get((j,),0). Their scalar constructor uses integers or exact Fraction/string inputs. The adapter supplies every one of these calls; no multivariate, composition, polynomial-division or unsupported indexing operation was found.

## Validation performed

1. Ran the supplied `ring_backend_validation.py` with **SYMPY_GROUND_TYPES=python**, explicitly comparing FLINT polynomial arithmetic against SymPy's Python rational implementation. Exit 0. At input degrees 1,6,13,32,84 every coefficient agrees for the original polynomial, derivative, mixed product and divided square. The tested product/square degrees reach 168. Comparisons reconstruct rational coefficients from clear_denoms; they never use floating values.
2. Wrote and ran `ring-backend-independent.py`, using a separate list-of-Python-Fraction polynomial oracle with its own convolution, derivative and exponentiation. Exit 0: **90 polynomial comparisons and 1,352 exact coefficient comparisons**. Cases include zero and constant polynomials, sparse interior zeros, reflected scalar operations, negative scalar division, exponent zero, cancellation, preservation of shared zero/x objects, decimal/exponent/Fraction/fmpq scalar inputs, derivative rescaling on a reversed knot chart, exact double zeros, and degree 84. Cleared denominators are checked positive and equal to the least common multiple of the actual coefficient denominators. Division by zero raises an exception.
3. Confirmed the comparison environment: SymPy ground type `python`; python-flint version `0.9.0`. The local vendor path resolves correctly for both the original outer34 file and this same-depth ten copy.

## Scope and implementation reading

`fmpq_poly` stores exact rational coefficients. Every arithmetic method returns a fresh wrapper around a new result; the consumer API does not mutate the shared underlying polynomial. `QQ` converts inputs through exact Fraction strings before constructing fmpq. The wrapper's clear_denoms exposes FLINT's common positive denominator and integer numerator coefficients, which are precisely the inputs needed by the unchanged Bernstein transforms. Consequently selecting this adapter changes the exact polynomial implementation, not the mathematical expression, basis transform, rounding convention, structural-zero treatment or sign test.

This is deliberately a bounded adapter, not a complete replacement for the SymPy ring API. Two differences do not affect these consumers:

- FLINT reports degree −1 for the zero polynomial, whereas SymPy reports negative infinity. These scripts only assert degree≤N, so both satisfy the same condition.
- `IntegerCoefficients.get` would return zero for an interior missing term even if asked for a nonzero default. The consumers always supply default zero, where the meanings coincide.

This validation supports using the adapter for the six inspected consumers. Each resulting full consumer replay must still finish and have its own success/failure inspected; an adapter validation is not a certificate replay or a verification of the geometric proof. Keep the original slow-run logs and exact source versions alongside the accelerated results.
