# Optional execution guard for the affine replay programs

This is a one-job diagnostic companion to the completed large16 replay catalog.
It does not edit the original programs, their manifests, their completed logs or
the queue supervisors. It supplies additional execution evidence for the
binary64 assumptions; it is not an interval-arithmetic proof or formal verifier.

## Commands

Run from any directory, using the appropriate path to `run_guard.py`:

```sh
python3 run_guard.py --self-test
python3 run_guard.py --job LARGE16:R200.out:345
python3 run_guard.py --job LARGE16:T192.md:3
```

The job id is looked up exactly in
`../midhigh/large16/remaining-large-manifest.json`. Only one specified job runs.
Q32 programs are rejected: this harness targets the affine `A` sources only.
All generated wrappers, binaries and JSON reports stay under `runs/` here.
An existing result is displayed without executing again. Add `--force` to
request a fresh run; a cached result is historical evidence, not a new check
of the current machine or changed files.

## Checks and instrumentation

`environment.hpp` requires the binary64 size, radix, precision, exponent range
and IEC 559 property at compile time. It rejects `__FAST_MATH__` and nonzero
`__FINITE_MATH_ONLY__`. The actual command fixes

```text
-std=c++20 -O3 -ffp-contract=off -fno-fast-math -frounding-math -ftrapping-math
```

`FENV_ACCESS ON` and the strict floating-environment flags make the exception
flag probes meaningful. Volatile runtime probes check `FE_TONEAREST`, both
directions of ties-to-even rounding, subnormal results, and subnormal operands.
The probes save and restore the caller's floating-point environment. They do
not silently change the rounding mode or turn off flush-to-zero behavior.

The generated translation unit installs the guard before the certificate's
global objects, includes its original source unchanged except for renaming
`main`, and invokes that original main. It clears exception flags before the
certificate globals initialize, then inspects the sticky invalid-operation,
division-by-zero and overflow flags after the certificate returns. A final
environment probe is also required. A guard failure returns exit 86, even if
the certificate returned success. IEEE inexact and underflow flags are
deliberately not failures: ordinary arithmetic is inexact, and underflow is
covered by the arithmetic proof's absolute allowances, not ruled out here.

Each report includes the source, header, wrapper and manifest hashes, compiler
identity, complete command, original job arguments, stdout/stderr and guard
diagnostics. Every non-time output field is compared against the completed
unmodified replay for that same source variant and argument list. The current
18 affine catalog sources contain no floating-environment reset that would
erase the monitored sticky flags.

## Observed checks on the shared Mac

The saved reports were obtained with Apple clang 16.0.0
(`clang-1600.0.26.6`), arm64 Darwin 24.6.0. Both environment probes passed.

| Check | Observed result |
|---|---|
| Environment, no injected fault | Pass, no severe flags |
| Deliberate overflow | Rejected, overflow flag |
| Deliberate `0/0` | Rejected, invalid flag |
| Deliberate `1/0` | Rejected, division-by-zero flag |
| Deliberate downward rounding | Rejected by final environment probe |
| Compilation with `-ffast-math` | Rejected at the explicit macro guard |
| `LARGE16:R200.out:345` | Pass: 255 visits, 40 positive and 88 empty leaves |
| `LARGE16:T192.md:3` | Pass: 176,609 visits, 81,775 positive and 6,530 empty leaves |

The two real jobs raised none of the three monitored exception flags. Every
non-time field matched its previous replay, including the failure-reason
counters. No other large16 certificate job was rerun for this guard check.

## Exact limitations

* The evidence applies to these two instrumented runs, not retrospectively to
  the entire original queue. Strict-fenv compilation creates a new executable;
  agreement of output counters is evidence, not binary identity with the old one.
* Sticky flags cover the whole execution, including attempted boxes that were
  later rejected. A flagged run needs investigation; it does not by itself
  identify an invalid accepted leaf. The harness does not locate the operation,
  export leaf margins or bound every intermediate magnitude.
* Detection assumes a conforming compiler/runtime and that the certificate
  does not clear the flags or change and restore the environment between probes.
  The explicit flags and fault tests check the local setup; they cannot prove
  compiler correctness or detect every possible floating-point transformation.
* This does not verify the affine remainder formulas, manually enlarged
  constants, polynomial identities, domain coverage or analytic hypotheses.
  Those remain the mathematical and source-audit requirements.
* No sanitizer, formal proof, hardware fault test or complete-queue guarded
  replay is claimed. A nonzero process exit or missing diagnostic fails the
  runner; there is no timeout recovery or automatic resubmission.
