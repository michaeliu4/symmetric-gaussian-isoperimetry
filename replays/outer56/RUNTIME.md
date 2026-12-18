# Runtime checkpoint

The incomplete GMP S101 process was stopped after preserving S101-gmp-partial.out; this is a performance restart, not a mathematical failure (restart-note.json). The S105 wrapper first reruns S101 completely with validated FLINT, records its result in recovery-runs.jsonl, then continues S105. Subsequent wrappers use the exact original sources through flint_adapter.py.

FLINT checks passed: all six original G092 rows byte-for-byte, first S101 spectral and angular row byte-for-byte, and all-index exact degree64/96 Bernstein scaling. Native polynomial changes preserve exact rationals; only same-index radial ratios use the positively scaled transform. Knot scripts retain the original directed grids and rounding. All originals and prior backend versions remain under originals/, gmp-unreduced/, gmp-normalized/.

Use summarize-progress.py for the current completed ledger. Recovery-runs.jsonl supersedes the deliberate incomplete S101 status in runs.jsonl.
