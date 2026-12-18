# Directed replay at the 16/17 contact

This directory tests the affine derivative comparisons for effective dimensions 28–48 with a second enclosure implementation and a split Linux and macOS execution. The supplied sources provide the formulas, branch tests and root boxes. The replay replaces the arithmetic, checks the new domain restriction and adds runtime monitoring. Its independent part is the numerical enclosure and execution. The analytic reductions, including the permission to use those particular finite comparisons, remain separate premises.

## How much ran on each platform

The Linux run stopped producing receipts at 435 commands when Docker became unavailable. The frozen evidence is in [linux-partial](linux-partial/). It covers the 104 original T201c commands, the separate pilot, all 196 base R201 commands, 133 of 167 R202-low commands and the exceptional R202 command 11100. The explicit command IDs matter because the rows were scheduled out of order.

The frozen prefix has 79,340,803 box visits, 21,701,675 positive leaves and 17,968,944 empty leaves. The smallest reported determinant lower bound among its 291,404,889 positive matrix tests was greater than $8.48\times10^{-17}$. The prefix alone cannot establish the full comparison. The [host continuation](../host/) carries the same 435 receipts and builds forward, with the remaining 1,422 calls assigned to Apple clang. Only the first 435 calls have Linux evidence here. For both Q32 grids, the complementary [Mac guard results](../additional/results-macos/) and [grid verification](../kernel-review/grid.out) check the reciprocal narrowing that is absent from these two programs.

## Read the evidence

* [method.tex](method.tex) gives the aperture and error proof. Load it with `amsmath`.
* [inputs/jobs.json](inputs/jobs.json) is the command list. [inputs/original.json](inputs/original.json) pins the 23 source files before transformation.
* [Linux environment](linux-partial/environment.json) and [Mac environment](../host/results/environment.json) give compiler, machine, flags and input hashes. The `build.jsonl` files give executable hashes and the four deliberate failures for each build.
* The [frozen Linux receipts](linux-partial/receipts.jsonl) and [combined ledger](../host/results/receipts.jsonl) give the job ID, argument strings, binary hash, elapsed seconds, process status, stdout and exception monitor record. The last field on each stdout line is a clock reading. It has no role in the signs.

From this directory, `python3 -B checkpoint.py` validates the frozen prefix against its recorded hashes and checks the individual receipts. The [prefix check](linux-partial/verified.txt) also tested source regeneration. The command `python3 -B checkpoint.py --combined` requires the Linux prefix byte-for-byte in the combined ledger, matching input hashes on both platforms, a matching Mac executable hash for each suffix record and exactly one validated record per manifest ID. During a continuation, `--combined-partial` checks only the available rows. Add `--sources` from the full audit layout to compare the commands and transformed programs with a fresh extraction. Do not use Python's optimization flag.

Each affine stdout line starts with success, visits, positive leaves, empty leaves and maximum depth. The remaining indexed counts classify failed trials that were subdivided. The verifier checks both the binary-tree identity and the number of splits. The monitor gives the number of positive matrix tests, the smallest strictly positive downward-rounded determinant margin and the smallest lower pivot in hexadecimal binary64 notation. A row with no positive tests uses zero sentinels. The minima cover all successful matrix tests, including intermediate tests on boxes later subdivided. They do not bound every expression or give a uniform analytic stability constant. For each root the decisive condition is a complete successful traversal with clear flags.

## Exact scope

| List | Calls | Program |
|---|---:|---|
| T201c.args | 104 | T201c |
| remaining-large-manifest.json | 1,465 | 1,462 other affine jobs, one repeat of T201c row 65 and two integer-grid jobs |
| R202-low.out | 167 | R201 |
| R202.out | 99 | R202 |
| B201-seam.args and B203-seam.args | 22 | B201-seam and B203-seam |

This gives 1,855 affine calls on 21 implementations and two Q32 grid invocations. The duplicate pilot is retained with its own identifier. The first R202 command, 11100, restores the single sector omitted from the R202-low list in the reciprocal counting chart. The verifier reconstructs the two R202 lists as products of support, radial and slot choices and checks the chart switch and seed coordinates. The other lists follow the source arguments in the audit bundle. For their geometric justification see `reports/large16-deriv.md`, `reports/16-joins.md`, `reports/rank-aperture.md` and the primary proof notes. The two Q32 programs T203 and T205 cover 30 and 78 grid rows respectively. Their original fixed-point implementation has extra signed-overflow and floating-cast sanitizers and checked 128-to-64-bit product narrowing. The affine lemma does not apply to Q32.

## Reproduce

From a fresh copy of this directory, with Python 3, Docker, and the pinned GCC image available locally, run

    if test -d results; then mv results recorded-results; fi
    sh linux.sh
    python3 verify.py

The new Linux run starts with an empty results directory and covers the entire manifest. The Linux wrapper uses the GCC 14 Bookworm image pinned by digest in `linux.sh`. The audit mount is read-only, the output mount is writable, container networking is disabled, and the run uses at most three workers. In an equivalent Linux build environment, `python3 run.py results` is the direct invocation. The driver can resume from its own complete receipt lines with identical environment and inputs. Keep failed trials for diagnosis and use a clean output directory if inputs change. To regenerate `inputs/` before a clean run, use `python3 prepare.py` in the full audit tree. The transformed programs in this directory are sufficient for an isolated rerun.

The replacement operators appear in `directed.hpp` and `psd.hpp`. The transformer also rounds externally added widths outward, extends direct decimal cutoffs in exclusion tests, applies the physical aperture of the lemma and requires strict interior splits. Each accepted denominator inversion has a relative-radius upper bound at most the stored binary64 value of .90. An unproved denominator requires subdivision or fails the run. The constants for the pressure and binomial tails have separate rational tests. The row-dependent cutoffs in R202 use a conservative lower pressure .2508299 in place of .25083, leaving more than the rounding error of the scalar product. The rank floor is taken after adding the positive outward allowance of the source.

The monitor checks round-to-nearest, gradual underflow and the sticky flags for invalid operations, division by zero, overflow and underflow at process entry and exit. Each executable is also called once with each of those four faults, and all four runs must exit with code 99. The check assumes IEEE arithmetic and faithful compiler and library behavior, including preservation of exception status. The Linux prefix used AArch64 and GCC on the same physical Mac as the Apple clang runs. The continuation used Apple clang on macOS with the same directed kernel. The execution supplies no independent hardware or formal proof.

For the complementary checks see [the separate grid guard sweep](../additional/) and [the independent kernel tests](../kernel-review/). The reciprocal narrowing from signed 128 to 64 bits in T203 and T205 remains unchanged here. The separate sweep checks it explicitly. The local sanitizer alone does not exclude out-of-range explicit integer conversions.
