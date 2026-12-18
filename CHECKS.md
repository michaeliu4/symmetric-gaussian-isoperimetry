# Reproducing the unified comparisons

Start with [README.md](README.md) and the [contact table](contact-ledger.csv). [VERIFIER-INDEX.md](VERIFIER-INDEX.md) is the filename/run index for §§9, 10 and 12–14. Older notes and programs remain supporting or historical records as specified there.

## First check

Extract into a new directory. With Python 3.12 and assertions enabled, run from the top level

    python3 -B tests.py

This uses the standard library. It rederives scalar bounds, checks the ledger, tests selected formulas, regenerates and compares directed sources, and validates the recorded runs. It does not execute the entire proof. It only checks some sign results through their transcripts. For a complete rerun follow the stage instructions below and in REPLAY.md. Use a disposable copy for drivers that write outputs. Never combine old and new records by appending repeated rows.

## Which calculation goes where?

All shorter paths below start in [release/checks](release/checks/). References to the folders src, reports and replays start at the package root.

| Argument | Files and tested scope |
| --- | --- |
| Appendix A | allrank/verify.py and fresh-scalars/check.py check the polynomial and endpoint inequalities of Lemma A.2. The proof for unbounded rank is analytic. windows.py proposes brackets numerically and accepts them with rational series bounds at the eight finite crossings. |
| §9 | S051/check-radii.py checks the eight upper endpoints of the radius range. The theorem for arbitrary nearby sets appears in §9. outer/ checks the pressure intervals, joins, support and spectral bounds and selected outputs. Its README distinguishes exact replays from inspections of older terminal signs. |
| §10 | small/check.py uses SymPy to check the moment and derivative polynomials. small/replays.out records 33 historical runs; this count is not the operative terminal-sign count. The active four-range §10 proof uses 48 signs, as indexed in VERIFIER-INDEX.md; the G303 terminal test and .15-only bootstrap are retired. Use §10's list of proof files for the detailed polynomial and fourth-moment inequalities. For the matrix square completion use the transposed product in the unified manuscript, and its corrected eigenvalue bound for T261. |
| §§6, 11 | cap/cap_verify.py checks the common dimension bound for 49 through 62. This proof replaces the older cap route. cap/trace_verify.py takes src as its argument. It verifies the trace correction in all 40 parameter rows for 36 dimension pairs. Counts of parameter rows and of dimension pairs differ. |
| §12 | low/ checks the 153 dimension pairs, the opposing bounds, moving fields, tails and the 19,608-coefficient radial test. See low/README.md for fresh and inherited calculations. For (9,10) use the shifted-mean R143 proof for both cases in §12, low/tie.py, and root direct-ten.py. The B237 bridge is historical. |
| §13 | high/ checks the domains of 78 pairs, including 3,906 initial rows and 55 tail polynomials. Its README describes sampling and full checks separately. The 740 split trees have a distinct exact replay in split/. |
| §14 | Run gap.py and iterate.py at the repository root. See [the proof map](reports/regression16.md) and the recorded outputs in gap.txt and replay.txt. |

The files in reports describe local implications. In particular, the older discussions of equality in global.md, final-interface.md and pressure-assembly.md predate the two-contact proof. In the article, strict tangency at two distinct cylinder masses supplies a positive surplus even at equal actual and reference masses. The separate argument at dimension ten uses that every radial approximation error is controlled by the spherical defect, which vanishes on the diagonal. At the first eight transitions use the local comparison in §9.


## The split trees in §13

For the independent rational replay of the two trees in §13 run, from the package root,

    python3 -B release/checks/split/sectors.py
    python3 -B release/checks/split/check.py

Use --gmp on the second command if gmpy2 is installed. The saved run used gmpy2 2.3.2. The checker visits all 158,655 leaves, including 1,185 empty leaves, without using the recorded minima for sign decisions. It shares the expressions and the original partitions.

## Earlier comparison only

The following material concerns a superseded argument for the final 21 rows. The current proof replaces it with the two rational checks in §14.

In release/checks/affine run

    python3 -B checkpoint.py --combined --sources

The accepted ledger contains 435 GCC 14.3 Linux jobs followed by 1,422 Apple Clang 16 macOS jobs. Both runs used the same inputs and checked operators on one ARM64 computer. The suffix resumed from the completed prefix when the container stopped. For each executable the monitor rejected four injected floating-point faults. Both builds disabled contraction and reassociation. The program list includes two integer grids and one repeated pilot. There are 1,854 distinct affine roots, 175,731,715 affine box visits including the pilot, and 793,661,688 successful matrix tests. The combined counts describe an actual traversal. They are not an analytic stability constant.

To repeat the full calculation on Linux, use affine/linux.sh and affine/verify.py as detailed in the adjacent README. To run from scratch on macOS with the system compiler, from a fresh copy of release/checks/affine where results does not yet exist, use

    PATH=/usr/bin:$PATH CPATH="$PWD/../host/shim" /usr/bin/python3 -B run.py results
    python3 -B verify.py --sources

The delivered Linux prefix and combined ledger remain separate from that output. The local standard-header shim only supplies C++ headers. No binaries are distributed. Clocks and executable hashes may differ. The required conclusion is a valid cover with all necessary signs and guards. See kernel-review/ for independent checks of the root coordinates, operator formulas, and the two grid programs.

The additional/ folder covers 14 programs, including separate stricter checks of T203 and T205. In that folder run

    python3 -B verify.py

This checks all 582 saved records, 2,210 power brackets and the deliberate fault diagnostics. Use the adjacent README for recompilation and regeneration of the 113,712 radial controls. The original T208–T210 codes and old replays do not certify the reciprocal tails. The scripts in additional/corrected/ use the interval evaluation from §15. The second implementation reciprocal/audit.py starts instead from the original sources and inserts a single exactly bracketed rational. It needs Python and a C++20 compiler with undefined behavior sanitizers. From the package root run

    python3 -B release/checks/reciprocal/audit.py

All 42 affected records pass with either enclosure. The proofs use fixed-point, rational, and binary64 arithmetic in different places. The numerical argument assumes the specified operations, compilers and hardware implement the stated arithmetic. None of these programs proves that its geometric reduction is valid.

