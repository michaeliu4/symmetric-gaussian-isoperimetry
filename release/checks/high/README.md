# The 78 cases in the last three crossings

These computations were prepared for the case v>w. The article’s Lemma 7.4 and §7.7 extend the strict inputs to v=w. Use the separate test in Lemma 5.4 of the supplement at (9,10).

The local exclusion passes conditional on the maximizing contact, essential compact convex factor, stationarity, ordinary and spare-line stability, pressure and geometric estimates, and the corrected proofs and full computational record identified below. This pass checked the reduction and the joins, independently tested coverage and the tail coefficients, and repeated selected signs. It does not independently reprove every analytic input or repeat every subdivision. It does not address the separate 21 cases at k = 16 with n ≥ 28, global attainment or equality.

The proposed replacement for revision/supplement/highk.tex is highk.tex here. Its input SHA-256 was 61a6ced73900e9e5a9b362c0e28586b4c2f659caefae546e0e220de72507ceb8. The new labels are hk-frame-transfer, hk-cubic and hk-exclusion. The original definition of μ at the end of the k = 15 discussion was incorrect. In R215 §2, V226, V229 and S98zzzx, μ = E(qχ)/Eq with χ = tr(A³)/q^(3/2). The different function θ = √q χ enters a signed exterior tangent and the ordinary center. S99b and V228 agree with each other in the source. This is a necessary notation repair in the supplement. It leaves all primary certificates unchanged.

## Reading the sources

All paths begin at the root of the proof bundle. The 30 lines after the header in sources.csv give the exact assembly record, local proof names and corrected programs for every family. These are the local entries in the derivation, including the recovered notes outside src. They do not replace common prerequisites. In particular B235, B206–208 and the eleven k = 16 assembly files describe complementary local calculations with a single global field. The B files are guides. Use the actual estimates and checks in their rows.

* Pressure and geometry use src/R216.md, src/R219.md, src/R221.md, replays/midhigh/G289.py, R216.py, R219.py, R306.js, high_foundations.py and exterior_foundations.py in that same replay directory. Read reports/high-foundations.md, inverse.md, shape.md, spectral.md, angular.md and cayley.md. Use src/R193.md and its first-coordinate erratum src/R193a.md. The numerical constants in the latter are specific to the sixteenth crossing. The other crossings use their own first-coordinate bounds.
* For the frame start with src/S98zo-CUBIC-ODD-GRADIENT-CANCELLATION.md, src/S98zr.md (identities only), src/S98zzzb-WORKING-CENTERED-FRAME-SCALAR-REDUCTION.md, src/S98zzzc-SIGNED-CENTERING-N18.md §3 and src/V197-N21-POLAR-SCHUR.md §1. The coordinate Z in the added lemma is the vector called W in the local frame notes. The matrix M there is F/a. In the complementary cubic those notes put M = EA instead. The two symbols L denote different quantities throughout. A position-dependent spectral multiplier has to be differentiated. Young parameters used after integration can vary pointwise.
* At k = 14 the common aperture R221 gives D < .321 through n = 25. Apply reports/V238-fourteen.md to G277, T234 and V239, keeping the previously discarded cross term. T231 replaces the previous squared-trace recovery. These corrections are required together. Use the rational and parser repairs in replays/tie14 and reports/tie14.md. G274.py and G275.py only establish radial bounds. G273.py includes printed inequalities whose numerical thresholds must be checked. The ratios in S99d use V229 B at n = 28–33 and A at n = 34–48.
* At k = 15 use reports/15-aperture.md, 15-bootstrap.md and tie15.md. Additional checks are replays/mid13/{aperture15,bootstrap15,polys15,feedback15,reflection15,R299-k15-clock}.py and replays/midlow/bootstrap15/{T215-portable,T216-portable,T217-portable,T218-portable,interfaces,biased_mean,transport}.py. V220-REVISED, the physical-state qualification of V223 and the .71 product bound in T217/T218 are essential. For n = 26–29 use S98zzzt §5 only. The signed centering charge is fixed for the surface and bounded from above on each rectangle. The S98zzzv radial skew has zero integral and is retained in both shifted checks. V225a must use its 667-row version. The top-level resumable driver alone starts after row 162.
* At k = 16 use reports/16-aperture.md, 16-odd.md and tie16.md. The spectral checks are replays/low/16/{spectral_exact,projection_exact}.py, with R282-correction.md there. The aperture checks include replays/mid13/{low16,integrated16,width16,aperture16,clocks16,endpoints16,feedback16}.py. Read replays/tie16/frame-analysis.md with frame_checks.py and degree_checks.py. V200 requires the rightmost inverse factor. V208/V209 require 1.505 for the full norm and 1.490 only for the projected column. For a fresh full replay, see REPLAY.md for partition_replay.py and the instructions for preserving old logs. The separate split-tree reviewer handles those trees.

## Reproduction and scope

Use the proof-bundle root and Python without -O. The runs used the existing CPython 3.12 environment with SymPy and python-flint for the programs requiring them. The five extra checks work independently of the assembled TeX.

    D=release/checks/high
    python3 -B "$D/domains.py"
    python3 -B "$D/r282.py"
    python3 -B "$D/tails.py"
    python3 -B "$D/sample.py"
    PYTHON=python3 sh "$D/subset.sh"

The sources.csv map is regenerated by source-map.py. The scope of the checks is as follows.

1. domains.py checks all 78 distinct ledger entries, including the two restored traces here. It reads the initial geometry from the replay programs, without executing their subdivision tests. For each of 15 frame choices it covers the entire B range for each rectangle and then uses closed slabs of L with a rigorous upper support envelope. All 3,906 initial exceptional rows are included. The last two families use their initial boxes only.
2. r282.py derives the corrected polynomial coefficients from forward differences. Both raw and normalized Bernstein minima exceed the specified positive bounds. The n = 22 low fraction is also below .007835331 using the sharper inputs.
3. tails.py reuses only each explicit rational tail formula and performs independent expansion, cancellation, affine translation and tensor power-to-Bernstein conversion. The 55 pieces over p ≤ 1 all give strictly positive coefficients, with degrees (12,7), (12,8) or (8,8) before degree elevation. This includes S98zzzu, whose original ending only prints its four signs. The p ≥ 1 estimates are analytic and separate.
4. sample.py independently reruns one exact exceptional row of V242 and each of the five portable k = 15 programs, a total of 70 leaves. Their signs pass and the rounded displays match.
5. The 14 named jobs in subset.sh reproduced all saved payloads byte for byte. The log's final S98zzzw output matched in full. The local driver was stopped after this payload to omit an additional expensive V242 run, so there is no final shell completion line. The provided command excludes that additional run. For the complete data use the repaired outputs under replays. In particular the sample of V242 does not replace the archived 12,853-leaf calculation.

The proposed section was substituted in a disposable copy of revision/supplement/comparisons.tex. Two pdfLaTeX passes produced 42 pages without overfull boxes or undefined references. Pages 26–32 were inspected. This version substitutes only the proposed high section and is an integration test, not a new frozen supplement.
