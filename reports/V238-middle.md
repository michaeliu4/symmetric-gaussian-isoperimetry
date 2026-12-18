# V238 trace correction: independent audit for k = 11, 12, 13

Date: 17 December 2026. Read-only source audit at the requested frozen source tree. Owned outputs: this report and `replays/V238-middle/`.

## Verdict

**The identity flagged in the preliminary calculation is false as printed, and the proposed structural repair is valid for every active k11–13 use.** The correct trace contains the additional negative term
\[
 J_C:=\operatorname{tr}(CF^{-1}C)\ge0.
\]
Retaining the previously discarded favorable term in V238 §1 produces a strictly positive *net* coefficient of this same J_C in the corrected final lower residual. All fifteen parameter rectangles in R229, R230, R232 and R233 pass an independent exact rational certificate. On their entire closed domains,
\[
 \boxed{\quad \frac{2\sigma K}{b}-2k_{\rm dual}\zeta j>8.13.\quad}
\]
Hence each old residual remains a valid lower expression after dropping the new nonnegative remainder. Its existing polynomial sign proof does not need altered coefficients or a new full replay for this correction.

A qualification to the earlier numerical shorthand is needed: **R229 has trace allowance .00004**, and its relative inflation in the simple loss bound can reach .000163516, larger than 10⁻⁴. The proof below keeps the exact allowance. There is ample slack, so this does not invalidate the repair.

This report certifies the trace repair and its coverage. It does not independently recertify the remaining geometric premises or every original dual-polynomial coefficient. Those retain the scopes of the mid13/midlow and shared-foundation audits.

## 1. Direct derivation of the exact trace

Use symmetric positive definite F and Σ, symmetric N, and
\[
 C=N-F\Sigma^{-1}F\succeq0,\quad M=F\Sigma^{-1},
 \quad\Delta=N-aF,\quad \operatorname{tr}\Delta=0,
 \quad\Gamma/b=\operatorname{tr}(\Delta F^{-1}\Delta).
\]
Set \(m_0=\operatorname{tr}C\) and \(m_1=\operatorname{tr}(CF\Sigma^{-1})\), as in T229. No commutation of F, Σ or C is assumed.

First,
\[
 M=(N-C)F^{-1},\qquad
 \operatorname{tr}(NF^{-1}\Delta)
 =\operatorname{tr}(\Delta F^{-1}\Delta)+a\operatorname{tr}\Delta
 =\Gamma/b.
\]
Next,
\[
 \begin{aligned}
 \operatorname{tr}(CF^{-1}\Delta)
 &=\operatorname{tr}(CF^{-1}N)-a m_0\\
 &=\operatorname{tr}(CF^{-1}C)+\operatorname{tr}(C\Sigma^{-1}F)-a m_0\\
 &=J_C+m_1-a m_0.
 \end{aligned}
\]
The last equality uses transpose and cyclic trace, valid because the three factors are symmetric; it does not move a variable matrix through another matrix. Therefore
\[
 \boxed{\operatorname{tr}(F\Sigma^{-1}\Delta)
 =\Gamma/b+a m_0-m_1-J_C.}
\]
Also \(J_C=\|F^{-1/2}C\|_F^2\ge0\), with equality exactly when C=0.

V231.2's **unexpanded** identity \(\Gamma/b-\operatorname{tr}(CF^{-1}\Delta)\) is correct. The error is the subsequent expansion in V238 §2 and its repetition in V239 §4. V232 and V255 already retain related quadratic correction terms; they are not counterexamples to this calculation.

`noncommuting_identity.py` checks the equality on exact rational noncommuting positive matrices and verifies the normalized multiplier identity below symbolically. The matrix example is an algebraic check, not a purported realizable Gaussian chamber.

## 2. Track both copies of J_C in the same calculation

### The even support-square term is adverse

V238 (238.1), kept in its unexpanded form, is still exact:
\[
 EH_rF_r=2a m_0-r\operatorname{tr}(M\Delta)
 +(r/a+2a/(r+B))\xi-(2S-rh)/a.
\]
The corrected trace makes this expectation equal to the previously expanded expression **plus rJ_C**. At r=j, the shifted even square in V239 has cross coefficient \(2k_{\rm dual}\zeta\). Thus its upper price increases by
\[
 +2k_{\rm dual}\zeta jJ_C.
\]
After forming the lower residual, this becomes the adverse term \(-2k_{\rm dual}\zeta jJ_C\). No other term of that square changes: F_j itself, its variance estimate, the cancellation of ξ and the T231 normal-column cancellation are unchanged.

### The angular expansion contains the favorable copy

Let \(\mathcal R=Z-N+bNF^{-1}N\succeq\sigma C\). The numerical-range floor is
\(\operatorname{Sym}(NF^{-1})\succeq gbI\). Then
\[
 \begin{aligned}
 \operatorname{tr}[(NF^{-1}-gbI)\mathcal R]
 &\ge\sigma\operatorname{tr}[(NF^{-1}-gbI)C]\\
 &=\sigma(m_1-gb m_0+J_C),
 \end{aligned}
\]
because \(NF^{-1}=M+CF^{-1}\). The first inequality follows by pairing the **symmetric part** with the positive semidefinite matrix \(\mathcal R-\sigma C\). An eigenvalue floor without the numerical-range hypothesis would not suffice.

In the angular moment square of V233, this cross is multiplied by 2/b. Thus the corrected V238 §1 statement retains
\[
 \frac{2\sigma}{b}(m_1-gb m_0+J_C),
\]
instead of dropping J_C. V239 uses **K copies** of this remaining angular expansion, so the favorable coefficient is \(2\sigma K/b\).

It is K, not K+χ. The extra χ copies in V239 §4 apply only to the separate T₀ moment term. The T231 normal-column refinement replaces the separate residual-square term and does not spend this cross contribution. Therefore retaining J_C here does not double-count the same remainder.

If \(\mathcal E_{\rm old}\) denotes V239's displayed final residual with its substitutions for a given row, the corrected necessary inequality is
\[
 \boxed{\mathcal E_{\rm old}
 +\left(\frac{2\sigma K}{b}-2k_{\rm dual}\zeta j\right)J_C\le0.}
\]
The listed original coefficients of h, v, D, L, e and the inverse-law moments are unchanged. With a nonnegative coefficient on J_C one can simply discard it and recover \(\mathcal E_{\rm old}\le0\). This explains rigorously why the old sign certificates remain usable.

## 3. A uniform rational bound on the net coefficient

To avoid confusing the knot index with the dual multiplier, write k_dual for V239's k. In every row under review,
\[
 \begin{gathered}
 B=ab,\quad r_0=C_{\rm ang}/(4\omega A),\quad K=1+c-r_0,\\
 C_0=2z(1+t)+2\alpha+2t\beta+\alpha^2,\\
 k_{\rm dual}=\frac{c/(2B)+u_{\rm tr}-A\tau^2}{C_0},\qquad
 \zeta=\frac{\sigma t q_0}{j/a+2a/(j+B)}.
 \end{gathered}
\]
The second odd-witness multiplier q₀ is called q′₀ in some row tables. All of a,b,A,c,t,q₀,j,σ are positive; α may be negative. Crucially,
\[
 C_0=2t(z+\beta)+(\alpha+1)^2+2z-1>2t(z+\beta)>0
\]
since z>1/2 in every row. This is valid for negative α as well.

Direct algebra gives the exact normalized adverse price
\[
 \frac{b k_{\rm dual}\zeta j}{\sigma}
 =\left(\frac c2+B u_{\rm tr}-AB\tau^2\right)
 \frac{tq_0}{C_0}
 \frac{j(j+B)}{j(j+B)+2a^2}.
\]
The parenthesis is positive because k_dual>0; the final fraction lies strictly between zero and one. Consequently,
\[
 \frac{b k_{\rm dual}\zeta j}{\sigma}
 <\frac{q_0(c+2B u_{\rm tr})}{4(z+\beta)}.
\]
In R229,
\[
 u_{\rm tr}=\frac{.00004}{19.92 A a^2b^2},\qquad
 B u_{\rm tr}\le\frac{.00004}{19.92 A a_0 l}.
\]
In R230, R232 and R233, u_tr=0. These equalities were checked against the actual script formulas and the source prose; the older `-h20` and `-high-pressure` files are unrelated and are not used.

For each row define the exact rational constant
\[
 s_{\rm row}:=K-
 \frac{q_0}{4(z+\beta)}
 \left[c+\frac{2\eta_{\rm tr}}{4\omega A a_0l}\right],
\]
where η_tr=.00004 in R229 and zero otherwise. On the complete closed rectangle \(a_0\le a\le a_1,\ l\le b\le U\),
\[
 \frac{2\sigma K}{b}-2k_{\rm dual}\zeta j
 >\frac{2\sigma s_{\rm row}}{U}.
\]
The support-excess D and all remaining dual variables do not occur in this bound. Thus it covers every dimension and every D slice assigned to the row, including correlated D=(k+3)a²+ab−1 in R233. No endpoint test in D, sampling in a,b, or extrapolation beyond a checked parameter box is involved.

The exact Fraction script verifies all positivity premises, including
\(c/(2a_1U)-A\tau^2>0\), which proves k_dual>0 even after dropping its nonnegative trace addition. It reads the row strings as AST literals from the four original scripts without executing them; source SHA-256 hashes and exact rational results are in `results.json`.

## 4. Certified bounds for every active row

The following decimals are conservatively rounded **down** from the exact positive lower bounds. The middle column bounds K−b k_dual ζj/σ; the last bounds the actual coefficient multiplying J_C.

| Source row | Knot k | Normalized slack > | Coefficient of J_C > |
|---|---:|---:|---:|
| R229 I | 13 | 1.80202 | 8.71801 |
| R229 II | 13 | 1.84170 | 8.91001 |
| R229 III | 13 | 1.96307 | 9.49718 |
| R230 I | 13 | 2.15317 | 10.23358 |
| R230 II | 13 | 2.03563 | 9.09732 |
| R232 12 I | 12 | 2.08537 | 9.59607 |
| R232 11 I | 11 | 2.00614 | 8.82596 |
| R232 12 II | 12 | 2.00604 | 8.68484 |
| R232 11 II | 11 | 1.96526 | 8.13451 |
| R232 12 III | 12 | 2.26111 | 9.78910 |
| R232 11 III | 11 | 1.98919 | 8.23355 |
| R233 12 a | 12 | 2.23617 | 10.55258 |
| R233 12 b | 12 | 2.29708 | 10.84003 |
| R233 11 a | 11 | 2.08977 | 9.43872 |
| R233 11 b | 11 | 2.12883 | 9.61513 |

The least exact normalized slack is >1.80202176914 and the least coefficient is >8.13451887842. The proof only needs nonnegativity. Even when C=0, so the added term vanishes, the original strict residual contradiction remains unchanged because it uses D>0 and the other already certified signs.

For R229's three rows the relative corrections \(2B u_{\rm tr}/c\) are bounded by .000163516, .000157085 and .000137963, respectively. These are not all below 10⁻⁴. The repaired bound above uses their exact rational values and therefore avoids that imprecise shorthand in the preliminary calculation.

## 5. Coverage and joins at k11–13

The affected actual-contact pairs in this range are:

| Knot | Tangent dimensions | Effective dimensions | Active source |
|---|---|---|---|
| k=13 | d=16 | n=17 | R229 |
| k=13 | d=17–24 | n=18–25 | R230 |
| k=12 | d=15, excess D≥.125 | n=16 | R233, then R232 III for D≥.24 |
| k=12 | d=16–23 | n=17–24 | R232 |
| k=11 | d=14, excess D≥.125 | n=15 | R233, then R232 III for D≥.24 |
| k=11 | d=15–23 | n=16–24 | R232 |

This is 28 distinct knot/effective-dimension pairs. The complementary low-excess fourth-dimension branches T238/V245a do not use the erroneous expanded trace. The first three dimensions use the separate moving-frame packages. The higher-dimensional k11–13 tails likewise do not use this trace conversion.

I searched the supplied source tree for direct V238/V239 references and for the expanded Γ/b+a m₀−m₁ formula, then compared the active mid13/midlow coverage records. No additional active k11–13 consumer was found beyond these four source files and R233's explicit reuse of R232 III. The direct other consumers found are at k9,10 or14, outside this assignment. This is a scoped source-tree claim, not a claim about unprovided historical files.

The repair is uniform on the closed a,b rectangles, so all a seams in R229 and all D seams in R230/R232/R233 remain covered. In particular:

- R230's .104–.139 affine lower support for L and the .145 regime join are unchanged.
- R232's short-excess affine L supports are unchanged; the added nonnegative term may be discarded **before** any D endpoint substitution.
- R233's .125 and .146 edges, and its reuse of R232 III at .24, are unchanged.
- No new assumption about C being invertible or J_C being strictly positive is imposed.

## 6. Required textual repair and retained limits

In V238 §2 and the corresponding sentence in V239 §4, replace the trace formula by
\[
 \operatorname{tr}(F\Sigma^{-1}\Delta)=\Gamma/b+a m_0-m_1-J_C.
\]
In V238 §1 explicitly retain the favorable \(2\sigma J_C/b\), and in the assembled V239 lower residual append
\[
 (2\sigma K/b-2k_{\rm dual}\zeta j)J_C.
\]
For R229–R233 cite the exact uniform estimate in §3 above, then discard this nonnegative term. Keep all existing coefficient tables unchanged. A replay of the old expanded formulas alone would not discover or repair the false identity; the analytic retention is essential.

With this repair, the specific V238 flaw does **not** invalidate the k11–13 exclusions. Their other assumptions—actual dimension-free minimizing core, legitimate ordinary/spare-line tests, numerical-range floor, odd gap, variance price and existing scalar signs—remain exactly as previously stated. No conclusion outside those hypotheses is asserted.
