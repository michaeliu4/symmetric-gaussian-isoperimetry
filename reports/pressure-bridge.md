# Pressure bridge: S98s and T129–T135

17 December 2026. This is a second independent derivation following `global.md`. It verifies the scalar pressure gates and the geometric/moment interfaces. It does not certify the later low-pressure or high-pressure signed scalar ledgers.

## Verdict and what changed

**S98s (s.1), including its R139 lower-pressure prerequisite, passes. T129 §§1–3, T134 and T135 pass in the actual dimension-free contact setting without assuming the sharp half value.** The all-rank pressure bound missing from my initial report is now closed, subject to the already separate scalar rank diagram. I checked the positive integral representation used by R139 against its published primary source and reproduced its polynomial and local-series arithmetic independently.

There is a useful replacement for the old rank-seven/prescribed-profile dependency of T129: extend the already proved monotone exterior rank diagnostic to the known rank-eight winner at the upper anchor. This gives rank at least eight throughout the aperture and hence the curvature-3 bound. It uses no fixed-dimensional value theorem near half and no sharp half value.

Two optional stronger assertions still genuinely require an additional half-value input: T129 §4's *specified negative term proportional to the actual mass displacement* and T132 §3's explicit `b_min` formula. Neither is needed for T129 §§1–3, T134–135 or the selected-contact versions of the coarse T124–126 budgets. Do not transport either stronger assertion silently into a proof using the half-value bypass.

## 1. S98s: independent scalar verification

Use the notation of S98s. I checked its first statement (s.1) separately from its prescribed-dimensional quadratic claim (s.2).

### The lower pressure is R139, with a verified source identity

The R139 proof uses the positive representation of the inverse-branch function, with its argument shifted by 1. I checked Proposition 5.8 and its differentiated formula on printed pages 81–82 of Berg–Pedersen. For the campaign's shifted function, normalizing the differentiated integral at zero gives
\[
 \xi'(r)/(8/135)=\mathbb E\frac{e^r}{[1+V(e^r-1)]^2},\qquad 0<V<1.
\]
This follows from the source's formula with its exponential variable equal to \(e^{1+r}\); the probability weight is proportional to \(e t h'(t)/(t+e)^2\). The positivity and argument shift are correct. [Berg–Pedersen, *The Chen–Rubin conjecture in a continuous setting*, Proposition 5.8](https://archive.intlpress.com/site/pub/files/_fulltext/journals/maa/2006/0013/0001/MAA-2006-0013-0001-a004.pdf#page=19).

For the additional moments, I recomputed the formal inverse of \(e^p-1-p=X^2/2\). Its coefficients at degrees 2–10 are exactly
\[
 -1/6,\ 1/36,\ -1/270,\ 1/4320,\ 1/17010,
 -139/5443200,\ 1/204120,\ -571/2351462400,\ -281/1515591000.
\]
These yield the three R139 moments of \(T=2V-1\): \(2/21,55/189,15572/280665\). The cubic lower bound for \((1+x)^{-2}\) is valid for the entire interval \(-1<x<1\), since its remainder is \(x^4(5+4x)/(1+x)^2\ge0\).

I independently expanded the degree-12 polynomial used for the global inverse-branch lower bound. Its Bernstein minimum is exactly \(122593/7940625>0\), at index 9. The two degree-7 baseline polynomials on \([0,1/8]\) have respective minima \(86106067/22861440000>0\) and zero (at index 0). The zero is harmless: the assertion there is nonnegative, and subsequent strictness has separate slack. Thus the strengthened baseline bounds used in R139 are justified, rather than merely attributed to its earlier review.

For R139's strip continuation, \(D\ge.97\), \(Z\le.276u^3\), and the derivative error \(.16u^6\) follow from the stated ODEs by a first-exit argument. In particular the error calculation is \(.267\cdot.56/.97^2<.16\). In the final derivative bound, the coefficient is at most
\[
 1/3+(7/30)z+(.05+.552\cdot.35)z^2+.32z^3
 <1/3+.27z\quad(z\le1/8).
\]
The average-rank comparison then has a strictly positive margin because
\[
 1/15+.017z-\tfrac12(1/3+.27z)(1/3+.26z)>0
 \quad(0\le z\le1/8).
\]
This polynomial is concave, so its positive endpoint values suffice. Single crossing therefore places the pressure-\(u\) mass strictly before the knot. This proves
\[
 b_{k+1}(\tau_k)>1/\sqrt{k}>1/R_k(\tau_k),\qquad k\ge8.
\]
No Gaussian profile conjecture or half-value input occurs here.

### The upper pressure and spread in S98s

On \(z\le1/9\), the R6 baseline estimates give
\[
 \beta-L\le(.0695+(2/15)z)z<.0844z,
 \qquad .327<B'<.343.
\]
With \(t_1=B(u)+.2u^3\), the interval length is less than \(.372u^3\). The first-exit estimates \(D\ge.97\), \(Z\le.384u^3\), \(|Z_w+\beta|\le.30u^6\) close: the initial \(D_w\) plus the \(1.7\) derivative allowance, integrated once more through \(D^{-2}\), is smaller than that error. Direct substitution gives
\[
 .307\le-D_{wt}\le1/3+.28z.
\]
At the prospective endpoint, the average \(D_w\) is negative with an independently reproduced rational margin
\[
 .307(.2+.327\cdot.4618/2)-.0844
 =1798201/10^{10}>0.
\]
Thus the knot is before \(t_1\). Integrating the derivative in rank gives
\[
 b_k-b_{k+1}\le(1/3+.28z)(u-v)\le.17u^3.
\]
The radius displacement satisfies \(Z(u,t_{\rm knot})\le.2u^3/.97\); since the increase in pressure is at most \(2Z\), this proves \(b_k\le u+.413u^3\). Finally \(t_{\rm knot}>B(u)>.327u\), and \(.327/\sqrt\pi>.184\), gives the stated mass separation. Therefore all of (s.1) is proved.

### Exact gates now available at our actual contact

Combining (s.1) with `global.tex` gives
\[
 1/\sqrt{k}<b<(1+.413/k)/\sqrt{k},\quad
 b/2\le a:=1/U<x:=1/R<b.
\]
For the last inequality use \(r>k\): since \(b>1/\sqrt{k}\), \(R(R-b)>k-1\) implies \(R>\sqrt{k}\). This also confirms the reciprocal-radius bound is \(x<b\), not merely the weaker diagnostic existence bound \(x<1/b\).

The upper function decreases with k. Thus:

- If \(.22<b\le.25\), then \(17\le k\le21\).
- If \(b>.25\), then \(k\le16\).
- Every contact has \(k\ge9\), \(n\ge k+1\) and \((n+1)b^2\le4\).

These statements concern this actual selected contact, not an unrelated finite-dimensional witness.

### The prescribed-dimensional second part has a narrower scope

I checked the algebra in (s.2) under its stated B038/B058 hypotheses. The affine pressure window is shifted by \(-8g\). The ordinary hazard inequality and the pressure spread yield
\[
 8g\le\frac{.17u^3}{1-\pi(1-8\delta)/(4(1-2\delta))}
 \le\frac{.17u^3}{1-\pi/4}<.793u^3.
\]
Thus no shift is lost in the corner argument. For the quadratic comparison, \(D_*'(0)\le-1.7u^3\) and \(D_*''\le5\) are valid in the given radius interval; for example the latter follows already from \(6/k+4+2(u+.413u^3)^2<5\) at k=9 and monotonicity. Integrating Taylor's bound with \(.90Tt\le a\le Tt\) gives the stated saving, greater than .437 at k=9 and .44 at k=10.

This part requires the **prescribed dimension exactly k+1**, the indicated restricted branch, and the ordinary B038 half-pressure initialization. It is not available for arbitrary essential dimension n at a T133 contact. It does not require a dimension-free sharp half value. The separate R141 strengthening to .44 at k=9 was not needed and was not re-audited here.

## 2. Recover T129's rank and curvature gates without half mass

Let \(M=\tau_7\), where the rank-eight ball is already known to attain I. The original source obtains the rank-eight floor through a prescribed-dimensional theorem. It can instead be obtained from the diagnostic just proved.

On a compact subinterval of \((1/2,M)\), the completed diagnostic r is nonincreasing. Extend its graph at M as far as the actual ball pressure \(b_8(M)\). This pressure is between the one-sided slopes by first variation; it is at least the left pressure. The root exists throughout that final vertical segment by the same argument as in `global.tex`. At its endpoint the exact chi ratio gives r=8. Therefore r(v)≥8 before it. Every actual essential dimension satisfies n≥r, so **every off-half winner throughout the aperture has n≥8**.

The ordinary trace stability inequality is
\[
 (n+2)b\le(3-Eq)U.
\]
It follows that \(b/U<3/(n+2)\le.3\). Together with \(I\le c=1/\sqrt\pi\), the dilation support gives
\[
 I''\le-(2-b/U)/I\le-1.7/c<-3
\]
at almost every mass, with nonpositive singular second derivative. Equivalently \(I(1/2+\delta)+1.5\delta^2\) is concave through the endpoints. No value of I at half was used.

Consequently, writing \(D=M-1/2\), \(y=D-\delta\), \(p=I(M)\), for every actual pressure, including at corners,
\[
 3\delta\le b\le.38-3y,\qquad P\ge p+by+1.5y^2.
\]
The zero supergradient at half is supplied by symmetry and concavity; it is not an assertion that I is differentiable there.

I separately checked the refined scalar anchor needed by T129. Using the exact chi recurrence and rational alternating exponential bounds of orders 99/100, the knot lies between masses .574293 and .574294. At those endpoints the respective density-difference intervals are contained in
\[
 [6.4901323,6.4905549]\cdot10^{-9},\qquad
 [-2.2692426,-2.2688200]\cdot10^{-9}.
\]
The rank-eight density throughout exceeds .54973 and the upper pressure is below .38. The quantile brackets were located numerically and then certified by exact rational CDF inequalities; the location step is not the evidence of enclosure.

## 3. T129's geometric matrix bound

The general-mass exterior identity, before averaging, is
\[
 Z_t=e^{-t^2}\exp[-bt+(1-q)t^2/2+\textstyle\sum_i R(t\kappa_i)],
 \quad R(z)=\log(1+z)-z+z^2/2.
\]
Apply log-Jensen to the product of boundary measure with density \(2e^{-t^2}/\sqrt\pi\). Since
\(R(z)\ge z^3/[3(1+3z/4)]\), a second Jensen inequality gives
\[
 1.329X+E\sum_i\frac{\kappa_i^3}{1+\kappa_i}
 \le3b+3\sqrt\pi\log\frac{(1-2\delta)c}{P}.
\]
This formula is valid at general mass. There is no width or half-value premise in its derivation.

The preceding endpoint bounds make its right side <.427. I recomputed T129's degree-five Bernstein coefficients with exact rational arithmetic. They are bounded below by
\[
 .00005750583608,\ .00089074265807,\ .00150775617805,
 .00181755292333,\ .00175085317221,\ .00128720265258.
\]
The logarithmic direction is correct: its argument is less than one, so replacing \(3/c\) by \(3/.56419\) increases the upper bound.

The matrix estimates used next hold without commutation. In particular, from the ordinary centered vector tests,
\((2+X)T^2\succeq b(T+ST+TS)\). Conjugating by \(T^{-1}\) and applying the positive inverse of the Sylvester map with coefficient \(S+I/2\) gives
\((2+X)T\succeq b(I+2S)\). This justifies the directionwise bound used in T129.

If a direction violates \(bZ\prec.8M\), its scalar quantities satisfy \(v\ge .8(1-X)/(2+X)\). The rational function F in T129 is increasing in X after this substitution and decreasing in b. I checked the endpoint value exactly:
\[
 F(.115,v_0(.115),.38)=.4281272799\ldots>.42812.
\]
Hence X<.115 and v>.334. The directional cubic lower bound gives J−m>.1886, whereas the ordinary two-vector stability budget gives J−m<.162. The latter maximum occurs at \(b=\sqrt{2(.115)/3}\). The contradiction proves \(bZ\prec.8M\), so \(M-bZ\succ.2M\). T125's noncommuting block inversion then applies at every such off-half actual core, with no half-value assumption.

## 4. T134: simultaneous loss, not separately spendable losses

The exact algebraic identity is
\[
 \frac{1-ba}{1+at}-E\sum_i\frac{\kappa_i^2}{1+t\kappa_i}
 =\frac{\Lambda+tW(t)}{(1+at)^2}.
\]
After multiplying by t, integrating, and applying exponential Jensen, it yields
\(D(x,b)-D(a,b)\ge N(\Lambda+E_\mu[tW(t)])\). Direct differentiation gives \(D_x(a,b)=N(b+\omega)\). The strict concavity proof of T131's D is valid on this aperture: its key integrated factor is \(5/4+3b\sqrt5/4<2\) for b≤.38. Therefore the strict upper bound in (134.1) follows. Lambda and W share this one budget; they must not each be charged the full right side.

I checked both moment comparisons. The lower comparison mean is enclosed in
\[
 (.5869442710792,.5869442710793),
\]
using rational Taylor remainders for the two Gaussian Laplace integrals. For the upper bound, the joint-density scaling identities give \(E z^4\le6Ez^2\), then
\(4\ge[2-(5/6)p(\sqrt6)]Ez^2\). Since \(a<.378\) gives \(p(\sqrt6)<1/2\), the asserted upper mean is <1.2. With a≤.1, the same argument gives <1.11, as required later.

Both matrix comparisons in (134.2) are valid by Gram/Schur inequalities and conjugation. The noncommuting trace expansion actually gives the stronger corrected estimate
\[
 \Lambda\le b\,\operatorname{tr}[(Z-aM)(M-bZ)^{-1}(Z-aM)],
\]
because the coefficient of Lambda simplifies to exactly 1. The weaker displayed estimate with denominator \(1-b^2a^2\) is consequently safe. These are generalized **mean tensor** eigenvalues, not pointwise principal-curvature bounds.

## 5. T135: the low-pressure bootstrap

All its inputs now hold without half mass. The bound x<b is provided by the verified scalar lower pressure. The starting c_max<2.3 follows from the shared T134 budget and \(M\succeq b(1-X)I/(2+X)\); the numerical contradiction has slack (.60 versus an upper bound below .586).

I rederived both estimates (135.4). For the first, \(H\le2s/b\) implies \(\sum\kappa_i(\kappa_i-a)^2\le s^3+.2s\). The required difference after clearing its denominator is exactly
\(1.14s^3-2.332s^2+.36s+1\), positive in the indicated tail. For the second, the ordinary two-vector stability inequality is general-mass, and the identities
\[
 T=\zeta-a(1-ba)+2a\Lambda,\quad
 \zeta-m^2a=T+a(\operatorname{Var}s-\Lambda)
\]
are exact.

In (135.5), maximizing omega must precede the other substitutions. The two branches split at L=.5; their L-derivatives remain positive. With the stated ordering, all three rounded bootstrap rows pass by exact rational squaring. The unsquared margins at the proposed F bounds are respectively greater than .0005423500, .0002013560 and .0009692411. The lower directional bounds then exclude c_max≥1.66 and c_max≥1.60. Keeping A0 in the last step gives X/b²<1.89. The final G calculation is below 2.91147, hence safely below 2.92.

Thus the complete packet
\[
 Z\prec1.6M,\ M\succ.485bI,\ \Lambda<1.389b^2,\ X<1.89b^2,
 \ G<2.92b^2,\ \zeta<2.10b
\]
is valid at positive T133 contacts with b≤.10. It does not itself exclude those contacts.

## 6. Exactly what still needs a sharp half value

At the selected interior hazard maximum,
\[
 \log\frac{(1-2\delta)c}{P}=\log\frac{2c}{h}<0.
\]
This supplies the **coarse** 3b right side in the exterior budget. Consequently the ordinary geometric proofs of T124–125 and the coarse T126 budgets transfer to the low-pressure selected contact: their old 3.093b upper bound is only weakened by using it instead of 3b. T129 §4's improved numerical bracket >.40 likewise gives the coarse \(\zeta<7.5b\), \(X<9.31b^2\), \(G<17.67b^2\) at such contacts, without the mass-dependent subtraction.

The following distinctions must remain explicit:

| Assertion | Sharp half value needed? | Reason |
|---|---|---|
| Actual hazard maximum; strict knot brackets; T131 positive weights | No | Common hazard interval and lower-end slope argument |
| S98s (s.1), including all-rank lower/upper pressure | No | Scalar chi calculation |
| Rank-eight floor and curvature-3 on the aperture | No | Diagnostic monotonicity from the attained rank-eight anchor |
| T129 §§1–3, T134, T135 | No | Endpoint bound, ordinary stability, actual-contact gates |
| Coarse T124–126 and coarse T129 §4 at a selected contact | No | The hazard logarithm is negative |
| T129 §4: subtraction proportional to the actual delta | **Yes, in its present proof** | Uses P≥c−b delta from I(1/2)≥c |
| T132 §3: explicit half-based b_min | **Yes, in its present proof** | Uses the c-based supporting line at half |
| S98s (s.2), prescribed N=k+1 | No dimension-free half value | Needs its separate ordinary half-pressure/width barrier |

Even T132's older equal-mass selection can avoid the half value: if its lower-end deficit g(0)>0, the right derivative of the normalized gap is \(b_+(1/2)+8g(0)>0\), so the maximum cannot occur there. This observation does not remove the half premise from its stronger b_min formula.

I have found **no unresolved need for the sharp half value in the verified pressure-bridge inputs themselves**. Whether a later signed scalar certificate invokes the optional delta-dependent gain must be checked by its owner. The low-pressure ledgers are not certified by this report.

## Files and validation

Reviewed: S98s, R139, T129, T131–135, T124, T124–125, T126, T120, B048, the rank manuscript and its elementary supplement; geometric identities were checked against the independently developed Sections 10/B manuscript. The report distinguishes proof from finite arithmetic. The polynomial checks are exact fractions, the inverse-series check uses the exponential-series recurrence, and the refined anchor uses exact directed chi recurrences after numerical bracket discovery.
