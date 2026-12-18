# Independent audit: the actual maximizing contact

Date: 17 December 2026. Scope: analytic reduction from any strict dimension-free profile deficit to a single actual adjacent-rank maximizing contact, with its own mass, pressure, dimension and tube weights. This report does not audit the later pressure certificates or the return to prescribed dimensions.

**Follow-up:** `pressure-bridge.md` now verifies S98s/R139 and T129–135, including a new half-free rank-eight/curvature-3 argument. Its conclusions supersede the missing-S98s status recorded below. `global.tex` includes that new curvature lemma.

## Verdict

**The analytic reduction is valid under explicit, separately proved geometric and scalar inputs.** I rederived its exterior inequality, diagnostic differential identities, singular-pressure argument, corner selection and positive-weight normal comparison. I found no substantive contradiction in T133/T240/V249/G289 on this interface. The proof can be shorter and its hypotheses weaker than the baseline assembly suggests: ordinary strict concavity suffices here; neither the sharp half value nor the curvature-3 estimate nor a rank-eight lower dimension bound is needed to select the contact.

`global.tex` contains a standalone self-contained *conditional* proof module. It does not present the imported inputs as proved by the contact argument. The initial seven-page version compiled cleanly; the expanded version is recompiled after the pressure-bridge addition.

## Inputs actually required

1. The already independently checked finite-attainment/convex-factor result in the earlier manuscript, Sections 10 and B (see the finite-attainment proof in the article). Every off-half dimension-free winner has a smooth compact convex essential factor, up to Gaussian lines; it remains minimizing after adding lines. The needed ordinary variation formulas are
   \[
   Eq\le1-b/U-2\operatorname{Var}(u)/U^2,\quad
   U^2\le n-1+bU,\quad bU\le2,\quad(n+1)b^2\le4,
   \]
   and at twice differentiability masses
   \(I b'\ge2-b/U+2\operatorname{Var}(u)/U^2\).
   The first-variation pressure of every winner lies in the completed slope interval. I checked the signs against the source's `eq:10.1`, `eq:10.2`, `eq:B.rank-identities`, `eq:B.rank-estimates`; the rank identity is ordinary stability, and is not an unauthorized spare-line test.
2. The scalar integer-rank diagram: transverse adjacent crossings \(\tau_k\downarrow1/2\), candidate rank \(k+1\) to the left and \(k\) to the right, \(J(1/2)=1/\sqrt\pi\), and candidate pressures tending to zero at half. The scalar §2 of `RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT.md` is the relevant source. Its projective §1 is **not** imported. I did not certify anew every special-function estimate in the scalar §2 proof.
3. An independently established outer interval \(I=J\) on \([\tau_8,1)\), and the numerical anchor \(J(\tau_7)>.549\), \(b_8(\tau_7)<.38\). These remain the half/outer reader's responsibility. The passage from the endpoint to the pressure cap uses the **left** slope at \(\tau_7\), not the rank-seven slope on the right.
4. The optional scalar pressure bounds
   \[
   1/\sqrt{k}<b_{k+1}(\tau_k)<b_k(\tau_k)
   \le(1+.413/k)/\sqrt{k}
   \]
   are used for the additional range \(b/2\le1/U<1/R<b\), and the later cutoff \(k\le16\) after \(b>.25\). They are not needed for Theorem 1's strict knot pressure bracket or for the positive tube weights. For the latter, the actual dimension cap itself supplies the necessary aperture: n >= k+1 gives b <= 2/sqrt(k+2), hence b times the rank-(k+1) pressure radius is at most 2. T240/V249/G289 attribute these bounds to S98s. **I did not obtain the original S98s proof in the supplied files, so these remain an explicit unverified scalar dependency in this module.** For the final cutoff alone, the exact 17/18 upper endpoint from B152 and monotonicity of candidate pressures suffice instead.

No finite-attainment-at-half theorem is used.

## Reconstructed analytic chain

**Exterior diagnostic, including strictness.** For a convex core at its own mass \(v\), curvature-weighted Jensen gives
\[
 E\sum_i\frac{\kappa_i^2}{1+t\kappa_i}
 \le\frac{Eq}{1+tEq/(U-b)}\le\frac{U-b}{U+t}.
\]
Integrating the logarithmic normal Jacobian and then applying Jensen to its exponential yields
\[
 D(1/U,b)\le(1-v)/I(v),\qquad
 D(x,b)=\int_0^\infty e^{-bt-t^2/2-(1-bx)\int_0^t z/(1+xz)\,dz}\,dt.
\]
At a deficit the support is nonconstant, since a constant support on a smooth convex body containing the origin forces a centered sphere. The variance term therefore makes the inequality strict. This is a strictness argument about the actual winner, not about arbitrary scalar real ranks.

Direct differentiation gives \(D_x>0,D_b<0\). The completed pressure graph contains \(b\in[-I'_-(v),-I'_+(v)]\). Approaching its lower endpoint from differentiability masses and using \(1/U\ge b/2\) gives \(D(0,b)<(1-v)/I(v)\), uniformly strictly at the limiting lower pressure. The strict inequality persists up the vertical jump. At \(x=1/b\), the cubic Taylor lower bound gives \(D>.94>.5/.549\). Thus the equation \(D(x,b)=1/h\) has exactly one smooth diagnostic root with \(0<x<1/b\) throughout the completed graph.

Set \(R=1/x\), \(r=1+R(R-b)\). Exterior comparison gives \(R\le U\) and \(r\le n\), strictly at a deficit.

**The singular part matters, and has the correct sign.** Varying \(R\) at fixed scalar \(R(R-b)\) gives the exact integral identity
\[
 -x^2D_x+(2-bx)D_b=-1+bD.
\]
This use of a real chi parameter is an identity only. With
\(e=b'-(2-bx)/I\ge0\), the mass derivatives are
\[
 x'+x^2/I=(-D_b/D_x)e,\quad
 -r'=[R+(2R-b)R^2(-D_b/D_x)]e.
\]
At a deficit \(e>0\) almost everywhere, since \(R<U\). To justify monotonicity beyond almost-everywhere derivatives, complete the pressure graph and use \(t=v+b\). Both coordinates are Lipschitz. Where \(\dot v>0\), the one-dimensional area formula transfers the mass identities. Where \(\dot v=0\), the hazard derivative is zero, so \(\dot x=(-D_b/D_x)\dot b\ge0\) and \(\dot r\le0\). Consequently \(r\) is nonincreasing through jumps and Cantor-type pressure variation, and strictly decreases across every nonempty deficit mass interval. Omitting this graph argument would leave a genuine logical gap; the existing T133 argument does include it, and the module supplies the precise change-of-variables justification.

**All-mass and endpoint selection.** Put \(M=\tau_7\), \(c=1/\sqrt\pi\). On \([1/2,M]\), both perimeters exceed .549, and every pressure is at most .38. Thus
\(h'=(h-b)/(1-m)>0\) uniformly, so both hazards are bi-Lipschitz. Work on their common hazard interval \([2c,h_J(M)]\). The inverse masses satisfy \(v\ge w\), and
\(g=\log((1-w)/(1-v))\ge0\), with zero at the upper endpoint. If the half hazards differ, the actual lower-end mass is \(v_0>1/2\): actual pressures near it have a positive lower bound, whereas the candidate pressure tends to zero. Therefore \(g'>0\) near the lower endpoint. A deficit at half itself is covered. A positive maximum is interior regardless of whether the half values agree.

On a rank-\(j\) arc,
\[
 g'=1/(h-b)-1/(h-b_j),\qquad \operatorname{sgn}(g')=\operatorname{sgn}(j-r).
\]
The sign can pass only from negative to positive. A positive interior maximum would force a positive constant interval, contradicting strict decrease of \(r\). At a maximizing knot \(w=\tau_k\), every value on the actual pressure segment satisfies \(k<r<k+1\); an endpoint violation would force a constant interval on the corresponding side. This is stronger than a condition on a specially chosen actual slope.

For **every actual winner at the selected mass**,
\[
 b_{k+1}(w)<b<b_k(w),\quad R_k(w)<R<R_{k+1}(w),\quad R<U,
 \quad k+1\le n\le4/b^2-1.
\]
At a positive displacement \(I(v)<J(v)\). The outer equality therefore yields \(w<v<\tau_8\), hence \(k\ge9\). This is the precise reason rank 8 is excluded; equality at the knot alone would not be sufficient without the outer interval.

**Positive weights and correct mass.** The module derives positive secant coefficients explicitly. At fixed actual pressure, let the rank-\(k\) and rank-\(k+1\) pressure-sphere masses be \(m_k<w<m_{k+1}\), with densities \(P_i\). The gamma integral proves monotonicity \(P_k>P_{k+1}\) in the pressure aperture already supplied by the actual dimension cap; together with \(D_k>D_{k+1}\) this yields \(a=C-\gamma/2>0\) and \(\gamma>0\) from the two-node linear system. Concavity at the two node masses and increasing chi hazard give
\[
 C-\gamma(w-1/2)\ge J(w),\quad 0<\gamma<h.
\]
Since \(J(w)-I(v)=h(v-w)\), the surplus at the actual mass is strictly positive:
\[
 C-\gamma(v-1/2)\ge I(v)+(h-\gamma)(v-w)>I(v).
\]
Exterior normal coordinates are exact. Interior coordinates up to the first focal point overcount the volume by the area formula, with positive weight. Thus \(E Y>1\) for the actual maximizing body. A later certificate must prove the opposing inequality for this body and these weights; a result only at equal mass or on scalar spheres is not a substitute.

## Integration cautions and unresolved dependencies

- The contact theorem proves no low-pressure exclusion, no dimension-48 cap, and no final finite ledger. Those must be checked on this same contact. An existential ambient-dimension witness alone cannot be used to replace its actual minimizing factor.
- The scalar pressure lower bound is necessary for the often-used inequality \(x<b\). The initial root construction proves only \(x<1/b\). Under \(b>1/\sqrt{k}\) and \(r>k\), one obtains \(R>\sqrt{k}\) and hence \(x<b\). This dependency is explicit in the module.
- The half-value bypass gives \(\log((1-2\delta)c/P)=\log(2c/h)<0\) at the selected contact. It does **not** give T129 §4's stronger negative term proportional to \(\delta\). Any downstream use of that sharper term still requires a separate half-value proof. This audit does not clear those downstream uses.
- The current equality argument uses a strict tangent inequality even at v=w. See the article, Definition 7.3 and §§7.6–7.10, and the supplement, Lemma 5.4. The earlier derivation here concerns positive displacements only.
- The outer comparison and ordered-crossing diagram remain external premises of the analytic reduction. The all-rank scalar pressure bounds are separate downstream premises only. The module's validity is a proof of the implication, not certification of those premises or the full theorem.

## Source record

Local sources read: INDEPENDENT-PRESCRIBED-VALUE-ASSEMBLY, T133, T240, V249, G289, T131, T132 and the indicated independent finite-attainment manuscript. The following two files were checked at the source snapshot `base-edition`.

- `RANK-SCALAR-AND-ENVELOPE-MANUSCRIPT.md`, blob `1dbd764760c8d8192e0c004a64e28cde83256c55`; only §2 is relevant here.
- `T129-OFF-HALF-INVERSE-REGRESSION-APERTURE.md`, blob `950e977ee1799f6aecc58b93ab58498f774f5c4e`; checked the pressure orientation and the distinction between its endpoint-based aperture and its half-dependent §4 gain.

The original S98s pressure-bound proof was not present in the supplied source inventory when this audit was written. The reporting of its estimate by three prior audits is not treated as an independent verification.
