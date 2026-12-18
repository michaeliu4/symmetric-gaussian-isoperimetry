# G111. A logarithmic support price

Use V67's ordinarily even-volume-stable compact smooth stationary core in rank \(n=d+1\), with \(b_0\le b\le b_1,\ b_0>0,\ H=u-b,\ u\ge b_1\). Write \(q=|A|^2,\ U=Eu,\ D=(1-Eq)/b\). Choose \(R\ge U\); for example \(R^2\ge d+b_1 R\) suffices when \(R>0\). Here R is a bound on the **mean support**, not a bound on \(\max |x|\). Set \(J=d+(R+b_1)^2\).

Then
\[
        D\ \ge\ E\frac1u+\frac4{b_1 J}\operatorname{Var}(u).        \tag{111.1}
\]
In fact let \(a=\exp(E\log u)\le U\). Stability on \(\log(u/a)\) and \(D_\gamma u=(1-q)u-b\) give
\[
 E(1+q)\log^2(u/a)\le E|\nabla\log u|^2
 = E\left[\frac{D_\gamma u}{u}\right]
 = b(D-E(1/u)).
\]
Pointwise \(|\log(u/a)|\ge2|u-a|/(u+a)\) by differentiating. Cauchy gives
\[
 (u+a)^2\le (u+R)^2 \le \left(1+\frac{(u-b_1)^2}{d}\right)J
 \le (1+q)J.
\]
Consequently the left side is at least \(4E(u-a)^2/J\), proving (111.1). More precisely the variance remainder includes \(4(U-a)^2/J\) and the discarded secant gap.

Thus V67's scalar price (67.2) can be retained, but with
\[
 -\Lambda b_1 J/(4n)\le C\le0,\qquad
 \mathcal B(u)=A+B(u-U_c)+C\left(\frac1u+\frac{4(u-U_c)^2}{b_1J}-.4\right).    \tag{111.2}
\]
Indeed apply (111.1) to the RHS of the uncentered bound with \(C\le0\), then use
\(\operatorname{Var}(u)=E(u-U_c)^2-(U-U_c)^2\).
The positive correction \(-4C(U-U_c)^2/(b_1J)\) is paid by the negative trace term \(-\Lambda(U-U_c)^2/n\). This retains the full reciprocal on a ray, not its supporting line. No partition of the unknown mean is needed. It is not a pointwise domination of the former price everywhere: the variance coefficient changes too. The gain targets small support relative to the mean.

In G105 the clearing factor already includes u, so this substitution preserves both degrees. With \(R=U_*\), only the spectral sign for C and the L-coefficient in the radial comparison change. If \(rJ_{\rm code}=r^3(r+4)^{20}\), the reciprocal piece contributes \(-C\, rJ_{\rm code}\) to the cleared L-coefficient. This lemma itself uses no free line or scalar calculation; applying G105 still uses the separate free-line hypothesis.

**Internal review.** The coordinator checked the centered logarithmic variance, drift and negative-price compensation. The lemma is independent of the scalar radius comparison; no complete new rank is inferred from it alone.
