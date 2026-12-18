# B057. Rank-matched rigidity of large compact convex half-mass cores

**Proposition (restricted).** Suppose a minimizer for the ordinary centrally symmetric fixed-dimensional Gaussian isoperimetric profile at mass \(1/2\) has a smooth, compact, convex essential factor of rank \(n=d+1\), \(d\ge78\), satisfying \(H=u-b\) with \(0<b\le .06454\) on that convex side. Then the factor is a centered round ball. This is a classification in the specified geometric class, not the assertion that a fixed-dimensional minimizer belongs to the class. The proof uses ordinary stability and no extra free coordinate. It does not rely on the Chen or Viana comparison for the full profile.

## Geometry and comparison

Work on the essential factor with Gaussian boundary probability \(E\); its own rank profile value is the original minimum, since any improvement could be padded to the original ambient space. T129 §4 transfers the inverse-regression stability estimate to this ordinary setting using B053. By G122 and G123 the normalized pressure \(b\sqrt d\) is below .438. B038 gives \(b\ge b_*\), the pressure of the rank-\(n\) half-mass ball. Use the definitions of \(R,h,k,f,f_*,S,Y,L,W,\delta\) in G125, with tilt \(1.5b\) as written there. Write \(\mathcal P\) for the actual perimeter and \(p_*\) for the rank-\(n\) half-mass ball perimeter, so \(0<\mathcal P\le p_*\).

Here is the complete scalar dispatch for the bound
\[
 \alpha^2 W(s,\alpha,b)\ \ge\ \frac12 a\delta(s,b)(\alpha^2-a^2),
 \qquad a=d^{-1/2}.
\]
* \(s<.8\), all \(\alpha\): G126; \(\delta=0\).
* \(.8\le s\le1.2\), \(\alpha\le.35\): G125.
* \(.8\le s\le1.2\), \(\alpha\ge.35\): B056 gives \(W>.0025\), and G125 gives \(\tfrac12 a\delta\le .19/78<.0025\), so the claim also holds when \(\alpha<a\) (then the right side is nonpositive).
* \(1.2<s\le1.65\), all \(\alpha\): B056; \(\delta=0\).
* \(s>1.65\), all \(\alpha\): B055; \(\delta=0\). For the upper excess of \(p_*/c_*\) there use the sharper \(\log(p_*/c_*)\le a^2/18+a^4/162\) from G122, which gives \(p_*/c_*-1<.05566a^2\).

Sum over \(\alpha_i=\kappa_i/s\), where \(s=\sqrt{\sum\kappa_i^2}\). At \(s=0\) take any nonnegative vector with \(\sum_i\alpha_i^2=1\); the \(S,Y\) values there do not depend on the choice. The right side cancels exactly because \(\sum_i(\alpha_i^2-a^2)=1-da^2=0\). Thus \(E\sum_i\alpha_i^2 W_i\ge0\). The weighted AM–GM bound on the signed normal integrals gives \(E\sum_i\alpha_i^2Y_i\ge p_*/\mathcal P\). Indeed the two nonnegative integrals bound each mass divided by perimeter, and both weights \(p_*\pm .75b\) are positive. In particular
\[
 E\sum_i\alpha_i^2 S_i \ge L(p_*/\mathcal P-1)\ge0 .
\]
The refined T126 stability estimate, drift term and centered support price, assembled in G121, give the reverse inequality with strict inequality unless the core is round. Strictness follows already from \(b(E f)^2/U>b(E f)^2/R\) unless \(U=R\); \(E f>0\), and \(U=R\) means that both \((E u)^2\le E u^2\le E|x|^2=d+bU\) are equalities. Then \(x=u\nu\) and \(u\) is constant, hence the compact convex boundary lies on its centered sphere. This proves both the exact value within the stated minimizing class and the equality assertion.

## Nonnegative signed pressure cannot occur in this class at half mass

In fact let a centrally symmetric smooth compact convex essential chamber of rank at least three have \(H=u+\lambda\), \(\lambda\ge0\). Its support is strictly positive because it contains a ball centered at zero. Hence \(H>0\). With \(B=A/H\) and \(D=\Delta-\nabla_{x^\top}\), the Gaussian Simons formula and its trace give
\[
 (D+2\nabla\log H\cdot\nabla)B
   =\lambda H(B^2-\operatorname{tr}(B^2)B).
\]
Pair with \(B\) and integrate in \(H^2\,d\gamma_{\partial K}\). Since the eigenvalues of \(B\) are nonnegative and sum to one, weighted Cauchy gives \(\operatorname{tr}B^3\ge(\operatorname{tr}B^2)^2\). The left integral is \(-\int|\nabla B|^2H^2\,d\gamma_{\partial K}\), so \(B\) is parallel. At a point of outer contact with a containing sphere, \(A\) is positive definite by the second-derivative comparison; parallelness makes \(B\) positive definite everywhere. Its eigenvalues agree: if two differed the eigenspaces would be preserved by the connection and their mixed sectional curvature would be zero, contrary to the positive product of principal curvatures by Gauss. Thus \(A=H\,\mathrm{Id}/d\), and Codazzi makes \(H\) constant when \(d\ge2\). The chamber is a centered sphere by central symmetry. At half mass its radius is strictly above the chi mode, so \(\lambda=d/r-r<0\), a contradiction.

**Checks and scope.** A separate worker cold-read G125 and G126; the coordinator independently replayed G126's exact polynomial inequalities and the B055/B056 complements. These are finite scalar checks inside a geometric argument (normal tubes, Simons, and ordinary stability), not a census of sets. The barrier for general fixed-dimensional minimizers is to force this class or supply a new geometric comparison without it. Even smooth compact convex cores not meeting the pressure/rank hypotheses are not covered by the first proposition. Off-half transfer is tracked separately.

**A rank-only corollary in the same geometric class.** If the smooth compact convex essential factor has rank \(n\ge960\), its half-mass pressure need not be separately assumed. The preceding argument forces negative signed pressure. The ordinary cap of T124 (§1, R27 calculation) then gives \(b\le2/\sqrt{d+2}\le2/31<.06454\). Thus the main comparison applies. By G127 §3 at \(\Delta=0\), an exact ball of rank \(n\ge960\) cannot be minimizing in a larger ambient rank because the rank-\(n+1\) ball has a strictly smaller half perimeter. See the G123 erratum for the corrected (still strict) last quadratic in that inherited exclusion.
