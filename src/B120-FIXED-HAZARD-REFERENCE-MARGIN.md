# B120. The actual reference radius leaves a fixed exterior margin

Retain the T133 maximizing paired contact and the known bands B118–B119. Write \(x_{\rm ref}=1/R\) (not the curvature skew \(x\)), \(a=1/U,\ y=a/b\), and \(\varepsilon_{\rm ref}=x_{\rm ref}/b-y>0\). Then
\[
 \frac{x_{\rm ref}}b\le\frac1{1+.132/k}<1-.118 b^2,\qquad 9\le k\le45.
\]
In all the damping and centered cubic bounds of B119 one can replace \(1-y\) by \(\varepsilon_{\rm ref}\). Thus \(T<3.516\,\varepsilon_{\rm ref}\). In the smaller band of R159/B116 the coefficients \(2.811,\ 2.284,\ 16.53\) also multiply \(\varepsilon_{\rm ref}\) instead of \(1-y\) in the respective bounds for \(T,L,d a^2-(1-ab)\). This is a necessary restriction and does not close the paired-normal comparison.

## 1. Locate the crossing strictly past the baseline

Use S98s §1: \(u=1/\sqrt k,\ v=1/\sqrt{k+1}\), \(B(w)\) is the baseline \(Z(w,B(w))=0\) and \(Z_t=1/D\). On \([B(w),B(u)+.2u^3]\) use its \(-D_{wt}\le1/3+.28u^2,\ B'<.343,\ A(w)\ge e^{-u^2/6}\). R139 gives \(\beta-L\ge w^2/15\). At \(t_0=B(u)+.066u^3\), the w-average of \(D_w(w,t_0)\) is at least
\[
 u^3\left[e^{-1/54}(9/10)^{3/2}/15-(1/3+.28/9)(.066+.343/4)\right]
 >.00055u^3 .
\]
Indeed \(D_w(w,B(w))=A(w)w(\beta-L)\); average \(B(u)-B(w)\le .343(u-v)/2\le .343u^3/4\). The strict lower sign even follows from \(e^{-1/54}>53/54\) and \(\sqrt{.9}>.9486\). Thus the ordered crossing occurs at \(t>t_0\), since \(D(u,t_0)>D(v,t_0)\). For \(t\ge B(u)\), \(D(u,t)\le D(u,B(u))\le1\) by positive pressure, so at the crossing \(Z(u,t)>.066u^3\). It follows that \(b_k R_k=R_k^2-(k-1)>1+.132/k\).

## 2. The ratio increases along the fixed-hazard chord

Keep the knot hazard fixed and vary \(\widetilde b\in[b_{k+1},b_k]\). The real inverse radius \(x(\widetilde b)\) is T133's diagnostic; all along the chord \(x(\widetilde b)\le1/R_k<1/\sqrt k<b_{k+1}\le\widetilde b\) by R139 and monotonicity. Differentiate \(D(x,\widetilde b)\) at constant hazard in T134 coordinates. With \(\mu\) formed using \(x\) in place of a, the exact derivative is
\[
 x'(\widetilde b)=\frac{x+E_\mu(1/t)}{\widetilde b+\omega}.
\]
The derivatives follow directly by differentiating the exponent and exchanging the positive integrals: \(D_x=N(\widetilde b+\omega)\), \(-D_b=N(x+E_\mu(1/t))\). B119 gives \(\omega<.76\) on this entire chord by its scalar ratio proof and \(x\le\widetilde b<.349\). Cauchy gives \(E_\mu(1/t)\ge1/\omega\), so \(\widetilde b x'-x>0\). Thus \(x(\widetilde b)/\widetilde b\) is increasing. Its upper endpoint is \(1/(b_kR_k)\) which proves the first bound. Since \(b\le(1+.413/k)/\sqrt k\), the relative saving is stronger than \(.118 b^2\): \(.132/[(1+.132/9)(1+.413/9)^2]>.118\).

## 3. Spend the smaller exterior budget

The T134 exact loss, with B119 damping, reads
\[
 W(1)/b<(1+b/\omega)\varepsilon_{\rm ref}-(b/\omega)L .
\]
Repeat the B119 or B116 square completion to get their claimed T bounds with \(\varepsilon_{\rm ref}\). For the sharpened L bound with \(Z\preceq cM,\ bc<1\), T134 (134.2) yields
\[
 W(1)\ge\frac{(1-bc)(1-(ab)^2)}{b(1+c)}\Lambda.
\]
Use this in the exact loss above. The denominator in the resulting bound on \(L/\varepsilon_{\rm ref}\) is \(b(1+c)/\omega+(1-bc)(1-(ab)^2)\), which dominates \((1+b/\omega)(1-(ab)^2)\) since \(\omega<1\). Therefore \(L/\varepsilon_{\rm ref}\le(1+c)/(1-(ab)^2)\le2.284\) with \(c=1.28\) and \(b\le.20\). B116 §2 then carries over without changing any of its constants. No substitute for that stronger operator input is asserted above .20.

**Independent review.** Transport cold-read the pressure derivative and entire chord scope, the baseline lower gap, and the sharpened L coefficient. The simple rational baseline margin is greater than .00055755.