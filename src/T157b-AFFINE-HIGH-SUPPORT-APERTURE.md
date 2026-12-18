# T157b. A high-support envelope from the trace-matched tangent

Use the smooth convex T133 maximizing contact assumptions of V130, R161 and B120, with \(.15\le b\le.20,\ y=a/b,\ B=ab,\ \Lambda=b^2L,\ \lambda^2=d a^2\). The **necessary** rank bound is
\[
\lambda^2 < \min\{1.323,\ 1.290-.88(y-.84),\ 1.213-1.78(y-.90),\
                 1.105-2.30(y-.95),\ 1.031-2.65(y-.98)\}.
\]
It does not assert a pressure exclusion. The smaller-y bound \(\lambda^2\le2y\) remains available by V129; it already gives the claim for \(y<.65\).

First keep R161's \(\lambda^2<1.33\); the lower comparison \(\lambda^2\ge(1-B)^2/Q\ge1-B\ge.96\) follows by trace Cauchy. With \(C=E(A+sx\nu\nu^\top)\) as in (161.2), V130 gives
\[
 |C|^2\le Q+.04\cdot2.07<1.063,\qquad
 .988<a\,\mathrm{tr}\,C\le1+.04y(\sqrt{2.07}-y)<1.021 .
\]
In the first inequality retain \(Q\le1-b^2y,\ |C|^2\le Q+b^2\cdot2.07\) before increasing b. The trace lower bound is R161 §3. Thus \(|C^\circ|^2<1.063-.988^2/1.37<.36\) and \(\operatorname{tr}C/n<.20\cdot1.021/.96<.213\) where \(n=d+1\). Repeat the Young steps in R161 §3 without any assumption \(\lambda^2\ge1.33\). Only the coefficient of L changes, giving
\[
 V_*/b^2\le V\le1.219 V_A+2.27 L.
\]
Indeed \([1.063+.36/.25+.4\cdot.213+.213^2/.15+.99+.516+.516^2/(4\cdot.96\cdot3.03)]/1.95<2.267\). Here \(V_A=\lambda^2-1+B-b^2 L\) and \(V_*\) is T157's optimal tangent residual.

Set \(E_0=1-y-.118b^2\). By B120 with V130's \(Z\preceq.73 M\),
\[
 0\le L\le1.733 E_0,\qquad W(1)/b<(1+b/\omega)E_0-bL/\omega,\qquad
 .657\le\omega\le.76,
\]
since \(1.73/(1-.04^2)<1.733\) and R159 controls \(\omega\). Also \(M\succeq gb(I-S)\) with \(g=.487\) by S80 and \(Q>.949,\ 1/2.051>.487\). Apply T157 (157.2) in R161 §4 form at
\[
 w=\begin{cases}1.67-1.50y,&y\le.80,\\ 2.263-2.25y,&y>.80,\end{cases}\quad
 e=(1/g+b)(1-w)^2,\quad \epsilon=(1+by)(y/g-1)w^2 ,
\]
\[
 D=1+2w(y/g-1)+w^2[1-(2+by)y/g],\qquad
 C_1=(1+gb)^2,\qquad J=C_1D+e(y-g)[2+b(g+y)].
\]
For \(X=\lambda^2-1\) this forces
\[
 C_1[X+B-\epsilon(1-B)-e(1+b/\omega)E_0-(Db^2-be/\omega)L]
 -J b^2[1.219(X+B-b^2L)+2.27L]\le0.
\]
Here \(J>0\) and the left side increases strictly in X. It is strictly positive at **each** of the five proposed upper bounds on X, a contradiction unless X lies below all five.

These last scalar signs can be checked by a bivariate coefficient transform only. In y and b take tensor Bernstein coefficients of degrees 7 and 9, over the full b range with y cut at \(.65,.72,.76,.80,.84,.89,.93,1\). For each of the five target expressions use both \(L=0,1.733 E_0\) and both \(\omega=.657,.76\) since the expression is separately affine in \(L,1/\omega\). The possible formal reversal of the two L endpoints at infeasible parameters is immaterial. Under affine rescaling to unit intervals replace each monomial of degree i by \(\binom ji/\binom ni\) at index j in degree n separately in each variable. The minimum coefficients over all y strips are bounded below by \(.75879,1.01784\) for \(J,C_1-1.219b^2J\) and respectively \(.00478,.00327,.00479,.00142,.00225\) for the five target expressions. This proves the bound.