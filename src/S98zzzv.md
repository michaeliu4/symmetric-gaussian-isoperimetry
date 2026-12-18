# S98zzzv. Skew freedom on each radial slice

**Scope.** On any smooth compact oriented stationary core in S98zo notation, the three skew moments below vanish separately at almost every radius. This is an exact geometric identity, not a positivity or exclusion claim. No symmetry of the frame, high odd-mode estimate, strict convexity or distributional regularity of the radius is necessary. For expressions including a reciprocal assume positive support as before.

## 1. Conditional cancellation

Write \(Y\) for position, \(u=Y\cdot\nu,\ A=d\nu,\ H=u-b,\ X_* =a\Pi Y,\ p=au,\ \epsilon=a^2,\ L=\epsilon(|Y|^2-E|Y|^2),\ B=b/a,\ r=1+BL/4\), with positive a constant. For
\(Z=(p-r)/\epsilon,\ W=a\nabla Z/p^2\),
\[
 \nabla L=2aX_*,\qquad
 AX_*=\nabla p=a(p^2 W+BX_*/2).
\]
For every constant skew matrix J we claim the conditional expectations
\[
 E[X_*\cdot J\nu\mid L]
 =E[p X_*\cdot J\nu\mid L]
 =E[p^2 W\cdot J\nu\mid L]=0.                                 \tag{V.1}
\]
First \(J\nu\) is tangent, and its ordinary divergence is zero by \(\operatorname{tr}(JA)=0\); its weighted divergence is **not** identically zero, but
\(\operatorname{div}_\gamma(J\nu)=-Y\cdot J\nu=-X_*\cdot J\nu/a\).
Taking the weighted divergence of \(\psi(L)J\nu\) and integrating shows
\(E[(2\epsilon\psi'-\psi)X_*\cdot J\nu]=0\). For every continuous function F on the compact range interval of L, the linear equation \(2\epsilon\psi'-\psi=F\) admits a \(C^1\) solution there, for example
\(\psi(v)=e^{v/(2\epsilon)}\int_0^v e^{-t/(2\epsilon)}F(t)\,dt/(2\epsilon)\).
This proves the first cancellation by equality of finite signed measures, including possible atoms.

Second,
\(\operatorname{div}_\gamma(\Pi JY)=b\nu\cdot JY=-b X_*\cdot J\nu/a\)
and \(X_*\cdot\Pi JY=p X_*\cdot J\nu/a\). Apply the weighted divergence identity to \(\psi(L)\Pi JY\) and use the first cancellation. This gives \(E[\psi' p X_*\cdot J\nu]=0\), proving the second.

Third, Codazzi gives \(\operatorname{div}_\gamma A=\nabla H-A\Pi Y=0\) and \(\operatorname{tr}(AJA)=0\) by skewness. Therefore
\(\operatorname{div}_\gamma(AJ\nu)=0\).
Test with \(\psi(L)\) again, and use \(AX_*=a(p^2W+BX_*/2)\) and the first cancellation. This proves (V.1). The last cancellation can also be obtained by applying the first divergence calculation to \(\psi(L)p J\nu\) and using both previous moments. No division by \(|\nabla L|\) occurs.

## 2. Optional transfer between normal and tangent prices

In S98zzzb let \(X=X_*\) just in this section, \(D=|X|^2,\ H_0=KY-\nu/(ap),\ N=(\nabla H_0)^\top\nu,\ P=\Pi\nabla H_0\). The exact pointwise identity
\[
 pN+PX-a\Pi H_0=p(K^\top-K)\nu
\]
follows by substituting \(N=\Pi K^\top\nu+W+B X/(2p^2)\) and \(PX=\Pi KX-pW-BX/(2p)\). Thus for any bounded Borel functions f,g,k of L, with
\(Q=f p^2 W+(g(p-r)+k)X\), we may subtract
\[
 B (K^\top-K)\nu\cdot Q
 =B N\cdot Q+(B/p)(PX-a\Pi H_0)\cdot Q
\]
at zero integrated cost, by (V.1). In particular the coefficients f,g,k are independent, without a derivative loss or a transition price at a jump. They may **not** be chosen afresh depending on p at a fixed L.

For example in the \(U=V=0\) form of S98zzzb §2, put \(c=B^2/(4R),\ d_0=\epsilon B^2/(4\tau)\). Instead of its two column prices one can take
\[
 c|hX-\theta p^2W-Q|^2
 +cD|Q|^2/p^2
 +d_0|\sigma p^3 K^{-\top}W-phKX+Q/p|^2 .                    \tag{V.2}
\]
These are simply the three independent completions against \(R|N|^2,R|P|^2,\tau|H_0|^2\), respectively. Consequently the whole tangential square is spent in this version and cannot also be used for the V204/213/215 gains. Alternatively, for the same radial functions one can retain the shift against the projected skew column without expansion, or split it algebraically in any proportions at each point **after** subtracting this single zero integral. No shifted odd Schur gain or budget is used.