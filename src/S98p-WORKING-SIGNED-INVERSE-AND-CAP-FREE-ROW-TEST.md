# S98p. Indefinite normal regression and a cap-free pressure-row identity

Consider the adverse orientation \(H=u+b,\ b>0,\ U=Eu>0\) of an ordinarily even volume-stable Gaussian boundary. Use the ambient symmetric matrices
\[
 T=E x\nu^\top,\quad S=E\nu\nu^\top,\quad M=EA=T+bS,\quad Z=EA^2=E q\nu\nu^\top ,
 \quad q=s^2=|A|^2,\quad X=1-Eq,\quad C=2+X .
\]
Remove inactive axes as in S2; T is invertible, not necessarily definite. As in T114 §1 take its regular-locus cutoffs, ordinary first variation, \(E(1+|x|^2)(1+q)<\infty\), and, for the final norm estimates, \(Es^3+EK<\infty\), \(K=|\nabla A|^2-|\nabla s|^2\). The latter follows from the V26 §1 auxiliary center when \(T\ne0\) and the q-weighted cutoffs hold, with no need of uniform constants (use \(a=\operatorname{tr}T^2>0,\ \chi=\nu\cdot Tx/a\) for the fixed boundary). There is no convexity, compact smoothness, or spare-line hypothesis.

## 1. The cap-free row

Write \(S_h=E h\nu\nu^\top,\ Z_h=E qh\nu\nu^\top\) and \(R=S_h-DT\) for any constant matrix D and bounded even scalar h with bounded gradient. Then
\[
 E(1-q)h^2\le E|\nabla h|^2-b\,\operatorname{tr}(DTD^\top)
 +X\|R\|_F^2+2R:(Z_h-D(M+bI)).                                      \tag{p.1}
\]
Indeed test ordinary stability on the entries of \(F=(h\nu-Dx)\otimes\nu-R\). The sum before centering is the odd quadratic form on \(h\nu-Dx\), hence
\[
 E|\nabla h|^2-E(1-q)h^2-2bD:S_h+b\operatorname{tr}(DTD^\top),
\]
using \(\mathscr D\nu=-q\nu,\ (\mathscr D+1)x=-b\nu\). Centering adds
\(2R:[S_h+Z_h-D(2T+bS)]-(2-X)\|R\|_F^2\), by integrating the drift of \(x\otimes\nu\). Collect terms. These tests use polynomial growth and ordinary cutoffs only; an approximation error in a mean is corrected by a fixed compact unit-mean even bump.

In particular for \(h=1,\ D=M\), putting \(R=S-MT,\ C_A=Z-M^2=E(A-M)^2\succeq0\), one obtains
\[
 X(1-\|R\|_F^2)\le -2b\,M:S+b\operatorname{tr}(MTM)+2R:C_A .           \tag{p.2}
\]
The coefficient of \(\|R\|^2\) in the remainder is **X** rather than \(2+X\). A potentially useful alternative \(D=Z_h(M+bI)^{-1}\) cancels the final pairing in (p.1) whenever that inverse exists; it can be large near negative eigenvalues \(-b\).

## 2. Signed Schur inversion

Assume \(C>0,\ L=I-XS-C Z\succ0\). These are covariance conditions, not principal-curvature bounds. Then \(M+bZ\) is nonsingular and
\[
 E(1-q) h^2 \le E|\nabla h|^2
                - b\,\operatorname{tr}\big[Z_h(M+bZ)^{-1}Z_h\big]
 \le E|\nabla h|^2+C\,\operatorname{tr}(Z_h L^{-1}Z_h).                 \tag{p.3}
\]
For \(h=1\) completing at M gives
\[
 X\le -b E\operatorname{tr} A^3
 + b E\operatorname{tr}[A(A-M)^2]+b^2\operatorname{tr}(ZM^2)
 +C\,\operatorname{tr}\big[(C_A-bMZ)L^{-1}(C_A-bZM)\big].               \tag{p.4}
\]

Here are details avoiding an order inversion across zero. For every symmetric matrix Y and positive semidefinite H with \(I-H^{1/2}YH^{1/2}\succ0\), define
\[
 \mathcal R_H(Y)=Y(I-HY)^{-1}.
\]
It is order preserving in Y on this convex domain: the differential is \((I-YH)^{-1}dY(I-HY)^{-1}\). The very same formula for order in **H with Y indefinite** has differential \(\mathcal R_H(Y)\,dH\,\mathcal R_H(Y)\); the domain for \(0\preceq H\preceq H_0\) follows from the hypothesis at \(H_0\) by square-root contraction.

Use \(Y=-b T^{-1}\). S80 with reversed sign gives \(C I\succeq Y+SY+YS\), whence \(Y\preceq C(I+2S)^{-1}\) by the positive inverse of the Lyapunov map. Thus \(I-S^{1/2}YS^{1/2}\succ0\), \(W=\mathcal R_S(Y)=-b M^{-1}\preceq C(I-XS)^{-1}\), and likewise \(\mathcal R_Z(W)=-b(M+b Z)^{-1}\preceq C L^{-1}\).

Use the two positive semidefinite block Gram matrices of T125,
\[
 \mathcal F=\begin{pmatrix}S&S_h\\S_h&S_{h^2}\end{pmatrix},
 \qquad
 \mathcal D=\begin{pmatrix}Z&Z_h\\Z_h&Z_{h^2}+E|\nabla h|^2\nu\nu^\top\end{pmatrix},
 \qquad \Pi=(I\ \ 0).
\]
S2 on the odd scalar \(\nu\cdot(y+h z)\) gives
\[
 \mathcal D\succeq \mathcal C=\mathcal F-\mathcal F\Pi^\top Y\Pi\mathcal F
       =\mathcal F(I+\Pi^\top W\Pi\mathcal F)^{-1}\succeq0 .
\]
The last positivity follows by square-root congruence from \(I-S^{1/2}YS^{1/2}\succ0\). The map \(H\mapsto H(I-\Pi^\top W\Pi H)^{-1}\) is order preserving for \(0\preceq H\preceq\mathcal D\) since \(I-Z^{1/2}W Z^{1/2}\succ0\), by the same derivative and contraction argument. Applying it to the displayed pair yields
\[
 \mathcal F\preceq\mathcal D+\mathcal D\Pi^\top\mathcal R_Z(W)\Pi\mathcal D.
\]
Take the lower block trace. Finally the completion in (p.4) uses \(Z=M(M+bZ)+(C_A-bMZ)\) on the left of the inverse and its transpose on the right, and
\(E\operatorname{tr}[A(A-M)^2]=E\operatorname{tr}A^3-2\operatorname{tr}MZ+\operatorname{tr}M^3\).

## 3. A curvature regression estimate via the corrected ambient frame

Put \(m=Es>0,\ V=\operatorname{Var}s,\ \mathcal Z=E(\operatorname{tr} A^4/q)\) (zero ratios at zero), and use the V10/V26 tensor
\[
 B=A/s+a\nu\nu^\top,\qquad a=\operatorname{tr}(A/s)^3,\qquad B_0=E(sB)/m .
\]
Use zero values at \(s=0\). The squared ambient gradient obeys
\[
 q|\nabla^{amb} B|^2
 \le10K+2(\operatorname{tr}A^4-(\operatorname{tr}A^3)^2/q).
\]
The normal correction is important: for \(A/s\) alone the second summand would be \(2\operatorname{tr}A^4\), not \(2\operatorname{tr}A^4/q\). V10 gives an expectation bound of \(26EK\) on the parenthesized term. To fix this constant in V10 notation, \(|C^\perp|^2\le3K\): in the diagonal Codazzi groups \(T_i=C_{iij}\), the derivative costs \(\sum_i(3-2\mathbf1_{i=j})T_i^2\). For \(j>1\) the squared dual norm of \(\partial_j s\) is \((1+2\kappa_j^2/q)/3\le2/3\); for \(j=1\) bound \((\sum_i \kappa_i T_i/s)^2\le\sum_i T_i^2\). The all-distinct entries are entirely paid by K. Thus V10's divergence term is bounded by \((12+2\sqrt{9/2})qK<17 qK\), using coefficient \(3q\) outside 111, square term \(q|C^\perp|^2\) after removing the 111 entry, and \(p|C|^2\le(3/2)qK\) in the mixed term. The differentiated reciprocal weight costs \(4\sqrt{9/2}K<9K\); the cutoff cost vanishes as there.

Consequently \(s(B-B_0)\) is an admissible centered ambient tensor test as in V26 (26.2), with
\[
 2 E\|s(B-B_0)\|^2
 \le 62 EK+8 b E|\operatorname{tr}A^3|,
\]
since \(\|B\|,\|B_0\|\le\sqrt2\). Compare A to the constant \(mB_0\), noting \(E q a^2\le\mathcal Z\); the three-term square bound gives
\[
 \operatorname{tr} C_A\le93 EK+12 b E|\operatorname{tr}A^3|+6 V+3\mathcal Z . \tag{p.5}
\]
In particular no fourth moment is required for the quadratic remainder in (p.4). The lower sign in this orientation genuinely needs care: these estimates are not a proof of the scalar comparison or of \(L\succ0\) on every nonconvex core.

**Status.** §§1–2 passed Transport's cold read; §3 is the corrected author version after removing the missing-q step. The final signed-coercivity implication remains open.
