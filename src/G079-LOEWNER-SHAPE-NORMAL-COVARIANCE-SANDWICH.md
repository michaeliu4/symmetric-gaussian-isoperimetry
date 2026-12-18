# G079. A common Loewner sandwich for Gaussian normal and shape covariance

**Scope.** Let a compact smooth centrally symmetric convex Gaussian stationary body of essential rank \(n\ge2\) be ordinarily even-volume-stable. For this note let \(H=\operatorname{tr}A=u-b\), \(A=D\nu\), \(u=x\cdot\nu\), \(b>0\), and \(q=E\,\operatorname{tr}(A^2)\); \(E\) is probability-normalized Gaussian boundary expectation. Define
\[
S=E(x\nu^\top),\qquad M=E(\nu\nu^\top),\qquad V=E(xx^\top),\qquad
\beta=\frac{b}{3-q}.
\]
Then \(M,S\succ0\), and in the Loewner order
\[
 \boxed{\quad \beta(I+2M)\ \preceq\ S\ \preceq\
      \frac b2M+\left[M-\left(1-\frac{b^2}{4}\right)M^2\right]^{1/2}.\quad}        \tag{1}
\]
The known pressure cap gives \(b<2\) here (see [G029](G029-OFF-HALF-FINITE-ATTAINMENT.md) for its simple trace derivation). The proof below needs \(b<2\) only for the quantitative simplification (2), not for the square-root sandwich. Both sides of (1) are **functions of the same matrix M**, with no assumption that S commutes with M. These are restrictions on prospective stationary contacts, not a contact exclusion.

### Stability gives the entire lower matrix bound

The drift identities \(D_\gamma x=-x+b\nu\), \(D_\gamma\nu=-|A|^2\nu\), and tangent integration by parts give
\[
 S=EA+bM,\qquad V=I-M+bS.
\]
The first identity is symmetric: for tangent projection of a constant vector \(v\), the Gaussian divergence is \(-x\cdot v+b\nu\cdot v\); multiply by \(\nu\cdot w\) and integrate. Convexity, \(b>0\), and a nondegenerate normal distribution give \(M,S\succ0\).

For a constant \(v\) take the even vector-valued test \(Z=(x\cdot v)\nu\), centered by its mean \(Sv\). For \(L=D_\gamma+1+|A|^2\), the product rule gives \(LZ=b(\nu\cdot v)\nu+2Av\). Apply ordinary stability to each centered coordinate and sum:
\[
 0\le-E[(Z-Sv)\cdot L(Z-Sv)]
      =(3-q)|Sv|^2-b\,v^\top Sv-2b(Sv)^\top Mv .
\]
In particular \(3-q>0\) by taking an eigenvector of \(S\). Replace \(v\) by \(S^{-1}w\):
\[
  S^{-1}+MS^{-1}+S^{-1}M\preceq \beta^{-1} I.
\]
The inverse of \(X\mapsto JX+XJ\), \(J=I/2+M\succ0\), preserves positive semidefiniteness because it equals \(\int_0^\infty e^{-tJ}X e^{-tJ}\,dt\). Applying it, then inverting the resulting positive-definite matrices, gives the lower bound in (1). In particular this proves the usual directional bound in every frame, not only in an S-eigenbasis.

### Joint covariance gives the entire upper matrix bound

The block moment matrix of \(x,\nu\) is positive semidefinite, so \(SM^{-1}S\preceq V=I-M+bS\). Completing the square gives
\[
 \left[M^{-1/2}(S-bM/2)M^{-1/2}\right]^2
       \preceq M^{-1}-(1-b^2/4)I .
\]
The left square root is the positive matrix inside brackets since \(S-bM/2=EA+bM/2\succeq0\). The square-root map preserves the order (e.g. use the resolvent integral). Congruence back by \(M^{1/2}\) gives the upper bound.

### Quantitative consequences

Let \(S_+(M)\) denote the upper matrix in (1), \(D=S_+(M)-S\succeq0\), \(W=S-\beta(I+2M)\succeq0\), \(U=Eu=\operatorname{tr}S\), \(c_0=1-b^2/4>0\), and \(R_n=(b+\sqrt{b^2+4(n-1)})/2\). Then
\[
 R_n-U\ \ge\ c_0^{3/2}\|M-I/n\|_F^2+\operatorname{tr}D,\qquad
 U-\beta(n+2)=\operatorname{tr}W.                                  \tag{2}
\]
Indeed \(f(m)=\sqrt{m-c_0m^2}\) satisfies \(f''(m)=-1/[4(m-c_0m^2)^{3/2}]\le-2c_0^{3/2}\) on \((0,1)\), and the \(m_i\), eigenvalues of M, sum to one. Apply Taylor at \(1/n\) and sum. The bound is geometrically tied to radial tilt and support variance:
\[
 (R_n-U)(R_n+U-b)=E(|x|^2-u^2)+\operatorname{Var}(u).
\]
In particular \(\|[S,M]\|_F\le2\|M\|_{\rm op}\operatorname{tr}D\). Centering \(W\) also gives
\[
 \|S-UI/n-2\beta(M-I/n)\|_F\le\sqrt{1-1/n}\,[U-\beta(n+2)].
\]
These two estimates can be used with the T92 angular covariance correction without imposing joint diagonalizability.

One more even tensor test supplies an independent constraint. Center \(\nu\nu^\top\) by M and apply stability entrywise. Since \(E|\nabla(\nu\nu^\top)|^2=2q\) and \(E(|A|^2\nu\nu^\top)=EA^2\) by integrating \(D_\gamma(\nu_i\nu_j)\),
\[
 (1-q)(1-\operatorname{tr}M^2)\le2\operatorname{tr}(M EA^2).
\]
In the M-eigenframe, \(m_1\ge\cdots\ge m_n\), Jensen and (1) give
\[
 \operatorname{tr}(M EA^2)
 \le m_1 q-\beta^2 \sum_i(m_1-m_i)\,[1-(1-q)m_i]^2 .
\]
Indeed \(E|A e_i|^2\ge|EA\,e_i|^2\ge [e_i^\top EA\,e_i]^2\), and the latter Rayleigh quotient is at least \(\beta[1-(1-q)m_i]>0\). This is exact at a round sphere at its rank pressure cap. It is a new usable form of the covariance constraints within the campaign, not a claim of historical priority or a completed higher-rank contact comparison.
