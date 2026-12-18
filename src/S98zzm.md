# S98zzm. A two-sided regression price in the curvature metric

Take S98zzl, in particular positive T133 paired contacts at \(.22\le b\le P=.246\) with its tie hypotheses. The actual T175/V161 blend h obeys
\[
                          b^2\|R_h\|_{\rm op}^2<.083.                         \tag{M.1}
\]
This improves the .095 bound of S98zzl **for this field**, or any h satisfying the two scalar inequalities below. Use one global \(R_h\) irrespective of the local curvature clip in R167. This only estimates its cost; no radial or integrated comparison is asserted.

## 1. Scalar hypotheses

Write \(s=|A|,\ q=s^2,\ d(s)=(1+s)(s-1)^2\). We require
\[
            -.110d(s)\le q(h-.60),\qquad q(h-1.04)\le.089d(s).
\]
For the upper sign, \(h<1.04\) from .77 onwards by S98zzl §3 (including the .00315 lift). Up to .77 the unshifted arms are \(1.28-.155s-.235s^2,\ 1.28-.35s+.04375s^2\), and the shape correction is nonpositive. The degree-six Bernstein minima of \(.089d(s)-q(h_i-1.04)\) on the intervals cut at \(0,.60,.65,.77\) are at least .000135 and .00473 for the two arms. For the lower sign the high arm exceeds .659, and the low on \(s\le1\) is at least \(.89-.010\); on \(s\ge1\) use
\[
 .89s^{-.70}\ge.432(1.7-.25s)
\]
by the tangent at 2.8 (\(.89\cdot2.8^{-.7}>.432\), verified by tenth powers; for negative tangent use positivity). The residual
\[
 .110d(s)-q(.60-.7344+.108s)=.002s^3+.0244s^2-.11s+.11
\]
is positive for \(s\ge1\); e.g. expand at 1.84 and complete the linear and quadratic terms, retaining \(.002(s-1.84)^3\ge-.00168(s-1.84)^2\).

## 2. Noncommuting operator reduction

With \(M=EA,\ Z=EA^2=Eq\nu\nu^\top,\ D=M-bZ,\ H=Eqh\nu\nu^\top\) put
\[
 J=D^{-1},\qquad C=D^{-1/2}Z D^{-1/2},\qquad K=D^{-1/2}H D^{-1/2}.
\]
We want \(b^2 K J K\prec w J\) for \(w=.083\), since \(R_h=H D^{-1}\) and we can conjugate by \(D^{1/2}\). S98zzl gives \(M\succeq .471b I,\ M\preceq I/(2+b),\ M^2\preceq Z\preceq.744 M,\ E d(s)\le .690 b^2\). Thus \(0\prec C\preceq.744 I/(1-.744P)\prec.911I\), and
\[
 L(C)\preceq J\preceq U(C),\quad
 L(t)=.40(1+.22t)^2/t+.60(2.22)(1+.22t),\quad U(t)=(1+bt)/(.471 b).
\]
Indeed \(D^{-1/2}MD^{-1/2}=I+bC\), and Jensen gives \(C\succeq(I+bC)J^{-1}(I+bC)\). Combine the resulting lower bound \(J\succeq C^{-1}(I+bC)^2\) with \(J\succeq(2+b)(I+bC)\). By the scalar hypotheses,
\[
           l(C)\preceq K\preceq u(C),\quad l(t)=.59t-.04,\quad u(t)=1.048t+.0321.
\]
For instance \(K\preceq 1.04C+.089(.690)b^2J\), and \(.089(.690)P/.471<.0321\), \(.246(.0321)<.008\); use \(.110(.690)P/.471<.04\) likewise.

Let \(v\) be any vector and \(z=Kv\), with no commutation hypothesis. By the preceding order interval, in an orthonormal basis diagonalizing C with eigenvalues t we have
\[
              \sum\frac{(u(t)v_t-z_t)(z_t-l(t)v_t)}{u(t)-l(t)}\ \ge0.              \tag{M.2}
\]
Indeed \((u-l)^{-1/2}(K-l)(u-l)^{-1/2}\) is a positive contraction, larger than its own square. Now take \(\lambda=.74\) and \(D_0=w-b^2\lambda^2>0\). An exact completion gives
\[
 D_0(w v^\top Jv-b^2 z^\top Jz)
 =|w v-b^2\lambda z|_J^2-w b^2|z-\lambda v|_J^2.
\]
Lower-bound the first metric by L, upper-bound the second by U, and subtract .033 times the nonnegative (M.2). This reduces the claim to **one scalar positive quadratic**, without diagonalizing K or J.

## 3. Scalar verification

In \(0<t\le .911,\ .22\le b\le .246\) form the polynomial in \((v,z)\)
\[
 \begin{split}
 \mathcal P={}&t(u-l)\{L(t)(w v-b^2\lambda z)^2-w b^2 U(t)(z-\lambda v)^2\}\\
                &-.033t(u v-z)(z-l v)=A z^2+2B vz+G v^2 .
 \end{split}
\]
The determinant \(AG-B^2\) vanishes at \(t=0\) due to the single surviving square, so divide by t. The ordinary tensor Bernstein coefficients at degrees \((6,8)\) in \((b,t)\), no b cuts and t split at .40, have respective lower bounds
\[
\begin{array}{c|rr}
 & [0,.40]&[.40,.911]\\\hline
 A& .00003699& .008402\\
 G& .00006894& .0003571\\
 (AG-B^2)/t & .0000001115& .0000004770
\end{array}
\]
These small signs can be reproduced by substituting \(x=x_0+(x_1-x_0)X\) for each variable independently and replacing \(X^j\) by \(\binom ij/\binom nj\) in the ith coefficient at degree n, with every printed decimal exact. Thus the comparison is strict on nonzero v, proving (M.1).

## Independent replay
The coordinator independently rederived the conjugation `R_h R_h^T = D^(1/2) K J K D^(1/2)`, lower and upper forms for `J`, order-interval contraction, and one-variable completion. The direct exact BigInt replay `S98zzm-independent.cjs` confirms every stated quadratic and determinant margin, the six short-height signs and the two lower-tail signs. The minimum determinant/t Bernstein coefficient exceeds `1.1151e-7`. This verifies the clipping cost only, not the ledger or any exclusion.
