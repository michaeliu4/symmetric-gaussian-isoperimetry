# S98zzzy. Retaining the complementary trace in the cubic: no d≥35

Use T133's smooth compact convex essential **positive 15/16 maximizing contact** assumptions as in T215 and S98zzzx, with ambient essential rank \(n=d+1\). Assume \(35\le d\le47\). Then \(D<.222\) and \(.2495-a>.298D\), **contradicting V226a**; hence there is no such contact. R189 supplies the higher-dimensional cutoff separately. We need only T218, R302 and the uniform (not rank-by-rank) part of R303 beyond the inputs of S98zzzx and V226a.

Use the notation of S98zzzx, in particular \(p=.262,\ b_-=.2591\). By R302–303,
\[
 L\le .857 T,\quad T\le.831D,\quad \Lambda\le.049D,\quad
 N\preceq .319 I,\quad Z\preceq c M,\quad c=.745 .
\]
As in R302 §1 (the general inverse tangent there does not need the ratio hypothesis) use \(\eta=.948\) and \(\mathcal U\preceq3\mathcal R\). T218 gives \(da^2<1.284\), thus
\(a<.192,\ .53<y<.74,\ D<.336,\ X=ab+\Lambda<.067\).

## 1. A complementary moment beats an independent inverse cost

Take \(g\) with \(\operatorname{Sym}(MP^{-1})\succeq gbI\). Use \(C_0=M^{-1/2}ZM^{-1/2}\), which by \(\mathcal U\succeq0\) dominates \(M^{1/2}P^{-1}M^{1/2}\), with eigenvalues bounded below by \(gb\) by similarity. Also \(\|PM^{-1}\|\le1/(gb)\) by accretivity. For the spectral law I of R193 §1, give each eigenvalue of \(C_0/b\) mass b times the corresponding diagonal entry of M in that basis. Then on \(g\le v\le c/b\),
\[
 I((v-y)^2)\le T,\qquad
 I((v-y)^2/(1-b^2v))\ge L+\eta R/b^2,\qquad
 D-\Lambda\le I((v-y)^2/v)+(y/g)^2U .
\]
The last step uses \(P-MZ^{-1}M\preceq PM^{-1}\mathcal U M^{-1}P\); the middle one uses the first-coordinate tangent of R302. These use the **same** normal trace R. By the elementary chord of (193.5),
\[
 b c g/v\le 1-(1-b^2g)(1-bc)/(1-b^2v).
\]
Therefore, setting \(q=(1-p^2g)(1-pc),\ h=b_- c g,\quad y\le Y\), we get
\[
 D-\Lambda
 \le [T-q(L+\eta R/p^2)]/h +3(Y/g)^2R .
\]
Here the numerator is nonnegative by the preceding chord, permitting downward rounding in h. If \(T\le.604D+jL,\ l=L/D\), then
\[
 \boxed{\quad
 \frac UD\le\frac{3R}D\le u(l):=
 \frac{3p^2[.604+jl-ql-h(1-p^2l)]}{q\eta-3h p^2(Y/g)^2},
 \quad 0\le l\le e=\frac{.604}{1/.857-j}.\quad}                 \tag{Y.1}
\]
This preserves the gain of the complementary curvature trace when the pressure moment is large.

## 2. Two common endpoints

For \(a\le A,\ D\le D_0\) use the same R268 estimate as G256 §1 with \(J(\theta,\theta)/b^2\le7.225T,\ T_0=.831D_0,\ B_+=pA,\ q_0=1-B_+\):
\[
 \mu_+=\frac{A+p(1+p\sqrt{.857(7.225)}/2)T_0/q_0}{\sqrt{q_0}(1-p^2(.857)T_0/q_0)}.
\]
Use S98zzzx §2's \(j(\mu_+,A/p)\). The metric floor can be taken as \(g=1/(2+X)+.0065\). Indeed repeat T215 §4 with \(N\succeq F^2/1.018,\ F\succeq bI/(2+X)\) from R303 and (215.5). Eigenvalues of \(V=P^{-1}-I\) lie in \([.0156,.469]\). The increment divided by b is at least
\(.933 V/2.067-(.085/.2591)V^2\succeq.0065 I\)
by its endpoint values. The two successive sets of bounds are therefore
\[
\begin{array}{c|ccc|ccc|c}
 &D_0&A&Y&\mu_+\le &j\le &g\ge &K\\\hline
 1&.336&.192&.74&.308&.306&.490&.230\\
 2&.230&.184&.71&.264&.300&.491&.222
\end{array}
\]
using the unrounded center (j values \(<.30520,.29841\)). In each row use the printed j and g in (Y.1); its denominators exceed .6928 and .6964 respectively and \(0\le p^2l+u(l)<.152\) by the affine endpoint test.

Exactly as in S98zzzx (X.1)–(X.3), the necessary condition is
\[
 D[g/y-p^2 l-u(l)]^2\le(1/y-b^2-db^2g)
 [.604+jl-g+gp^2l+(2y-g)u(l)] .
\]
For \(D\ge K\), test at the common \(D=K,d=35,b=b_-\), with \(y=(\sqrt{1+140(1+K)/b_-^2}-1)/70\). The monotonicity proof in S98zzzx applies literally: lower D first, then d,b. The left bracket stays positive, \(p^2l+u(l)\le.152<(g/y)(2-B)/(2+2D-B)\), \(1/\sqrt{b^4+4db^2(1+D)}<g\), and \(.604-g(1+.152)>0\).

For transparency, with \(f(l)=g/y-p^2l-u(l)\), \(H(l)\) the whole right hand side at this endpoint, the three entries are \(Kf(0)^2-H(0),\ K f(0) f(e)-(H(0)+H(e))/2,\ K f(e)^2-H(e)\). All are strictly positive:
\[
\begin{array}{c|cc|ccc}
 K &y\text{ bracket}&e\text{ bracket}&0&\text{mixed}&e\\\hline
 .230&(.70937627,.70937628)&(.70162,.70163)&>.01821&>.01010&>.00254\\
 .222&(.70701998,.70701999)&(.69676,.69677)&>.01689&>.00900&>.00165
\end{array}
\]
These follow by direct substitution (or bracketing the square root by squaring). The first row forces \(D<.230\), hence \(y<.709377,\ a<b_-(.709377)<.184\) by the actual radius formula, legitimizing the second. The second gives \(D<.222,\ a<b_-(.707020)\). Finally
\[
 x_{\rm ref}-a>.2495-.2591(.707020)>.298(.222)>.295D
\]
contrary to V226a at exactly this tie. No support or pressure-field sign is used.

