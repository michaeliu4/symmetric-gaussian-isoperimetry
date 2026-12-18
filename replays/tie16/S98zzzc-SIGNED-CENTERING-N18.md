# S98zzzc. Signed centering and the next effective rank on the 16/17 contact

**Scope.** Under the actual positive T133 paired contact at the 16/17 tie, **effective rank n=18 is impossible**. This does not cover higher ranks or other ties. The proof uses ordinary and spare-line stability on the smooth compact convex core, the angular moment inputs of R192 §1 and R266, the odd spectral lift R275, and the exact moving-frame test S98zo/S98zr as refactored in S98zzzb. All its coefficients, including the taper, remain global. V190, V191 are used only as stated below. This is a new application of the mechanism, not a use of any n=17-only inequality.

## 1. New geometric aperture (Cayley and the upper eigendirection)

Use the notation of S98zzza with \(d=17,\ n=18\), \(a=1/Eu,\ B=b/a,\ \epsilon=a^2,\ p=au,\ S=E|x-\nu/a|^2\). As there,
\(F=(p-1)/\epsilon,\ \ell=|x|^2-E|x|^2,\ L=\epsilon\ell,\ l=(1-Eq-ab)/(\epsilon^2 S),\ v=EF^2/S,\ \xi=EF\ell/S\). The real reference radius and rank are \(R_*>4,\ 16<r_*<17\), with \(aR_*<1\). Thus \(0<S<18-r_*<2\).
By B158 and \(17\epsilon\ge1-ab\),
\[
 .25083<b<.25342,\quad .055<\epsilon<.0625,\quad
 1<B<1.081,\quad .058<ab<.0635.
\]
We use \(bT=E\operatorname{tr}A(A-a\Pi)^2\), so R192 §1 and R266 give
\[
 T<.88\epsilon S,\qquad 2v\le l\le .90 B^2 T/(\epsilon S)<.926 .
\]
Write \(N=E\nu\nu^\top,\ M=Ex\nu^\top/a,\ \Sigma=Exx^\top=I-N+abM,\ C=E(A+a\nu\nu^\top)=a(M-(B-1)N)\). As usual \(\Sigma\preceq1.017I,\ N\succeq\epsilon M^2/1.017\), and \(N\preceq.356I\) by S98zzt. Since \(\Lambda=l\epsilon^2S<.00724\), R27 gives
\[
 M\succeq B(I+2N)/2.071,\quad
 C/b\succeq [1/2.071+(2/2.071-1+1/1.081)(.25083/2.071)^2/1.017]I\succ .495I.
\]

Repeat the S98zh §2/S98zt §2 Cayley argument for
\(Y=2a(\widetilde A-aI)(\widetilde A+aI)^{-1},\ \widetilde A=A+a\nu\nu^\top\), **without assuming \(d\epsilon\le1\)**. Namely in the two uses of \(J_0\) use \(J_0/\epsilon S=B+17\epsilon l\) (i.e. divide by \(\epsilon S\)). The term \(-2\Lambda+2\epsilon E(u-1/a)^2\le0\) still drops. The hinge (zh.3) bounds \(H_-\le\sqrt{lS/8}+l/4\le .125+.75l\). Hence
\[
 \frac{E|Y-EY|^2}{\epsilon^2 S}
 \le\frac{2B+(34\epsilon+4)l+8\epsilon(.125+.75l)}{2-(B+2S)\epsilon}
 \le1.323+3.865l .
\]
Using the two-sample loss \(4.25^5/3125<.445\) in S98zt, for \(W=E\operatorname{tr}A(A-a\Pi)^2/(I+A)\),
\[
 \frac{W}{a^3 S}\ge
 \frac{.495(1-\epsilon l)-.445\epsilon(1.323+3.865l)}{1+.495a}
 >.407-.124l .
\]
Here \(.597<\omega<.76\) by B119. Applying T134 and \(aR_*(1+aR_*-ab)>1.757\) yields
\[
 \frac{18-r_*-S}S>
 \frac{1.757}{b+\omega}\left[a l+\omega W/(a^3 S)\right]
 >.502+.243l .
\]
Check the two coefficient minima at \(\omega=.597,.76\), respectively. In particular
\(S<1.35,\ l S<1.08,\ \epsilon=1/(17+B-S)<.0602,\ \epsilon S<.082,\ Eq>.931\).
This gives \(M\succeq .493(I+2N)\) via R27 since \(B>.25083/\sqrt{.0602}\).

For a second use of the same aperture, let \(x_0\) be the largest eigenvalue of \(C/a\). The function \(s(s-1)_+^2/(1+as)\) is convex on \([0,\infty)\) (differentiate on \(s\ge1\)). Jensen in that one direction for the augmented spectral law gives
\(W/a^3\ge x_0(x_0-1)_+^2/(1+a x_0)\).
Together with \(S\ge|C/a-I|^2\), this would give for \(x_0\ge1.882\)
\[
 2>18-r_*>S+\frac{1.757\omega W}{(b+\omega)a^3}
 \ge .882^2\left(1+\frac{1.757(.597)}{.85042}
                  \frac{1.882}{1+.25(1.882)}\right)>2.
\]
Thus \(M\preceq(1.882+.081\cdot.356)I\prec1.911 I\). Projecting the displacement as in (zt.1) gives
\[
 (1-\epsilon) N\preceq\epsilon[(S-1)I+(2-ab)M],\quad
 N\preceq\epsilon(.35 I+1.942 M)/.93\prec .264 I,\qquad\Sigma\succ.852 I .
\]

## 2. Reciprocal moment and frame

Use R275 §1's width calculation with \(N_*=.264,\ m_*=.0298,\ D_*=.519,\ c=1.12,\ e_*<1.873\); then \(t_4>1.138\), the lower bound on the exponential moment exceeds 1.55 and the upper is below 1.18. Thus \(u>1.12,\ p>.26\).
Use \(EA^2\preceq.73 EA\) and \(N\preceq .73aM\) from S98zzt in S98zzz/S98zzza's reciprocal argument, writing \(v_*=p^{-1}\):
\[
 \Gamma\le\frac{b^2T}{(1-.73b)(1-ab)^2}<.0065,\quad
 E(v_*-1)^2\le J(v_*)/(4\cdot.998)\le
 \frac{2\Gamma}{4\cdot.998(1-\sqrt{.73b/(2\cdot.998)})^2}<.0069 .
\]
Indeed \(E(p-1)^2=vS\epsilon^2<.54\epsilon^2<.002\). The coordinate fourth/eighth and normal fourth estimates of S98zzza §3 are unchanged (\(b<.254\)). These and §1 give precisely the V190 assumptions. With \(K=a^{-1}E[(\nu/p)x^\top]\Sigma^{-1}\), it follows that
\[
 \|K\|<2.49,\quad\|K^{-1}\|<2.26,\quad
 \|\Pi K^\top\nu\|\le1.21,\quad\|\Pi K^{-1}\nu\|\le1.17 .
\]
The frame \(H_0=Kx-\nu/(ap)\) is orthogonal to x. Use R275 (\(\lambda_{19}>1+16/29\), \(\lambda_1>.81\)), as in S98zzza §3: the operator norm of the high position projection is at most \(ab\sqrt{S}/(16/29+ab)<.120\). Therefore
\[
 E|\nabla H_0|^2\ge
 \left[1+16/29-(1+16/29-.81)\cdot .120^2/.852\right]E|H_0|^2
 \ge1.538 E|H_0|^2 .
\]

## 3. A signed two-mean centering argument

Take \(\alpha=.85,\ \beta=.17,\ r=1+BL/4,\ Z=F-B\ell/4,\ \phi=(r^{-2}-p^{-2})/(2\epsilon)\). For either \(f=\phi\) or \(\ell\), put
\[
 c_i(f)=E(p^i f)/(\epsilon S),\qquad i=1,2.
\]
Use (zk.2) *before* its scalar completion. The integrated ordinary test cost per coefficient divided by \(2\epsilon^3 S^2\) is at most \(2c_1c_2-c_1^2\). We have \(\xi\ge0\) from the \(\mathscr D\ell\) drift, and
\(1.94< E\ell^2/S=2(1-\epsilon v)+B\epsilon\xi<2.02\)
(the upper bound by \(2/(1-b^2/8)\)).

For \(f=\ell\), keep the term \(2\beta B\epsilon S EpL=2\beta B\epsilon^3 S^2\xi\) from S98zzzb §1 **as a credit just once**. Now \(c_1=\xi,\ c_2\le B[1+\epsilon(\xi-v)]\) by the odd \(px\) trace as in S98zzza §4. Since \(\xi-v\le .505\),
\[
 2c_1c_2-c_1^2-B\xi\le B(1+1.01\epsilon)\xi-\xi^2<.33 .
\]
For \(f=\phi\),
\(c_2=E[Z^2/r^2-(B/2)\ell Z/r]/(2S)\ge-B^2 E\ell^2/(32S)>-.074\).
If \(c_2\le0\), the cost is at most \(.074^2\). Else, if the cost is positive both means are positive, and the exact Lorentz square gives
\[
 2c_1c_2-c_1^2=\frac{(c_1+c_2)^2-(2c_1-c_2)^2}{3}.
\]
The average of the two means has a favorable cancellation:
\[
 \frac{c_1+c_2}{2}=
 \frac1{2S}E\!\left[\frac{p-1}{2pr^2}Z^2
         -\frac B2\left(\frac1r+\frac1{2r^2}\right)\ell Z\right].
\]
Since \(p^2\le1.082+L\), we have \(r>.725,\ (p/r)^2\le 4/(4-1.082)<1.372\) (for negative L use \(r\ge1+1.081 L/4\)). Thus
\[
 (p-1)/(2pr^2)\le1.372\cdot2/27<.102,\qquad
 (p-r)(1/r+(1+r)/(2r^2))<.38 .
\]
Expand the coefficient of \(\ell Z\) about \(r=1\) using
\(1.5-1/r-1/(2r^2)=(r-1)[1/r+(1+r)/(2r^2)]\),
and use \(\epsilon Z=p-r\). By \(\xi\ge0,\ E Z^2/S\le v+B^2E\ell^2/(16S)\),
\[
 (c_1+c_2)/2\le
 \frac{.102}{2}\left(.463+\frac{1.081^2\,2.02}{16}\right)
   +\frac{1.081^2}{16}\cdot2.02(1.5+.38)<.31 .
\]
Consequently **the total centering cost after the radial credit** is at most
\[
 \frac{2\epsilon S}{1.94}(.85\cdot .31^2/.75+.17\cdot .33) E L^2
 <.014 E L^2 .
\]
In what follows we reserve the looser \(.018 E L^2\) everywhere. No radial credit remains available.

## 4. One global two-column test

Use exactly S98zzzb §§1–2, with global parameters
\(\alpha=.85,\ \beta=.17,\ \rho=.17,\ \sigma=.88,\ \eta=\min(L_+^4,L_+)\).
Replace the frame and column constants \(1.494,2.18,2.20,1.03,1.225\) by \(1.538,2.49,2.26,1.21,1.17\), respectively, and \(.019L^2\) by \(.018L^2\) by §3. Keep the same shifted \(\theta\) in (zo.3) and unshifted \(\phi\) in the ordinary test. The new envelopes are
\[
 .055<\epsilon<.0602,\quad 0<\epsilon S<.082,\quad
 1<B<1.081,\quad p>.26,\quad D=1+\epsilon S+L-p^2\ge0.
\]
In particular the global centering has already been dealt with; V191 uses no extra mean estimate.

The sign is supplied by V191 (the five high-support rows and four short-support rows, with sidecar V191.py and V191.out) for \(.5\le L\le1\), or \(L\le.5,\ p\le .82\), or \(.38\le L\le.5,\ .82\le p\le .91\). The signed radial derivative at 1 can be taken from either side as in S98zzzb.

For the rest at \(L\le.5\), use the S98zzzb §3 quadratic on \((L,z)\), \(U=V=0\). The exact factorization and endpoint logic are unchanged. In the cubic lower bound use
\[
 (34.22-1.081/p_{\min})\lambda^3-(8+.1773/p_{\min})\lambda^2-1.312\lambda
\]
from \(2/\epsilon>33.22,\ B(1-B/2)\ge.49671,\ \epsilon B^2/4<.01759\).
The same elementary rational replay with these endpoints, splitting by lengths in \((L,2p)\), gives the following lower bounds:
\[
\begin{array}{cc|r|rrrr}
 L&p&\text{nonempty}& A&g_1&y_1&\text{determinant}\\\hline
[-.41,0]&[.82,1.258]&31&.008&.035&10.58&.656\\
[0,.38]&[.82,1.258]&80&.164&.00076&1.86&.0042\\
[.38,.50]&[.91,1.258]&46&.081&.067&2.03&.0030
\end{array}
\]
Here \(p\ge .82\) implies \(L>-.41\), and \(p^2\le1.582\) gives \(p<1.258\). As before \(j=.25\) when \(p_{\min}\ge1.12\) and \(j=.17\) otherwise.

## 5. Tail and conclusion

For \(L\ge1,\ \eta'=1\) take \(U=V=1,\ j=.40\). We have \(t/r^2<1.372\), hence \(R=.17-jp^4D/r^6>0\) and \(\tau>.2325+.055/p\). After the same cancellation as in S98zzzb §4, \(p^2(E_0-(P+C\sqrt D)^2/4.6)\) is at least, with \(I=1-(p/r)^3,\ J=1-(p/r)^2,\ m=3.243-2.42/(1+.27025L)^2\),
\[
\begin{aligned}
 6.17 J^2+p^4(4.82L^2-.68D)-.018p^2L^2
 -1.309 |I|\sqrt D-.1091 I^2D/(.2325+.055/p)\\
 -[1.169p^4D/(1+L/4)^6+2.487 m p^2\sqrt D+p^6 m^2]/4.6 .
\end{aligned}
\]
Indeed \(P/p^2\le m,\ C=B(1+.15I)/p^2,\ |I|\le1\), and
\(.17(33.22-1.081/.26-.1773/.26)>4.82\).

For \(p\ge1\), \(|I|\le.61 L\): on the negative side use \(1.372^{3/2}-1<.61\), on the positive side use \(1-(1+.27025L)^{-3}\), a concave function vanishing at zero. Also \(D\le1.082 L,\ m/L<1.75,\ (L+1.082)m^2/L^2<6.4\) by \(2Lm'<m(1)\). Upon division by \(p^4L^2\), the losses are at most
\[
 .68(1.082)+.018+1.309(.61)(1.041)+.471(1.082)(.61)
 +(.333+2.487(1.75)(1.041)+6.4)/4.6 <4.35<4.82.
\]
For \(.26\le p\le1\), replace \(|I|\) by 1, \(J\) by \(1-p^2/(1+L/4)^2\), \(D\) by \(d_0'=L+1.082-p^2\), and \(\sqrt D\) by \((d_0'+c^2)/(2c)\). Put \(s=1/L\); choose \(c=3\) for \(0\le s\le.15\), \(c=2\) for \(.15\le s\le1\). Multiplying by \(s^2(.2325p+.055)(s+.25)^6(s+.27025)^4\) gives two polynomials with degree-\((14,9)\) Bernstein coefficients exceeding \(3.12\cdot10^{-9},3.08\cdot10^{-7}\), respectively, by exact expansion.

This covers every allowed \(L,p\). Since \(E L^2>0\) off the sphere, the integrated strictly smaller cost in §3 contradicts the nonnegative scalar estimate with the larger charge. Thus n=18 is excluded as asserted. No global 16/17 chord assertion follows.

