# S98zq. The support-weighted power lift

**Revised proof.** The gradient square missed in the original draft is included and paid for in §2, with correspondingly revised thresholds. Under exactly the bottom-rank T133 contact hypotheses of S98zl we have the improved odd drift and Jacobi gaps
\[
\begin{array}{c|cc}
 b\le\alpha&\lambda_{n+1}(-\mathscr D)-1>&\mu_{n+1}(-\mathscr D-q)>\\\hline
 .12 & .38 & .30\\
 .15 & .335 & .24\\
 .16 & .32 & .22\\
 .17 & .295 & .19
\end{array}
\]
This is a spectral bound, not an exclusion. The Jacobi form on odd functions is nonnegative because of the spare line; the result is not claimed for an arbitrary prescribed-ambient stationary core.

## 1. Choosing the boundary data as well as the lift

Write \(\epsilon=a^2,\ t=|x|^2,\ T=\epsilon t,\ p=au,\ B=b/a,\ \delta=\epsilon d=1+\epsilon(S-B)\), with S98zl notation. Thus \(p^2\le T,\ T-p^2=\epsilon G,\ .97<\delta<1,\ S<.62,\ B\le1.03,\ \epsilon\le.0289\). Fix an odd drift eigenfunction f at \(\lambda=\lambda_{n+1}>1.19\), normalized by \(Ef^2=1\); write \([w]=Ewf^2\). Use its bulk harmonic Neumann solution and \(T_f>0\) from S98zj §1.

In the reciprocal lift S98zj §2, use
\[
 \mathscr F(rx)=r^{-\tau} e^{-(1-r^2)t/4}\,p(x)f(x),\qquad
 \tau_*:=2\epsilon\tau=\delta-\tfrac12,\quad m=d-1-2\tau>0 .
\]
The boundary data need not be f, since Green's formula gives \([p]^2/T_f\le\langle|\nabla\mathscr F|^2\rangle\). The power reduces the effective radial factor while the p weight prevents the loss of a factor \(U/u\) in the angular term. Near the origin a cutoff costs \(O(r^m)\) in energy, as in S98zj. For \(c=t/2-\tau,\ g=pf\), the two gradient pieces from S98zj are unchanged except for replacing f by g, and \(t f/2\) in the normal component by \(cg\). Thus the complete square after dropping the common radial factor is
\[
 |\nabla g|^2+(cg-X\cdot\nabla g)^2/u^2
        +[-(1-r^2)c+(1-r^2)^2 t/4]g^2 .
\]
Integrate against \(u m r^{m-1}\,dr\) and E; the radial averages of \(1-r^2,(1-r^2)^2\) are \(2/(m+2),8/((m+2)(m+4))\). Use \((X\cdot\nabla g)^2\le G|\nabla g|^2\), and
\[
 -2 E(c/u)g X\cdot\nabla g=E[g^2(G/u-c A(X,X)/u^2+c(d-t+bu)/u)] .
\]
After multiplying the full estimate by \(a^3\), this gives
\[
 (\tfrac12-\epsilon)\frac a{T_f}[p]^2
 \le \epsilon E\frac T p|\nabla(pf)|^2
    +\left[\epsilon p(T-p^2)+\frac p4(\tfrac12+B\epsilon p)^2 +\mathscr R\right],
\]
\[
 \mathscr R=-\frac p4(\delta+B\epsilon p-T)^2
     -\frac{\epsilon p}2 (T-\tau_*)\frac{A(X,X)}u
     +\epsilon p^3\left(\frac{\tau_*}{1/2+\epsilon}
                                  -\frac T{1/2+3\epsilon}\right).
\]
We use the bound
\[
 \mathscr R\le-.4\epsilon p^3
      -\frac{\epsilon a}{2}(T-\tau_*)A(X,X).
\]
Indeed the last term in the formula for \(\mathscr R\) is at most \(\epsilon p^3(1-T/.587)\); if \(T\le1.4(.587)\), use \((.97-T)^2/4\ge .0289T(1.4-T/.587)\) by monotonicity of the difference on this interval.

## 2. The drift substitution

An especially useful cancellation occurs before bounding q. Exactly
\[
 E\frac T p|\nabla(pf)|^2
   =\left[\lambda pT+\tfrac12 p\mathscr D T-\tfrac12 T\mathscr D p+\frac{T}{p}|\nabla p|^2\right].
\]
Indeed integrate the mixed derivative of f with \(\nabla p\) into \(-\operatorname{div}_\gamma(T\nabla p)\) and use the product rule on the term \(pT|\nabla f|^2\); the two terms containing \(\nabla T\cdot\nabla p\) cancel. Here one must keep the last gradient square. By convexity and \(A\preceq uI\),
\[
 \frac{T}{p}|\nabla p|^2-\frac a2(T-\tau_*) A(X,X)
 \le\frac a2(T+\tau_*) A(X,X)
 \le\frac a2(T+.5)\sqrt q\,G .
\]
Substituting
\(\mathscr D T=2(\delta-T+B\epsilon p),\ \mathscr D p=(1-q)p-B\epsilon\)
gives
\[
 (\tfrac12-\epsilon)\frac a{T_f}[p]^2
 \le
 \left[
 \frac p4(\tfrac12+B\epsilon p)^2+
 \epsilon\left\{(\lambda-\tfrac12)pT+\tfrac12 qpT+
 \tfrac12 B\epsilon T+\delta p+B\epsilon p^2-1.4p^3+\tfrac a2(T+.5)\sqrt q\,G\right\}
 \right].                                                        \tag{zq.1}
\]
Since \(p\le\sqrt T\), odd stability at \(T^{3/4} f\) yields
\[
 [qpT]\le[qT^{3/2}]
 \le\lambda[T^{3/2}]+\tfrac94\epsilon[\sqrt T].
\]
Here \(|\nabla T^{3/4}|^2=9\epsilon(T-p^2)/(4\sqrt T)\).

## 3. Endpoint bounds

Suppose \(\lambda\le1+\sigma_*\), with \(\sigma_*\) the proposed drift shift. By S98zj §3,
\(\|f\|_4^2\le1.2\cdot3^{1+\sigma_*}<M\) in the table below.
By S98zl, \(\|F\|_2\le\sqrt{.62\cdot.67/2}<.456\); also \(\|\ell\|_2<1.117,\ \ell=t-Et\). We claim
\[
 \|G\|_2<1.28,\qquad \|\ell\|_4<3,\qquad \|G\|_4<7.7.
\]
For the first use S98zm's \(EF\ell/S>.34\), so
\(EG^2\le E(S+\ell-2F)^2\le S(.62+2.01+4\cdot.335-4\cdot.34)\). Next
\[
 E\ell^4=6E G\ell^2+B\epsilon E F\ell^3,\qquad
 -1<\epsilon F,\quad F\le(\ell+S)/2
\]
give \(.985 E\ell^4\le(6\cdot1.28+1.04\cdot1.117)\|\ell\|_4^2\). Finally (zh.8) gives \(\|F_-\|_3\le 2.125\sqrt{.62}(\sqrt{.335+.02}+.077)<1.126\). Its same differential inequality on [3,4] gives
\(\|F_-\|_4\le 3\exp(.362/12)(1.126/2+.31/6)<2\),
by bounding the moment ratio there by one. Hence \(\|G\|_4\le .62+3+2\cdot2\).

It follows that
\[
 \begin{split}
 [p]&\ge P_0=1-.456\epsilon M,\qquad
 [p^2]\le [T]\le P_2=1+\epsilon(.62+1.117M),\\
 [p^3]&\le[T^{3/2}]\le H_*=1+1.5(P_2-1)+.5\epsilon^2(3+.62)^2 M .
 \end{split}
\]
The last line uses \(T^{3/2}\le(T+T^2)/2\). Also \([\sqrt T]\le H_*\) and \([p^3]\ge[p]^3\). By the centering bound \(\mathcal Q(f^2)\ge-2(E p f^2)^2\) from (zk.2), and the drift equation tested with \(f^3\),
\[
 E q f^4\le(4\lambda/3-1)E f^4+2[p]^2.
\]
Cauchy and the preceding moments therefore give
\[
 \tfrac a2[(T+.5)\sqrt q\, G]
 \le J_*:=\frac a2(1.28\cdot1.52+3\cdot7.7\epsilon)
 \sqrt{[4(1+\sigma_*)/3-1]M^2+2P_2}.
\]

By (zq.1), \(a/T_f\) is bounded above by
\[
 \frac{.0625P_0+.25B\epsilon P_2+.25B^2\epsilon^2 H_*
 +\epsilon(1+1.5\sigma_*+1.125\epsilon+B\epsilon/2)H_*
 +\epsilon(P_0+B\epsilon P_2-1.4 P_0^3+J_*)}
 {(.5-\epsilon)P_0^2}.
\]
Use \(B=1.03\) and \(\epsilon=\alpha^2\) in this formula. It is increasing in \(\epsilon\): after division by \(P_0^2\) the only possibly negative summand is \(\epsilon(P_0^{-1}-1.4P_0)\), grouped with \(\epsilon H_*/P_0^2\). The substitution of \(P_0\) for \([p]\) is likewise monotone after this grouping. As in (zj.6), if \(\lambda-1\ge s_0\ge.19\), then
\[
 3-2\lambda\le J_e(s_0)=1.03D_*+
 \frac{2.26\cdot .62\cdot1.03^2\alpha^3D_*}{(s_0+1.03\alpha^2)^2}
\]
for \(D_*\) any such upper bound. The substitutions, starting from (zl.1), give
\[
\begin{array}{c|ccccc}
 \alpha&\sigma_*&M&D_*&J_e(.19)<&J_e(.28)<\\\hline
 .12&.38&5.5&.216&.236&.229\\
 .15&.335&5.3&.292&.333&.317\\
 .16&.32&5.2&.326&.379&.357\\
 .17&.295&5&.359&.425&.398
\end{array}
\]
Hence \(\lambda-1>.28\) first, and then \(\lambda-1>\sigma_*\), impossible. For the Jacobi bound substitute in (zk.4) the S98zl value \(D'=\alpha^2\sqrt{.62[.67+2\alpha^2(.664+3.10\cdot .67)]}\), \(M=3/(1-2\mu_*)\), and use the following clipping constants:
\[
\begin{array}{c|ccc}
 \alpha&\mu_*&K&\mathrm{LHS}-\mathrm{RHS}>\\\hline
 .12&.30&12&.018\\
 .15&.24&9&.010\\
 .16&.22&8&.007\\
 .17&.19&7&.005
\end{array}
\]
All arithmetic in the tables uses just the displayed endpoints. This finishes the spectral comparison.

**Review status.** Coordinator checked the corrected expanded gradient identity, its combination with the curvature term, and the moment/threshold bootstrap structure. Full independent review of the inherited lift and clipping interfaces is pending. This spectral result is not a pressure exclusion and was not used in the hour-15 dimension bound.