# G209. Mixed support speed via two independent height slopes

**Scope.** At a positive T133 contact on the 16/17 tie use the hypotheses of S98zzt and S98zzu (second row). We sharpen the sign of the noncommuting regression, give an exact common-field gain formula and record its seam derivative. This does not assert that a whole field passes.

## 1. The symmetric part of the moving regression is positive

For any chosen global h satisfying S98zzu, write \(H_h=E qh\nu\nu^\top,\ M=EA,\ Z=EA^2=E q\nu\nu^\top,\ D=M-bZ,\ R_h=H_hD^{-1}\). Then
\[
      \boxed{\operatorname{Sym}R_h\succ .025 I.}                 \tag{209.1}
\]
No commutation is assumed. Put \(J=D^{-1},\ C=D^{-1/2}ZD^{-1/2},\ K=D^{-1/2}H_hD^{-1/2}\). S98zzt and S98zzu give
\[
 .25\le b\le.254,\quad M\succeq.477bI,\quad M^2\preceq Z\preceq.73 M,
 \qquad l(C)=.59 C-.04I\preceq K\preceq1.005 C=u(C).
\]
In particular \(.122 I\prec C\prec .897 I\), by \(Z\succeq.477bM\) and the upper bound on Z. Also \(C\succeq(I+bC)J^{-1}(I+bC)\), hence
\[
 L(C)\preceq J\preceq U(C),\qquad
 L(t)=(1+.25t)^2/t,\quad U(t)=(1+.254t)/.11925 .
\]
For any v write \(w=Kv\). We need \(v^\top Jw>r v^\top Jv,\ r=.025\), by conjugation. Use \(\alpha=.44\) and
\[
 4\alpha(v^\top Jw-r v^\top Jv)=
 |w+(\alpha-r)v|_J^2-|w-(\alpha+r)v|_J^2 .
\]
Use L on the first square, U on the second. In an eigenbasis of C, subtract \(14.2\sum(u(t)v_t-w_t)(w_t-l(t)v_t)/(u(t)-l(t))\), nonnegative by the contraction completion S98zzm (M.2). Each remaining summand is positive definite; for reproducibility the polynomial
\[
 t(u-l)[L(w+.415v)^2-U(w-.465v)^2]-14.2t(uv-w)(w-lv)
     =A w^2+2Bwv+Gv^2
\]
has these lower bounds on its Bernstein coefficients at degrees 3,3,6 for \(A,G,AG-B^2\):
\[
\begin{array}{c|ccc}
[.122,.2]&1.733&.00269&.0001011\\
[.2,.897]&2.758&.021&.0007909
\end{array}
\]
These are just univariate signs. For \(P(l+(r-l)X)=\sum c_i X^i\), the jth degree-n coefficient is \(\sum_{i\le j}\binom ji c_i/\binom ni\). This proves (209.1).

## 2. Two heights, one regression

Let \(g\) be **any** locally Lipschitz auxiliary scalar, not an independent test subject to stability. The T125 inverse inequality combined with R167 gives
\[
\begin{split}
 E(1-q)h^2\le E\bigg[&
 |\nabla h|^2+\sum_i\frac{b\kappa_i}{d_i}(\partial_i g)^2
 +bqg^2\rho+2bq(h-g)\nu^\top R_h\nu\\
 &+ .072\sum_i\kappa_i(\kappa_i-\ell)_+ \bigg],
\qquad
 d_i=1-b\min(\kappa_i,\ell),\quad
 \rho=\sum_i \alpha_i^2\kappa_i/d_i .
\end{split}                                                     \tag{209.2}
\]
Here \(\alpha_i=\kappa_i/s\), \(s^2=q\), and \(\ell>0,\ b\ell<1\) is the local clip. Indeed the variational identity
\[
 b\,\operatorname{tr}(H_hD^{-1}H_h)
 =b[2\langle H_h,R_h\rangle-\operatorname{tr}(R_hD R_h^\top)]
\]
uses the **same R_h globally**. Integrate the g part of \(H_h\) by parts to obtain \(E[gA^2+\nu\otimes A\nabla g]\), and leave \(E q(h-g)\nu\nu^\top\) untouched. Complete the first term against the D cost using \(D=E[A d(A)]-b E[A(A-\ell)_+]\). Orthogonality of tangent and normal makes the numerator exactly \(g^2\kappa_i^2+(\partial_i g)^2\), and \(b^2\|R_h\|^2<.072\) by S98zzu. This proves (209.2).

Relative to the one-height choice \(g=h\), set \(\zeta=g-h\). The signed **increase** of the scalar bill is bounded above by
\[
 q\begin{cases}
 b\zeta[(2h+\zeta)\rho-.05],&\zeta\ge0,\\
 (-\zeta)[2\sqrt{.072}-b(2h+\zeta)\rho],&\zeta<0.
 \end{cases}
\]
This follows from (209.1) and S98zzu. The derivative term becomes \(|\nabla h|^2+\sum_i(b\kappa_i/d_i)(\partial_i g)^2\) even if the auxiliary slope is quite different from h. No new clipping term appears. Only h must satisfy the S98zzu scalar hypotheses.

## 3. An independent slope at the high-support seam

Take a mixed seam \(\Delta=(z_0(x)-z)_+\), as in T176. In a neighborhood from below let \(h=h_0+A\Delta,\ g=h_0+B\Delta\), with A,B constants or functions with bounded first derivatives. As in T181 use \(P=P_0+(h_0^2-h^2)/[s(1-bs x)]\) on an unclipped patch. This restores the aggregate height in the radial multiplier; the V94 angular remainder still uses h in place of \(h_0\), so when h is raised this separate angular increase must be paid. At \(\Delta=0^+\), put \(w=\partial_i s,\ U=s\partial_i(z-z_0(x)),\ d_0=b\kappa_i/(1-b\kappa_i)\). The exact addition to the singleton derivative test is
\[
 \frac{2U}{s}
 \left[A\left(\frac{h_0w}{s(1-bs x)}+\partial_i h_0\right)
              +B d_0\partial_i h_0\right]
   -\frac{U^2}{s^2}(A^2+B^2 d_0).
\]
Both the scalar split increase and the angular change vanish at the seam itself. Thus a pair of positive A,B can adjust opposite signs in low and high axial slots when the indicated bracket changes sign with \(\kappa_i\). This is not a feasibility claim about a particular extension away from the seam. Since only the aggregates \(w,\partial_i z,\partial_i x\) enter for functions of \(s,x,z\), this modification preserves the G208/T187 aggregate structure. It does not authorize any change to the already verified k≥17 fields.
