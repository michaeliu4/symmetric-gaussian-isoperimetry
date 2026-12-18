# S98zzt. The radial–affine Jacobi covariance at the 16/17 tie

**Scope.** Use the corrected S98zzo–r (including R184a) and R184 at the positive T133 contact on this tie. These hypotheses include ordinary and free-line stability. Write \(S=E\nu\nu^\top,\ M=EA,\ Z=EA^2,\ F=M+bS\). We obtain
\[
 Z\prec .73M,\quad S\preceq .73 F,\quad Z\prec .283 I,\quad S\prec .356 I,
 \qquad \mathcal Y<1.98,\quad \zeta/b<1.09.
\]
This is not an exclusion of the contact. The gain compared to S98zzr comes from the radial–affine covariance test (T.1) below: a large radial variance, if charged to the Cauchy term of (K.1), must also **reduce** the Jacobi cost of the scalar field being used in that estimate.

## 1. The joint covariance bound

Use the notation \(s=|A|,\ q=s^2,\ Q=Eq,\ m=Es,\ a=(Eu)^{-1},\ B=ab,\ b^2L=1-B-Q\). Put \(\psi=s-m\), \(v=E\psi^2/b^2,\ x=\sqrt{J(s,s)}/b\). Fix an ambient unit vector e; set \(t=e^\top Ze>0,\ R=|Me|^2/t,\ f=|Fe|/\sqrt{t},\ \Phi=x_e\nu-Fe\) (here \(x_e\) is the position component, not the scalar x). Let \(K_e=\mathcal Q(\Phi,\Phi)/t\) summing vector components for the ordinary stability form. Then
\[
 \sigma=\frac{|E\psi Ae|}{b\sqrt t}\ \le\ 
 \min\left\{\sqrt{v(1-R)},\
 \frac{\sqrt{K_e[(\sqrt L+x)^2-2v]}+
 b\sqrt{v\,e^\top Se/t}+b f(L+\sqrt L x)}{2}\right\}.       \tag{T.1}
\]
The first bound is ordinary Cauchy. For the second, R176 gives \(v\le(\sqrt L+x)^2/2\). More precisely, by V117 the centered ordinary form satisfies
\[
 \mathcal Q(\psi,\psi)=J(\psi,\psi)-2b^2v
 \le b^2[(x+m\sqrt L)^2-2v].
\]
Apply Cauchy for the positive semidefinite ordinary form to the scalar \(\psi\) and all components of \(\Phi\). By the same operator identity as (K.1),
\[
 \mathcal Q(\Phi,\psi)=-2E\psi Ae-b E\psi\nu\nu^\top e+(Fe) E\psi q.
\]
The normal term obeys \(|E\psi\nu\nu^\top e|^2\le b^2 v e^\top Se\). Also \(E\psi q=m b^2 L-J(s,1)\), so its absolute value is at most \(b^2(L+x\sqrt L)\). This proves (T.1) without a rank or pressure restriction. The required form Cauchy is on centered even fields only.

## 2. Anisotropy and radial tests

Write \(P=.254,\ .25\le b\le P,\ y=a/b,\ C_*=2.198/5.12,\ d_0=1-C_*,\ J_+=.136+.0368y,\ E_*=.98614-y\). By R184
\[
 T<.37020,\quad L<\min(.36,1.723E_*),\quad
 Q=1-b^2(y+L)>.926.
\]
Then \(M\succ .477 bI\) by (159.4) with \(c_0=.80\); also \(M\preceq.445 I\) by R170. Since \(L<.36\), the square center in (R.1) is at most .124 (use \(\sqrt L<.60\) rather than .714 in its formula; the upper value at 1 is \(<.12393\)). Thus writing \(d_*(y)\) for R184's affine rank caps,
\[
 d_0T\le T_0-.415(x-.124)_+^2,\qquad
 T_0=.4(d_*(y)-1+P^2 y)+J_+L .
\]
Assume \(Ze=c_* M e,\ c_*\ge c=.73\), and fix \(\rho=.422,\ h=c-Py\). Two elementary polynomial tests give
\[
 d_0(1.09-y+y^2/16+yL/8)>T_0,\qquad
 c\rho[d_0h^2+yT_0/16+d_0 y h L/32]>P T_0 .
\]
Use all six R184 intervals (including each endpoint both ways), with \(L=0,.36\) through .78 and \(L=0,1.723E_*\) on all later intervals. The first estimate does not require a generalized eigenvector. Degree-four Bernstein lower bounds after subtracting right sides are .000086 and .000030 respectively. By \(\zeta/b=T+y-B(y+2L)\) and (R.2), this proves
\[
 \zeta/b<1.09,\qquad R\le R_+(x)=.422-.57(x-.124)_+^2.
\]
Indeed \(bT\le PT,\ c-a\ge h,\ ab\ge y/16,\ 2ab^2\ge y/32\), and the multiplier on the subtracted square after solving the inequality for R is at least
\[
 \frac{(.415/d_0)(P-c\rho/16)}
 {c[.605^2+P^2(.3702)+2P^3(.605)(.36)]}>.588 .
\]

As in S98zzr, \(0\le x<.63\). Use
\[
 k_0=.3702-.935 x^2,\quad H_0=.6(.6+x),\qquad v_0=(.6+x)^2/2,
\quad
 n_0=\frac{4k_0/3+P H_0}{1.6825},\qquad
 N=\frac{2.374 k_0+P H_0}{1.6825}.
\]
Then the R179/R165 bounds become
\[
 \begin{aligned}
 \mathcal Y&\le n_0+\frac{1.11(1.09)^2+(1+1/.11)P^2 n_0v_0/.926}{.924^2}<1.98,\\
 P[.4791(1-1.2628x^2)(.6589+P(.532)(.6+x))+.7486]&<.283 .
 \end{aligned}
\]
Here \(\sqrt{.62(.3702)}<.4791,\ 1.2628<.935/(2(.3702))\) and \(\sqrt{.283(1.98)}<.7486\); use \(1.98(1-2(.283))>.62(.3702)(.283)\). Thus \(Z\prec.283I\), hence \(S\preceq Z/(1-.80P)\prec .356I\) by the normal Schur estimate. The angular and Z tests only require the first polynomial inequality and not the supposition \(c_*\ge.73\).

## 3. Saturation is incompatible with the ordinary covariance

For the hypothesized eigenvector,
\[
 f\le\sqrt{.422}+P\sqrt{.356(.80)/[(1-.80P)c]}<.828,\qquad
 K_e\le2\sqrt{.422}f+.074 f^2-.25/.80<.814.
\]
Use \(S\preceq .80F\), which also gives \(S\preceq Z/(1-.80P)\). For \(R\ge.34\), let \(v_*=\sqrt v/(.6+x)\le1/\sqrt 2\). By (T.1),
\[
 \frac{\sigma}{.6+x}
 \le\min\{\sqrt{.66}\,v_*,\
 \tfrac12\sqrt{.814(1-2v_*^2)}+.143v_*+.064\}<.436 .
\]
Indeed the first bound works up to .536, and the second decreases from \(<.43488\) thereafter. For \(R\le.34\) retain \(\sigma^2\le v_0(1-R)\).

Apply (K.1) at \(\lambda=.14\) with the M chord as in S98zzr, \(g=.477,\ U=.445\). All three penalties besides \(.026b^2N/t\) are bounded by \(.736\lambda^2\), because
\[
 .814/2+P^2(.80)/[4(1-.80P)c]+.828^2 P^2(.36)/.052<.736 .
\]
Use \(w=E(sA)e\), so \(|w|/\sqrt t\le\sqrt{Q R}+P\sigma\). Complete the square with weights \(1-\eta,\eta\); after division by \(Q-.283\) the bound decreases in Q. Thus
\[
 1.28\le .736(.14)^2+
 \frac{1.026P N}{gU}\left[\frac{U+gP}{c}-R\right]
 +1.14^2\frac{.926R/(1-\eta)+P^2\sigma_0^2/\eta}{.643}.
\]
On \(R\le.34\) put \(\sigma_0^2=v_0(1-R),\ \eta=.20\), checking \(R=0,.34\). On \(R\ge.34\) use \(\sigma_0^2=.436^2(.6+x)^2,\ \eta=.125\), checking \(R=.34,R_+(x)\) by affinity. Both give contradictions. In the order of the two §2 angular and Z tests followed by these four tests, the minima of ordinary degree-eight Bernstein coefficients of the positive gaps on pieces cut at \(x=0,.124,.25,.4,.63\) exceed
\[
 .00969,\quad .00216,\quad .53764,\quad .03602,\quad .11782,\quad .00492 .
\]
This proves the Z bound relative to M. The final \(S\preceq.73F\) follows from \(Z\succeq S-bSF^{-1}S\) as in S98zzj. The companion BigInt replay checks just the elementary polynomial signs, not the geometry.
