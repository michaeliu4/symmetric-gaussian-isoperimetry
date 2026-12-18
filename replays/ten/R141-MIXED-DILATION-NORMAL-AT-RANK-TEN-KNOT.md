# R141. A mixed dilation and normal test at the prescribed ten-dimensional knot

**Claim and assumptions.** Use \(n=10,\ d=9,\ m=\tau_{9,10},\ v=1-m,\ J=j_{10}(m)=j_9(m)\). Let \(\Omega\) be a smaller-side centrally symmetric minimizing chamber, \(\gamma(\Omega)=v,\ P=P(\Omega)=I_{10}(v)\le J\). Write
\[
 g=\frac{J-P}{1-8(m-.5)},\qquad \theta_0=b_{10}(m)-8g,\qquad b_i(y)=R_i(y)-(i-1)/R_i(y).
\]
Assume
\[
 P>.549,\quad .265<\theta_0\le b<.341,\quad I_{10}(v+PT)\ \ge\ P(1+\theta_0 T-.95T^2)\quad(0\le T\le.108),\qquad
 H-u=b,\quad 0\le b-\theta_0\le.006051 .                              \tag{141.1}
\]
Take ordinary even volume stability, the usual moment and regular-foot hypotheses of T31–32 (including their use after homotheties), and the uniform dilation bound R140. Then **\(U=E u>0\) is impossible.** Thus the adverse sign is excluded here without any hypothesis on origin membership. This lemma alone neither excludes a convex larger-side rank-ten chamber nor proves the full dimension-ten profile.

The assumptions (141.1) hold at a positive maximizing deficit of B058 at this knot. Indeed \(P\ge I_{10}(\tau_{7,8})>.549\) by the established larger-mass arc and monotonicity. The support and first variations give \(\theta_0\le b\le b_9(m)-8g\), and R140's crossing constants give
\[
 .265<\theta_0\le b<.341,\qquad b_9(m)-b_{10}(m)<.006051.
\]
The same argument applies to a putative additional minimizer at an already sharp prescribed profile (then \(g=0\)). For clarity, the right-hand, smaller-mass-variable side \(v+PT\), \(0\le T\le .108\), stays below one half and has restricted-envelope upper-rank candidate 10 in B058. We use the following short scalar check (Stability). Set \(R=R_{10}(m)>3.172,\ y=R_{10}(m-PTt)\), \(0\le t\le1\). Since \(\rho_{10}(y)\ge J\) down to the mode 3, \(y\ge R-Tt\ge3.064\). With \(z=R-y,\ \beta(y)=y-9/y,\ D(z)=J(1+9/y^2)/\rho_{10}(y)\), one has
\[
 D(0)<1.8946,\quad D'(0)=18/R^3-\beta(R)(1+9/R^2)<0,
\]
\[
 D''(z)=\left[54/y^4-36\beta(y)/y^3+
 (1+9/y^2)(1+9/y^2+\beta(y)^2)\right]J/\rho_{10}(y)<4.7 .
\]
Consequently \(\int_0^1(1-t)P b_{10}'(m-PTt)\,dt\le .9473+2.35(.108)^2/12<.95\), proving the middle bound of (141.1) by the affine B058 correction.

## 1. Dilation variables and uniform estimates

Assume \(U>0\) for a contradiction. Let \(E\) denote normalized Gaussian boundary expectation on the original chamber and set \(u=x\cdot\nu,\ t=|x|^2\). Use an expansion factor \(1+r\), \(0\le r\le .06\), and write
\[
 h=2r+r^2,\quad M(r)=(1+r)^9 E e^{-ht/2},\quad
 U_r=E_r u,\quad S(r)=\frac{\gamma((1+r)\Omega)-v}{P},
\]
where \(E_r\) is normalized tilt by \(e^{-ht/2}\). This r parametrizes the *length* dilation, not its squared increment h. Direct differentiation and radial stationarity give, with \(a(r)=1+r-1/(1+r)\),
\[
 S'=M U_r,\qquad
 M'=M\left[\frac b{1+r}U_r-a(r)E_r u^2\right],
 \qquad U_r'=-(1+r)\operatorname{Cov}_r(u,t).
\]
The formula for mass follows by differentiating the dilated volume, or Gaussian divergence. Uniformly,
\[
 .968<M<1.03,\quad M'\le1.06,\quad
 E_r t\le10.1,\quad E_r t^2\le150,\quad (1+r)^2\operatorname{Var}_r t\le27 . \tag{141.2}
\]
For the first bounds use R140 and Jensen \(M\ge\exp(-9r^2)\) from \(Et=9-bU\). For the others set \(X=E_r t,\ Y=E_r t^2\). The stationarity identities with \(e^{-ht/2},t e^{-ht/2}\) give
\[
 (1+h)X=9-bU_r+h E_r u^2,\qquad
 (1+h)Y=11X-bE_r(tu)+h E_r(tu^2)-2 E_r u^2.
\]
As \(u^2\le t\), \(X\le9+b\sqrt X,\ Y\le11X+b\sqrt{XY}\), giving the stated bounds. When \(U_r\ge0\), \(X\le9\) gives \(M'\le1.03(.341)3<1.06\), and otherwise the derivative is negative. With \(y=(1+r)\sqrt{\operatorname{Var}_r t}\), subtraction of the identities gives
\[
 y^2=2(X-E_r u^2)-\operatorname{Cov}_r(t,bu-hu^2)
 \le 18+(b^2/8)(y+2)^2+.124\sqrt{150}\, y .
\]
Here \(X-E_r u^2=(9-bU_r-E_r u^2)/(1+h)\); combine the linear terms involving \(u\) and maximize \(-2 z^2+b(y+2)z\) in \(z=\sqrt{E_r u^2/(1+h)}\). The displayed inequality implies \(y^2<27\).

We also need a small lower bound when the tilt reverses sign. Ordinary centered stability gives \(\operatorname{Var}u\le (U^2+bU)/2\) by S7. The second moment of the normalized tilt is
\[
 \frac{E e^{-ht}}{(E e^{-ht/2})^2}
 \le \left[\frac{(1+h)^2}{1+2h}\right]^{9/2}\frac{1.03}{.968^2}<1.17
\]
using R140 at \(2h\). Therefore
\[
 U_r\ge U-\sqrt{.085\,U(U+.341)}\ge-.0075,\qquad S(r)>-.00047 .       \tag{141.3}
\]

Stop at the first \(R\in(0,.06]\) with \(S(R)=.108\), or at \(R=.06\) if that does not happen. In the first case \(R\ge.034\), since \(S'\le3.09\). Write \(S=S(R),\ M_R=M(R)\), and introduce
\[
 L=\int_0^R M,\quad A=\int_0^R Ma,\quad B=\int_0^R M\,r/(1+r),\quad w=S/L .
\]
They satisfy
\[
 .989R\le L\le1.03R,\quad A\ge(1-.726R)L^2,\quad .45R\le B/L\le R. \tag{141.4}
\]
Indeed \(M\ge1-9r^2\), and \(\int_0^r M\le r+.53r^2\) by (141.2). Since \(a\ge2r-r^2\),
\(L^2-A\le 2.06\int_0^R Mr^2\le 2.06(1.03)R^3/3\).
Also \(B\ge .968(R^2/2-R^3/3)\).

## 2. An averaged estimate paying the covariance

For a nonnegative endpoint shift \(\sigma\), put
\[
 D_\sigma=M_R-1-\theta_0 S+.95S^2
 +\sigma M_R\left[\frac b{1+R}-\theta_0-a(R) U_R+1.9 S\right]
 +\sigma^2 M_R(.95M_R-.1).
\]
The supporting profile implies \(D_0\ge0\) if \(0\le S\le.108\). Section 4 will show \(D_\sigma\ge0\) also for \(-.00047\le S<.01,\ R=.06,\ \sigma=.006\).

For either shift we have
\[
\begin{split}
 D_\sigma\le{}&
  (b-\theta_0-bB/L)S+(.95-A/L^2)S^2\\
 &+\sigma M_R\left[\frac b{1+R}-\theta_0+(1.9-a(R)/L)S
                  +\sigma(.95M_R-.1)\right]+\mathcal E_\sigma,\\
 \mathcal E_0\le{}&.088 R^4(b+4|w|)^2,\qquad
 \mathcal E_\sigma\le .176 R^4(b+4|w|)^2+16.8 R^2\sigma^2.             \tag{141.5}
\end{split}
\]
To see this, integrate \(M'\), expand \(E_r u^2=w^2+2w(U_r-w)+E_r(u-w)^2\), and retain the terms independent of \(U_r-w\) as the displayed main terms. The error is at most
\[
 \int_0^R M c(r)(U_r-w)\,dr-\sigma M_R a(R)(U_R-w)
       -\int_0^R M a\,\operatorname{Var}_r u\,dr ,
 \qquad c(r)=-br/(1+r)-2a(r)w .
\]
The constant \(b-\theta_0\) integrates against \(U_r-w\) to zero. Define
\[
 k(r)=\int_0^r M(q)\left[c(q)-L^{-1}\int_0^R Mc+
                          L^{-1}\sigma M_R a(R)\right]\,dq .
\]
Then \(k(R)=\sigma M_R a(R)\); integration by parts combines both linear terms to \(-\int k U_r'\). By (141.2), Cauchy and completion of a square the error is bounded by
\[
             \frac{27}{4}\int_0^R\frac{k(r)^2}{M(r)a(r)}\,dr .
\]
The part \(k_0\) with zero shift satisfies
\[
 |k_0(r)|\le1.073(b+4|w|)\,r(R-r)/2 .
\]
Indeed write \(k_0=L^{-1}\int_0^r\int_r^R M(q)M(p)[c(q)-c(p)]\,dp\,dq\), using \({\rm Lip}(c)\le b+4|w|\). Bound \(M(q)M(p)/L\le1.03^2/(.989R)<1.073/R\). Also \(|k-k_0|\le 2.15\,\sigma r\) by (141.2),(141.4). Using \(a(r)\ge1.94r,\ \int_0^R r(R-r)^2dr=R^4/12\) now gives (141.5) (for nonzero shift use \((x+y)^2\le2x^2+2y^2\)).

## 3. Numerical margins, with no search

For \(S\ge.01\), take \(\sigma=0\). By (141.5),
\[
 \frac{D_0}{S}\le
 .006051-.265(.45)R+(-.05+.726R)S
        +.088 R^4(.341+4S/(.989R))^2/S.
\]
If \(S=.108,\ R\in[.034,.06]\), the right side is convex in R. If \(R=.06,\ S\in[.01,.108]\), it is convex in S. At the three possible endpoints it is below \(-.00054,-.00118,-.00105\), respectively. Thus \(D_0<0\), impossible.

Otherwise \(R=.06,\ -.00047<S<.01\), and take \(\sigma=.006\). The main terms in the first line of (141.5) total at most \(.341(.06)(.00047)<.0000097\): both are nonpositive when \(S\ge0\). The shift term is at most
\[
 .006(.968)[.006051-.265(.06)/1.06+.066(.01)+.006(.95(1.03)-.1)]
 <-.0000175
\]
using \(|1.9-a(R)/L|<.066\) by (141.4). The error is at most
\[
 .176(.06)^4(.341+4(.01)/(.989(.06)))^2+16.8(.06)^2(.006)^2<.0000046 .
\]
Again \(D_\sigma<0\). It remains to justify the profile lower bound on \(D_\sigma\) allowing this mixed endpoint.

## 4. The normal leg

After the dilation by \(1+R=1.06\), advance the outer signed-distance front by \(y\) up to \(\sigma=.006\). Put
\[
 \lambda=\frac{b}{1+R}-a(R)u,\qquad
 f_y=\exp(\lambda y-y^2/2).
\]
On each regular ray before the cut locus the area density relative to dilated Gaussian area is
\(f_y\prod_i\psi(y\kappa_i/(1+R))\), with \(\psi(z)=(1+z)_+e^{-z}\), and zero thereafter. Thus it is \(f_y e_y\) for a nonincreasing \(0\le e_y\le1\), including the cut by taking strict precut rays. The volume gained has formula \(P M_R\int_0^\sigma E_R f_y e_y\,dy\) by coarea and normal coordinates from regular nearest points. For almost every endpoint \(\sigma\), the perimeter ratio is at most \(M_R E_R f_\sigma e_\sigma\) by the same formula. Use a sequence of such endpoints tending to the desired one, or the left limit of the decreasing factor for the upper perimeter bound by semicontinuity. This step uses T31's exclusion of singular nearest points, unchanged under a homothety.

Here are elementary moment estimates for the small shift:
\[
 E_R e^{\sigma|\lambda|}<1.08,\qquad
 E_R(|\lambda|+\sigma)\le.71,\qquad
 E_R[(|\lambda|+\sigma)^2 e^{\sigma|\lambda|}]<.54 .
\]
Indeed \(|\lambda|\le.322+.117\sqrt t\) and \(\sigma|\lambda|\le.0023+.00036t\). The extra tilt changes \(h=.1236\) to \(h'=.12288\), for which the normalizing ratio multiplied by \(e^{.0023}\) is at most
\[
 e^{.0023}[(1+h)/(1+h')]^{9/2}(1.03/.968)<1.08.
\]
Use (141.2) at either tilt and \(.328+.117\sqrt{10.1}<.701\).

Set \(T=S+M_R\int_0^\sigma E_R f_y e_y\,dy\), the actual endpoint change in volume divided by P. One has \(0<T<.018\). Indeed the upper bound follows from \(S<.01\) and the first moment estimate; all intermediate masses lie between .43 and .45. The Gaussian perimeter at such masses exceeds .3 by ordinary Gaussian isoperimetry (or sharp symmetric half and concavity). By coarea this pays much more than any initial negative \(PS\). Set \(\theta=\theta_0-1.9T\in(0,.341)\). Then (141.1) gives \(P_{\rm end}/P\ge1+\theta T+.95T^2\).

Subtract the true gained volume times \(\theta\) from the upper perimeter bound. Ray monotonicity and \(\theta\ge0\) give
\[
 P_{\rm end}/P-\theta(T-S)
 \le M_R E_R\max\{f_\sigma-\theta\int_0^\sigma f_y\,dy,0\}
 \le M_R[1+\sigma(E_R\lambda-\theta)-.1\sigma^2].
\]
To verify the second inequality the maximum is bounded pointwise by
\[
 f_\sigma-\theta\sigma+\tfrac12\theta(|\lambda|+\sigma)\sigma^2
                 +.003\lambda^2\sigma^2 .
\]
This dominates the first entry by \(f_y\ge1-(|\lambda|+\sigma)y\), and is nonnegative since \(f_\sigma>.36\) if \(\sigma|\lambda|\le1\), while \(.003>\theta\sigma\) otherwise. By \(e^x\le 1+x+\tfrac12x^2e^{x_+}\) and the moment estimates, the second-order cost coefficient is at most
\(-.5+.54/2+.341(.71)/2+.003(.54)<-.1\).
Combining with the lower bound gives
\[
 0\le M_R[1+\sigma(E_R\lambda-\theta)-.1\sigma^2]-1-\theta S-.95 T^2
       =D_\sigma-.95(T-S-\sigma M_R)^2 .
\]
This is the required \(D_\sigma\ge0\), completing the contradiction.

