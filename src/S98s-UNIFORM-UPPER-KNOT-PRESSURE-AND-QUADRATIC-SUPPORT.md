# S98s. Uniform ordinary upper-knot pressure and one-sided quadratic support

Write \(k\ge9,\ u=1/\sqrt k,\ v=1/\sqrt{k+1},\ z=u^2,\ \tau=\tau_{k,k+1},\ \delta=\tau-1/2,\ J=j_k(\tau)=j_{k+1}(\tau)\). Use R6, R139 in the campaign's scalar probability normalization. Then
\[
 0<b_k(\tau)-b_{k+1}(\tau)\le.17 u^3,\quad
 u<b_{k+1}(\tau)<b_k(\tau)\le u+.413u^3,\qquad \delta>.184u.             \tag{s.1}
\]
For the rest of the statement assume **prescribed ambient \(N=k+1\)**, \(P=I_N(\tau)\), and the B058 normalized deficit \(g=(J-P)/(1-8\delta)\) is a global maximum on the specified central interval. This includes the sharp case \(g=0\) when there are no positive gaps. Set \(\theta=b_{k+1}(\tau)-8g\). Every minimizing chamber in smaller-side orientation \(m=1-\tau\), with \(H-u_{\rm supp}=b\), has
\[
  u-.793u^3\ \le\theta\le b\le\theta+.17u^3,\qquad
 I_N(m+PT)\ge P[1+\theta T-(1-.437/k)T^2],\quad 0\le T\le .324u.       \tag{s.2}
\]
For \(k\ge10\), .437 may be replaced by .44, and R141's ten-dimensional calculation also proves this strengthening for \(k=9\). No convexity or spare line is used.

## 1. Scalar pressure spread

Use R139 notation \(t=\sqrt\pi(m_{\rm large}-.5),\ D(w,t)=\sqrt\pi\,j_{w^{-2}}(m_{\rm large}),\ Z(w,t)=R_{w^{-2}}(m_{\rm large})-1/w\), with baseline \(B(w)\) where \(Z=0\), \(A(w)=D(w,B(w))\), \(L=-(\log A)'/w,\ \beta=B'/A\). R6 and R139 give, on \(v\le w\le u\),
\[
 e^{-z/6}\le A\le1,\quad
 L\ge1/3-2w^4/15,\quad
 1/3+.05w^2\le\beta\le1/3+.0695 w^2,\quad
 0<\beta-L\le.0844 w^2.
\]
In particular \(.327<B'<.343\). The baseline pressure is \(w\); R139 gives \(\sqrt\pi\delta>B(u)\), \(b_{k+1}(\tau)>u\), and integrating the same baseline derivative bound from zero gives \(\delta>.184u\).

Take \(t_1=B(u)+.2u^3\). Since \(\Delta=u-v=u^3/(1+z+\sqrt{1+z})\) lies in \([.4618u^3,.5u^3]\), we have \(t_1-B(v)<.372u^3\). Throughout the strip \(B(w)\le t\le t_1\),
\[
 D\ge.97,\quad 0\le Z\le.384u^3,\qquad |Z_w+\beta|\le.30u^6.
\]
Indeed \(Z_t=1/D,\ D_t=Q(w,Z)=-2Z+w(Z^2-1)/(1+wZ)\ge-w-2Z\). Up to first contact with \(D=.97\) the displayed estimate on Z holds, hence \(D\ge e^{-z/6}-.372u^3(u+.768u^3)>.97\). For the other estimate start at \(Z_w=-\beta,\ D_w=Aw(\beta-L)\), and continue under \(|Z_w|\le.35\). The formulas \(Q_w=-(1-Z^2)/(1+wZ)^2,\ Q_Z=-1-(1-w^2)/(1+wZ)^2\) give \(|D_{wt}|\le1.7\), whence \(|D_w|\le(.0844+1.7\cdot.372)u^3\). Integrate \(Z_{wt}=-D_w/D^2\) to obtain the claim, which preserves the continuation bound.

Consequently
\[
 .307\le-D_{wt}\le1/3+.28z .
\]
For the lower bound use \(1-Z^2-2u Z-2(1/3+.0695z+.30z^3)>.307\). For the upper bound use \(1-(2-w^2)(1/3+.05w^2-.30z^3)+.7u Z\); this is at most \(1/3+(7/30)z+(.05+.7\cdot.384+.60/9)z^2<1/3+.28z\).

The uniform w-average of \(D_w(w,t_1)\) is at most
\[
 .0844u^3-.307(.2u^3+.327\Delta/2)<0.
\]
Thus \(D(u,t_1)<D(v,t_1)\), so the ordered crossing lies before \(t_1\). Integrate \(-D_{wt}\) in w at the crossing to obtain the pressure spread at most \((1/3+.28z)\Delta\le.17u^3\), using \(\sqrt{1+z}\ge1+.48z\). Finally \(Z(u,\sqrt\pi\delta)\le .2u^3/.97\) gives \(b_k\le u+.413u^3\), proving (s.1).

## 2. The deficit charge and quadratic coefficient

B058's affine support gives \(b_{k+1}-8g\le b\le b_k-8g\). B038 for the prescribed dimension, including \(A_N'\ge1/\pi\), gives
\[
 (1-8\delta)g=J-P\ge(1-\tau)(b_{k+1}-b)/\pi
\]
(trivial if \(b\ge b_{k+1}\)). Hence \(8g\le .17u^3/(1-\pi/4)<.793u^3\). This proves the pressure bounds. In particular the positive slope is not lost at the corner.

Since \(.549<P\le J\le1/\sqrt\pi\) by the upper-mass arc, concavity, and R6's baseline, \(PT\le\delta\) by (s.1). From \(\tau\) down to \(\tau-PT\) the restricted envelope is \(j_N\). Set \(R=R_N(\tau)\), \(y=R_N(\tau-PTt)\), \(a=R-y\), \(D_*(a)=J(1+k/y^2)/\rho_N(y)\), \(0\le t\le1\). Then \(R>\sqrt{k+1}\) since its pressure exceeds u, and \(y\ge\sqrt k\) (the half radius already exceeds the radial mode). Also \(.90Tt\le a\le Tt\): on this arc \(J\le\rho_N(y)\le\rho_N(\sqrt k)<.60\); for the latter integrate \(-(\log\rho_N)'=\beta_N\) from the mode to \(\sqrt{k+1}\), where \(\rho_N\le1/\sqrt\pi,\ \beta_N\le1/\sqrt{k+1}\), over length \(<1/(2\sqrt k)\).

At zero \(D_*(0)\le2-1/(k+1)\), and
\[
 D_*'(0)=2k/R^3-b_{k+1}(1+k/R^2)\le-1.7u^3.
\]
Indeed \(2t^3-1-t^2\) attains its maximum on \([0,s]\), \(s=1/\sqrt{1+z}\), at s, and \((1+s^2-2s^3)/z=s^2(1+2s^2/(1+s))\ge1.71\). Also with \(\beta_N(y)=y-k/y\),
\[
 D_*''=\frac J{\rho_N(y)}
 \left[\frac{6k}{y^4}-\frac{4k\beta_N(y)}{y^3}+
 (1+k/y^2)(1+k/y^2+\beta_N(y)^2)\right]\le5 .
\]
Taylor integration thus gives
\[
 \int_0^1(1-t) P b_N'(\tau-PTt)\,dt
 \le 1-\frac{1}{2(k+1)}-\frac{1.53u^3T}6+\frac{5T^2}{24}.
\]
By convexity in T check only zero and \(.324u\). In units \(1/k\) the saving at the latter is at least \(k/(2(k+1))+1.53\cdot.324/(6k)-5\cdot.324^2/24\), increasing for \(k\ge9\), greater than .437 at nine and .44 at ten. Apply B058's supporting affine subtraction to conclude (s.2). The identity of the restricted branch and the hazard initialization here are essential: this does not claim (s.2) through .324u when \(N>k+1\).

**Review.** Rank independently cold-passed the pressure-spread continuation, the deficit debit and the one-sided quadratic bounds.
