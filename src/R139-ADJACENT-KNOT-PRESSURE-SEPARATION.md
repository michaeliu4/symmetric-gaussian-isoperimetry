# R139. A pressure separation at every remaining radial switch

For each integer \(k\ge8\) let \(\tau=\tau_{k,k+1}\) be the larger-side crossing of the probability Gaussian radial profiles \(j_k,j_{k+1}\). Write \(b_i(m)=R_i(m)-(i-1)/R_i(m)\), \(R_i=F_i^{-1}\) for the \(\chi_i\) quantile. Then
\[
            b_{k+1}(\tau)>\frac1{\sqrt k}>\frac1{R_k(\tau)} .
\]
Only the scalar R6 comparison formulas are used, not any version of the Gaussian or projective profile conjectures. Decimal constants below denote rational bounds.

## A. The small improvement to the R6 baseline

Recall \(D(w,t)=\sqrt\pi\,j_{w^{-2}}(m),\ Z(w,t)=R_{w^{-2}}(m)-1/w,\ t=\sqrt\pi(m-1/2)\). Let \(m\) here be variable. Denote the baseline \(Z=0\) by \(t=B(w)\) and use
\[
 A=D(w,B(w)),\quad L=-(\log A)'/w,\quad
 \beta=B'/A,\quad \varepsilon=\beta-L.
\]
For \(0<w^2=z\le1/8\) one has the following strengthening of R6:
\[
       \beta\ge1/3+.05z,\qquad \varepsilon/z\ge1/15+.02z.               \tag{139.1}
\]
To check this, write \(c=8/135\) and use the inverse-branch function \(\xi(r)\) from R6. We first prove
\[
                       \xi'(2t)/c\ge1-4t/21-.32t^2\quad(t\ge0).       \tag{139.2}
\]
In this auxiliary formula t is just a nonnegative variable. In the Berg–Pedersen positive representation used in R6 put \(y=\tanh t,\ T=2V-1\in[-1,1]\). Thus
\[
  \xi'(2t)/c=(1-y^2)\mathbb E(1+yT)^{-2},
\quad (\mathbb E T,\mathbb E T^2,\mathbb E T^3)
   =(2/21,\ 55/189,\ 15572/280665)=(\mu,\nu,\omega).
\]
For reproducibility, if \(e^p-1-p=X^2/2\) with \(p=X+O(X^2)\), the coefficients of \(p\) at degrees 2 through 10 by direct substitution are
\[
 -1/6,\ 1/36,\ -1/270,\ 1/4320,\ 1/17010,\ -139/5443200,\
 1/204120,\ -571/2351462400,\ -281/1515591000 .
\]
Differentiate \(-p(\sqrt{2r})-p(-\sqrt{2r})\) in r to obtain
\(\xi(r)=2/3+c r-8r^2/2835-16r^3/25515+2248r^4/37889775+O(r^5)\).
Comparing at \(r=2\operatorname{atanh} y\) gives the moments displayed above. The inverse is analytic by factoring off the square before inversion.

Now \((1+x)^{-2}\ge1-2x+3x^2-4x^3\) for \(|x|<1\). Put \(T_0=y+y^3/3+y^5/5+y^7/7\le t\). It suffices that
\[
 [ (1-y^2)(1-2\mu y+3\nu y^2-4\omega y^3)-1+2\mu T_0+.32T_0^2 ]/y^2
\]
be nonnegative on \([0,1]\), which follows by multiplying out: its degree-12 Bernstein coefficients have minimum \(122593/7940625>0\) at index 9. Here and below, for degree n use \(\sum_i c_i{\binom ji}/{\binom ni}\) at index j for the polynomial \(\sum c_i y^i\), with the interval scaled to \([0,1]\).

Thus \(h_i=\int_0^\infty s^i e^{-s}\xi'(2zs)\,ds\) obeys
\[
       h_0\ge c(1-4z/21-.64z^2),\qquad
       h_1\ge c(1-8z/21-1.92z^2).
\]
Also \(L\le L_0=1/3-2z^2/15+16z^4/63\) by the same Binet formula as R6, using the next positive term \(t^4/30240\) in the partial fraction upper bound for \([1/(e^t-1)-1/t+1/2]/t\); this bound follows by the finite geometric expansion of each reciprocal with negative remainder. Substitute these three estimates in \(\beta=(1-zL)(1/3+zh_0)+2zh_1\) to get the lower polynomial \(\beta_0\). The two degree-7 polynomials
\[
 (\beta_0-1/3)/z-.05,\qquad (\beta_0-L_0)/z-1/15-.02 z
\]
have Bernstein minima respectively \(86106067/22861440000>0\) and zero on \(0\le z\le1/8\), proving (139.1).

## B. Integrate along the rank interval

Put \(u=1/\sqrt k,\ v=1/\sqrt{k+1},\ \Delta=u-v,\ z=u^2\). In particular \(\Delta\le u^3/2\). Choose \(t_0\) with \(-D_t(v,t_0)=u\), i.e. the larger rank's pressure is u. Then \(Z_0=Z(v,t_0)>0\) and
\[
 \Delta=Z_0\left(1+\frac{1-v^2}{1+v Z_0}\right).
\]
Indeed R6 gives
\[
 D_t=Q(w,Z)=-2Z+w(Z^2-1)/(1+wZ),\quad Z_t=1/D.
\]
First \(Z_0<\Delta\), whence \(vZ_0\le z^2/2\). Substituting once more gives \(Z_0\le.54\Delta\), so \(vZ_0\le.27z^2\) and the parenthesis is at least \(2-z+.6z^2\) since \(z-v^2=z^2/(1+z)\). Also \(Z_0\ge\Delta/2\). As \(A\ge e^{-z/6}>.979\) by R6 and \(D_t\ge-w-2Z\) for \(Z\ge0\), on this initial step \(D\ge.97\) (integrate \(D_Z=QD\)). Hence
\[
 .485\Delta\le t_0-B(v)\le A(v)\Delta/(2-z+.6z^2).
\]
Since \(\beta\le1/3+.0695z<.343\) by R6, it follows \(t_0>B(w)\) for \(v\le w\le u\), already giving \(R_k(m_0)>\sqrt k\), \(m_0=1/2+t_0/\sqrt\pi\).

On the full strip \(v\le w\le u,\ B(w)\le t\le t_0\) one has \(t-B(w)\le.267u^3,\ D\ge.97,\ 0\le Z\le.276u^3\), using \(Z_t=1/D\) and \(D_t\ge-w-2Z\) up to a possible first contact with .97. Also
\[
                  -D_{wt}\le1/3+.27z.                              \tag{139.3}
\]
Indeed start with \(-Z_w=\beta,\ D_w=Aw\varepsilon\) on the baseline and continue under \(|Z_w|\le.35\). Then \(|D_{wt}|\le1.7\) by Q, so \(|D_w|\le.56u^3\) since \(\varepsilon\le.103 w^2\) by R6. Thus \(|Z_w+\beta|\le .267\cdot.56 u^6/.97^2\le.16z^3\), preserving the continuation bound. Using \(Q_w=-(1-Z^2)/(1+wZ)^2,\ Q_Z=-1-(1-w^2)/(1+wZ)^2\), obtain
\[
 -D_{wt}\le 1-(2-w^2)\beta+.552\cdot.35 z^2+.32 z^3
 \le 1/3+.27z
\]
by (139.1) at \(w^2\).

Average \(D_w(w,t_0)\) uniformly over \(v\le w\le u\), denoting the average by brackets. By (139.1), (139.3), and \(B'=A\beta\ge A(u)/3\),
\[
 \frac{\langle D_w(w,t_0)\rangle}{A(u)}
 \ge (1/15+.02v^2)\langle w^3\rangle
 - (1/3+.27z)\Delta
   \left(\frac{A(v)/A(u)}{2-z+.6z^2}-1/6\right).
\]
Since \(A(v)/A(u)\le e^{(z-v^2)/6}\le1+.17z^2\), the fraction inside parentheses is at most \(.5+.26z\) by multiplication. Moreover \(\Delta/\langle w^3\rangle\le1/2\): writing \(\rho=v/u\), the ratio equals \(4\rho^2/[(1+\rho)^2(1+\rho^2)]\). Finally
\[
 1/15+.017z-\tfrac12(1/3+.27z)(1/3+.26z)>0
\]
by either endpoint, and \(.02v^2>.017z\). Consequently \(D(u,t_0)>D(v,t_0)\). The single crossing puts \(m_0<\tau\), proving the two claimed strict inequalities by monotonicity of both radius and pressure.

**Internal check.** Transport independently cold-read the strengthened R6 moment bounds and the one-rank integration.
