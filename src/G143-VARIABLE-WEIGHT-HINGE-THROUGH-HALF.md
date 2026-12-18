# G143. A variable angular weight up to x=.50

This is a spatial and angular-price extension of G142; the radial sign above .38 **is not supplied here**. Use the hypotheses, notation and frozen trial functions of G142, but assume \(x\le .50\) on the whole chamber. It suffices to prove, pointwise on \(.38<x\le.50\),
\[
 L_{0,x}\ \ge\
 .10(x-.066)^2+.0062{\cal D}+.02(s-1)_+^4+
                       \eta b s^3(x-.066)^2,                        \tag{143.1}
\]
where \(L_{0,x}\) is (94.1) with the real-angle integral \(Y_x\) replacing the actual Y. Here \(\eta=0\) on \(1.02\le z=s^{1/10}\le1.06\), \(\eta=.12\) on \(1.06<z\le1.07\), and \(\eta=.36\) elsewhere. With this input the T141 contradiction (142.1) follows, with its full row through \(x=.50\).

The idea is to weight the angular hinge by the exact available radial reserve. Recovering the derivative of this weight, rather than discarding it, allows the same ordinary radial trials to pay the most anisotropic singleton directions.

## 1. Spatial form

Define
\[
 \theta(s)=P(s,.10)/s-.0185,\qquad \rho=s\theta'/\theta,\qquad k=.853 .
\]
We first prove \(\theta>0,\ \theta\le .233,\ -.28\le\rho\le3.2\), and
\[
     k\theta+P_s(s,.10)-f'^2-h'^2/d(.794s)>0 .                    \tag{143.2}
\]
All appearances of D without arguments in this proof mean the frozen \(D(.10)\in[-.010,.002]\) in V100. For \(s\le1\), \(\theta=.0645+D+.043s+.054975s^2\), with \(0\le\rho\le2\). Use \(1/d(.794s)\le1.055\) and \(D=-.010\) for the lower bound in (143.2); this concave quadratic has endpoint values \(>.050,.013\).

For \(s\ge1\), \(\theta=p_0/s^2+D/s^2-.0185>0\) by V101. Since \((p_0/s)'+.8p_0/s^2=1.06h'^2+f'^2+.0065\), put
\[
 M=k\theta-.8p_0/s^2-D/s^2+.0065,\qquad
 E_0=(1.06\cdot.065\cdot.794s-.06)(.75\cdot.905)^2s^{-3.5}/.74 .
\]
It suffices to have \(M>\max(0,E_0)\), since this bounds the positive part of \((1/d(.794s)-1.06)h'^2\). Multiply
\[
       .233-\theta,\quad s\theta'+.28\theta,\quad
        3.2\theta-s\theta',\quad M,\quad M-E_0
\]
by \(z^{35}\) and use V100's binomial rule in degree 35 on z intervals cut at \(1,l=1.0015,1.04,1.08,1.15\), ordinary powers of \(z-1.15\) thereafter. At the two D endpoints the minima across all pieces in the indicated order exceed
\[
               .00429,\quad .0124,\quad .0164,\quad .000017,\quad .00047.
\]

Now replace G141's hinge and weight everywhere by
\[
 y=(t-.55)_+/.244,\qquad g(t)=.46 y^2+.71 y^5,\qquad F'=g,\quad F(0)=0,
 \qquad N_*(s)=s^2\theta(s).
\]
Use \(\Phi=\operatorname{tr}F(\alpha)\) and
\({\cal H}=N_*\nabla_A^2\Phi(\nabla A,\nabla A)+N_*'\nabla s\cdot\nabla\Phi\).
The spatial assertion is
\[
                   \theta K+{\cal H}\ge k\theta|\nabla s|^2 .        \tag{143.3}
\]
The weight need only match the radial reserve where \(x>.10\); below or at .10 the hinge vanishes identically and we use V101 unchanged.

We have \(p=\max a_j\le.50^{1/3}<.794\),
\(t g'\ge12g\), and \(Q=\sum_j a_j^3[g(a_j)/a_j^2]\le x^{1/3}g(x^{1/3})\le .794g(.794)<.930\).
In G141's block proof divide by \(\theta\), so the pure K coefficient becomes \(a=1-Q>0\), and \(\rho\) is as above. For distinct indices the sign holds immediately. In singleton i notation let \(t=a_i,\ v_j=\nabla_i A_{jj},\ w=\partial_i s,\ D_j=v_j-a_jw\). Then \(\sum a_jD_j=0\) and the expression is
\[
 a\Big[\sum D_j^2+2\sum_{j\ne i}v_j^2\Big]
 +\sum_j g'(a_j)D_j^2+2\sum_{j\ne i} B(t,a_j)v_j^2
 +\rho w\sum_jg(a_j)D_j,
\quad B(t,r)=\frac{g(t)-g(r)}{t-r}.
\]
Use continuous extension at equal arguments. If w vanishes the result is clear; otherwise set \(w=1\) by homogeneity. The strengthened split
\[
             B(t,r)\ge g(t)/t+g(r)/r
\]
follows at \(t\ge r\) from monotonicity of \(g(t)/t^2\), taking zero ratios at zero. Thus each \(r=a_j>.55,\ j\ne i\) has its separate charge
\[
 g'(r)D_j^2+2g(r)(r+D_j)^2/r+\rho g(r)D_j
 \ge r g(r)\left[2-\frac{(4+\rho)^2}{4(2+r g'(r)/g(r))}\right]
 \ge k r g(r).
\]
This leaves the price \(k(a+t g(t))\). If \(t\le.55\) the elementary Codazzi estimate already gives \(2(1-t^2)a/(1+2t^2)>k a\).

For \(t>.55\) abbreviate \(g=g(t),\ P_1=1-t^2,\ D_1=a+P_1g',\ B_1=a+g/t\). By Cauchy, \(\sum D_j^2\ge D_i^2/P_1\) and \(\sum_{j\ne i}v_j^2\ge(P_1-tD_i)^2/P_1\). It suffices that
\[
 \frac{D_1 D_i^2+2 B_1(P_1-tD_i)^2}{P_1}+\rho gD_i
                       \ge k(a+t g).
\]
For fixed \(D_i\) this is affine in \(a\in[0,1-tg]\). The minimum over \(D_i\) on the left is
\[
                   2P_1B_1-\frac{P_1(4tB_1-\rho g)^2}{4(D_1+2t^2B_1)},
\]
worst at \(\rho=-.28\). For \(a=0\) use \(t g'\ge12g\), reducing to
\[
 4(2P_1-k t^2)(12P_1+2t^2)-t^2P_1(4.28)^2\ge0 .
\]
At \(a=1-tg\) the polynomial test is
\[
 4(D_1+2t^2B_1)(2P_1t B_1-kt)-tP_1(4t B_1+.28g)^2\ge0 .
\]
For \((tg'-12g)/(t-.55)\) and these last two polynomials the Bernstein minima in respective degrees \(4,4,15\) on the two pieces cut by \(.55,.675,.794\) are bounded below by
\((1.84,1.36),(16.30,.319),(.0156,.0174)\). This proves (143.3).

## 2. Paying the normalized hinge

Its cost on integration is exactly \(E[b s^3 J_*]\), where
\[
 J_*=\theta\sum a_i(a_i-x)g(a_i)\ge0.
\]
Since \(g(t)/t^2\) is increasing, writing \(t=x^{1/3}\),
\[
 J_*\le .233\,t^2(1-t^2)g(t)\le.50(x-.14)^2 .
\]
The latter inequality is obvious below .55 and on the two preceding pieces the degree-nine Bernstein minima of the difference exceed .00034 and .00148. Thus the G142 price for \(x\le .30\) suffices. For \(.30<x\le.38\) we have \(J_*\le.30(x-.066)^2\), and through .50 we have \(J_*\le.36(x-.066)^2\), by comparing the two quadratics only where the hinge is active.

A sharper comparison with the spectral variance is
\[
 J_*\le
 \begin{cases}
 .200 V & x\le.40,\\
 .432 V & x\le.50 .
 \end{cases}                                                        \tag{143.4}
\]
Indeed let \(X=.40,.50\) and \(m=.617,.694\), respectively. If \(p\le m\), compare the active summands individually by \(.233g(t)/(t(t-X))\) on \(.55<t\le m\); this is increasing by \(tg'\ge12g\), and at m the respective bounds are .063 and .366. If \(p>m\), only one summand is active since \(m^3+.55^3>X\). For weights \(a_i^2\) the variance satisfies \(V\ge p^2(p-x)^2/(1-p^2)\) by Cauchy on the remaining entries. Thus the upper cost ratio is
\(.233g(p)(1-p^2)/(p(p-X))\).
This is again increasing by \(pg'\ge12g\): \(11/p-2p/(1-p^2)-1/(p-X)>0\) on these intervals (use \(p\le.794,\ p-X\ge.194\)). Evaluating at .737 and .794 gives .197 and .4316. This proves (143.4). In particular the retained G142 §5 moment pays the whole hinge on its band when \(x\le.38\).

## 3. A continuous angular rebate

For \(.38<x\le.50,\ s>1,\ \lambda=1/s^2\), T141 §1 gives
\[
 \frac{4(Y_x-Y)}G\ \ge\ s^{-5} M(\lambda),\quad
 M(\lambda)=1.12\cdot.998\int_0^2 y^4
  e^{-\lambda y^2/2}(1-y^2/4)^2 f_*(y^2)\,dy,\quad
 f_*(v)=1-.0665v^2+.00175v^4.                                    \tag{143.5}
\]
If \(G=0\) take the undiscounted comparison. To see (143.5) keep the exponential in T140, put \(X=.50\) in T141, and combine \(e^{-D_X(y)}=e^{y^2/2}(1-y^2/4)^2\) with the two Gaussian factors. In that estimate the coefficients of y in p and its companion are bounded above by .4 and .636, while \(\ell\le.0368 y^4\). Hence the maximum of the two expressions bounding \(B_++B_-\) is at most \(2+1.36y^2\): the only nontrivial difference \(2+1.36y^2-(1+.4y)^2(1+.636y)\) has degree-three Bernstein minima \(>.049\) on pieces cut by \(0,1,1.5,2\). The lower bound for the reciprocal square root of the denominator follows from \(f_*>0\) on \([0,4]\) and
\[
  1-f_*^2[1+.0368 v^2(2+1.36v)+.0368^2v^4]\ge0 .
\]
After division by \(v^2\) the degree-ten Bernstein minima exceed .00082 on intervals cut by \(0,1,1.5,2,2.5,3,4\).

Replace the exponential in (143.5) by its lower Taylor polynomial through degree five in \(\lambda\) and integrate term by term. For the resulting polynomial \(M_-\), the degree-seven Bernstein lower bounds for
\(\lambda^2[M_-(\lambda)-w]\)
are
\[
\begin{array}{c|rr}
 &w=.26&w=.34\\\hline
 .3117\le\lambda\le.675& .02827&.02050\\
 .257\le\lambda\le.312 & .02084&.01556
\end{array}
\]
These intervals include the images of the z bands \([1.02,1.06]\), \([1.06,1.07]\), respectively. The gain in (143.5) after paying T141's \(W=w s^{-5}\) is therefore at least the tabulated coefficient times \(G/s\). Since \(.432\cdot .065=.02808\) and \(.20\cdot.065=.013\), this pays the whole price \(b s^3J_*\) on the first band and at least two thirds on the second by (143.4). This proves the asserted \(\eta\) rule.

## 4. Clipping and conclusion

For \(x\le .38\) all the lower bounds of G142 still apply: the unchanged trials are used off the hinge, (143.2)–(143.3) replace the Kato step, and §2 covers the new hinge payment. For \(.38<x\le.50\), use the cap \(.794s\) in V94. The cost \(b^2 h^2/d(.794s)^3<.008\) follows by the same four intervals as G142. The clipping loss is bounded by
\[
 .065\cdot.905^2\cdot.50\cdot(.125)^{3/2}{\cal D}/[.74(1-.125)]<.00182{\cal D}
\]
and the \(R_h\) loss is the unchanged \(.0013{\cal D}\). Thus \(.0062{\cal D}\) in (143.1) leaves \(.003{\cal D}\). The remaining steps of (142.1) now apply, proving the reduction.

An optional scalar observation for a direct ODE attack on (143.1) is
\[
                         4(1-Y_x(0))>-1.665.
\]
At T139's active \(\ell=1/\sqrt k<b,\ d=k\), write \(c=1/\sqrt\pi\). T131 gives
\[
 C=\rho_{d+1}(R)+\gamma(m_R-1/2)
 \le c e^{\ell^2/12-b^2/4}+1.004 b (R-\sqrt d)c e^{\ell^2/12}
 \le c+.285b^2.
\]
Indeed \(\sqrt d\) is the mode of the chi law and below its median (the density at each positive reflected distance is larger on the right, by expanding the log ratio), and \(R-\sqrt d\le b/2+\ell b^2/8\). Thus the displayed estimate at zero follows from
\(Y_x(0)\le\sqrt{2\pi} e^{b^2/2}(c+.285b^2)-.996 b^2\) by \(\sinh(bt)\ge bt\) for \(t\ge0\).
