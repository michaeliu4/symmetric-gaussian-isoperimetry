# G142. At a small positive hazard-knot maximum a high cubic angle must occur

Suppose the T133 knot alternative holds, with smooth compact convex essentially full-rank centrally symmetric minimizing chamber, ordinary even stability, \(H=u-b\), \(0<b\le .065\), and the analytic hypotheses of V94–96, V100–101 and T141. Use the **actual** T131 paired secant with \(C\ge .56,\ |\gamma/b-1|\le.004\) (B061). Then
\[
                 \max_{\partial E}x>.38,\qquad
 x=\operatorname{tr}\alpha^3,\quad \alpha=A/s,\quad s=|A|.
\]
Thus the curvature cannot remain even moderately spread out. This is a necessary condition on a hypothetical gap, **not** an unrestricted theorem. The ingredients are one normalized spectral hinge across all angular bins and the curvature of the noninterpolated pressure-sphere height on the outer bins. No dimension or individual principal curvature patterns are enumerated.

Assume to the contrary \(x\le .38\). Throughout use \(G=s^4V,\ V=\operatorname{tr}\alpha^4-x^2,\ K=|\nabla A|^2-|\nabla s|^2,\ \delta=s^2-1+bsx,\ S=S(x)>0,\ S^2+bxS=1,\ {\cal D}=(s+1)(s-S)^2\). Take the **same** \(P,f,h,d,L=4,B=b/Eu,\Lambda\) and frozen \(D\) as in V100 with the V101 replacement .023 by .0065. Take the whole table \(W,N=c(x)(x-.066)_+^2\) of T141 restricted through its .40 row. We will prove
\[
 4(1-EY)\ge
 E[(W+.012)G+.006K+.003{\cal D}+.02(s-1)_+^4+N]-.49^2\Lambda .       \tag{142.1}
\]
T141 then gives \(EY\le1\), contradicting the positive knot gap. We use expectation of Gaussian perimeter probability and Y as in V94. In particular all auxiliary costs below are charged once, and the gradient inequality is used inside the expectation, not on independently truncated angular regions.

## 1. One compensated Codazzi inequality

Use the G141 hinge **instead of**, not together with, the V101 cubic. Write
\[
 F(t)=\tfrac{28}{5}(t-.47)_+^5,\qquad
 J=\sum_i a_i(a_i-x)F'(a_i),\qquad \nu_*=\min(s,1),
\]
where \(a_i\) are the principal fractions. The compensation in (141.1) adds its spatial form \({\cal H}\) at the price \(E{\cal H}=E[b s^3\nu_* J]\).

For \(x\le .10\) the hinge is inactive, and V101 §2 and the V100 small-angle radial proof continue without any modification. For \(x>.10\) put \(\theta=P/s-.0185\); here \(P_x=0\), \(D=D(.10)\in[-.010,.002]\) by (100.3). On the left \(s\le1\),
\[
 \theta\ge.0545+.043s+.054975s^2\ge.14s,\qquad
 \theta/s\le.265\quad(1/2\le s\le1).
\]
The lower ratio bound follows by completing the square; for the upper use \(.0665/s+.043+.054975s\) at the endpoints. On the right \(.14\le\theta\le.265\) by V101 §2. Thus G141 gives \(\theta K+{\cal H}\ge k\theta|\nabla s|^2\) with \(k=.46\) to \(1/2\), \(k=.88\) thereafter. We claim
\[
                 k\theta+P_s-f'^2-h'^2/d(.725s)>0 .
\]
For \(s\le1\), replace D by \(-.010\), \(1/d(.725s)\) by 1.05 to obtain concave quadratics. Their endpoint values on the two consecutive half intervals exceed \((.029,.00245)\), \((.040,.01899)\). For \(s\ge1\) use V101 §2 and
\[
 (1/d(.725s)-1.06)_+ h'^2
 \le(1.06\cdot.065\cdot.725s-.06)_+(.75\cdot.905)^2s^{-3.5}/.74<.00243
\]
by differentiating the monomial difference. The lower bound is then
\(.0065+.08\cdot.18-.12\cdot.002-.88\cdot.0185-.00243>0\).
Since \(\max a_i\le .38^{1/3}<.725\), this leaves \(.0185 EK\) in V94 after the hinge price.

For the V94 clipping defects, \(b^2h^2/d(.725s)^3<.008\): split at \(s=.5,1,4\), using the bounds \(1.28,1.15125,.905,.905/4^{.75}\) on h. Thus that contribution costs \(.008G\). For the \(R_h\) error use the unchanged V100 \(.0013{\cal D}\), and for \(sx>4\) the V101 estimate through \(x=.30\); further out it costs at most
\[
 .065\cdot.905^2\cdot.38\cdot(.095)^{1.5}{\cal D}/[.74(1-.095)]<.000885{\cal D}
\]
since \(s>4/.38\). Consequently by \(EG\le.62EK\) and \(.006+.020\cdot.62<.0185\) it suffices on \(x>.10\) to prove
\[
 L_0\ge W G+N+\epsilon{\cal D}+.02(s-1)_+^4+b s^3\nu_* J,
 \quad \epsilon=.0048\ (x\le.30),\quad .0052\ (x>.30),              \tag{142.2}
\]
using \(L_0\) of (94.1). As in V101 the estimates glue at the endpoints by piecewise Lipschitz tests; neither \(P\) nor the normalized hinge is jumped or cut at the outer bins.

## 2. Hinge prices through .30

The only new term of (142.2) on \(.10<x\le.30\) is the price for the changed hinge. As in G141,
\[
 0\le J\le 28z^2(1-z^2)(z-.47)_+^4\le .50(x-.14)^2+.00005,
 \qquad z=x^{1/3}.
\]
For the last sign expand the difference in degree eight on the intervals cut by \(.47,.50,.52,.54,.60,.67\); Bernstein minima exceed \(.000158,.0000156,.0000073,.0000636,.00109\), respectively. Thus use V101 §3 **with the final R172 coefficient .082** and replace its last price by \(bs^3[.50(x-.14)^2+.00005]\). The binomial lower bounds in the identical order and degrees as the V101 table become
\[
 .00132,\qquad .0000125,\qquad .0000875,\qquad
 (.0000883,.000405,.0398).
\]
This proves (142.2) through .30.

## 3. A secant-defect bound at real outer angles

For \(.30\le x\le.38\) use the real multiplicity \(d_*=1/x^2\), \(\xi=x S(x)\), and T131's functions \(\mathsf Y=1/\rho_{d_*+1}(1/\xi)\), \(\mathsf D=(1-m(\xi))\mathsf Y\). Put \(Y_x(s), Z_x=Y_x(S)\) as in R168. We claim
\[
       1-x^2/12\le Z_x,\qquad 4(1-Z_x)\ge .30(x-b)^2 .              \tag{142.3}
\]
The lower bound is R168's direct comparison with a pressure node; its proof only needs increasing \(\mathsf D,L\) and T131's lower Stirling remainder. For the upper let \(\xi_*\) be the larger active abscissa, i.e. the one for rank k. By T139 \(b>1/\sqrt k\), so the pressure radius exceeds \(\sqrt{k}\) and \(\xi_*<b\). The affine secants through the active pair for \(\mathsf D\) and \(\mathsf Y\) are upper bounds to their right here by T131, since \(d_*>3\).

Normalize the latter by \(\sqrt\pi e^{L(\xi_*)}\), where \(\log(\mathsf Y/\sqrt\pi)=J_0(d_*)+L(\xi)\) as in T131 §C. At \(\xi_*\) this normalized value is at least \(1-.0837\xi_*^2\), by \(J_0(d)\ge-1/(12d)\) and \(b\xi_*<.065^2\). Its secant slope is at least \(-.17\xi_*\), by \(-\partial_\xi J_0\le\xi(2-b\xi)/(12(1-b\xi)^2)\) on the nodal interval, where the normalized value is at most one. Thus the normalized secant at \(\xi\) is at least
\[
       1-.0837b^2-.17b(x-b),
\]
using \(\xi\le x\) and monotonicity of \(.0837v^2+.17v(x-v)\) for \(0\le v\le b\).

On the other hand \(J_0(d_*)\le -A_0\), where \(A_0=x^2/12-7x^6/360\), by integrating the T131 digamma-kernel lower polynomial to infinity. Also \(L'\le b^3/[12(1-b\xi)]\le .000024\). Therefore the actual normalized value is at most
\(e^{-A_0+.00001}\le1-A_0+x^4/288+.00001\).
Since the secants in the actual combination have constant value one, \(C-\gamma/2\ge.527\) and \(\sqrt\pi e^{L(\xi_*)}>1.772\),
\[
 4(1-Z_x)\ge
 4\cdot.527\cdot1.772\,\left[A_0-x^4/288-.00001-.0837b^2-.17b(x-b)\right]
 \ge .30(x-b)^2 .
\]
After subtracting the last term, the Bernstein minimum of degree \((2,6)\) on \([0,.065]\times[.30,.38]\) exceeds .00023. This proves (142.3) without interpolating between neighboring outer integer nodes.

## 4. Exact nodal slope and rational barrier

For these same real angles put \(q_*=x^2,\ u_*=1/S,\ t=s/S,\ d_x=-4Y_x'(S)/(2S+bx)\). We have
\[
 \begin{split}
  1+.011q_*&\le d_x\le1+.135q_*,\\
  4(1-Y_x(s))&\ge .30(x-b)^2+\delta\,d_x/g(t),\\
  g(t)&=1+.805(t-1)+.320(t-1)^2 .                                 \tag{142.4}
 \end{split}
\]
One may also use \(g(t)-.110(t-1)^3-.045(t-1)^4\) on \(0\le t\le1\).

Here are details for the constants, using the Stein expansion in R161. We have \(u_*\le1.013\). In the R168 recurrence put
\(P(q)=1+q/4+q^2/32-.04q^3\). The expression
\[
 (1+2q)^6[(1+q)^2P(q/(1+2q))^2-(1+2q)P(q)^2]/q^4
\]
has degree-nine Bernstein minimum \(>.00845\) on \([0,.145]\). Iterating the two-step gamma ratio as in R168, valid also at a real starting degree, gives \(\mu_{d_*}\ge P(q_*)\). In the R168 expansion of \(d_x\) the corresponding additional lower coefficient is \(4(1/32-.04\cdot .145)=.1018\). The two negative errors from the \(D_1\) term and the \(-.025q_*^2\tau\) remainder, divided by \(q_*\), are together at most
\[
 .065(1/12+.004/.09)\cdot.54(.38+.065)+.00345\cdot .38<.00331 .
\]
Thus the lower coefficient is at least
\(.1018(1-.145/12)-1/12-.0003-.00331>.011\), using (142.3). For the upper estimate use R171's \(\tau-T_0-q_*T_1\le q_*^2(T_2+.20q_*\tau)\). Here \(T_2\le.017\) by its R161 formula on \([1,1.013]\), \(\tau\le.51\), \(D_1\le.54(x+b)\) in the R168 convention. Hence the upper coefficient is at most
\[
 1.013/8+.0024+4.052\cdot.06526(.017+.20\cdot.145\cdot.51)\cdot.38<.135 .
\]

By (142.3), \(e_*=4(bZ_x-\gamma)/(bd_x)\in[-.07,.02]\). Use the R168 §2 comparison polynomial \({\cal H}\) with its \(q=q_*,u_0=1-S^2\in[0,.025], B=b^2,e=e_*\), and the indicated g. For clarity this polynomial comes from \(v=1-u_0,p=1+vt^2,w=(t-1)(1+vt),G_0=w'g-wg'\), and
\[
 \begin{split}
 N_0={}&-q_*vt[2tG_0g+t^2p(G_0'g-2G_0 g')]
 +(p^2+u_0t(vt^2-1))pgG_0+vtp^2g^2w\\
 &+vt(b^2p+2u_0t)(w-e_*g)g^2,\\
 {\cal H}={}&N_0[(p+4vt^2)g+3tpg']-N_0'tpg .
 \end{split}
\]
As in R168 take the lower endpoint contribution termwise for \(q_*,b^2,e_*,b^2 e_*\) over their coordinate intervals. For the quadratic g, use \(0\le q_*\le.145\), Bernstein degrees \((16,5)\) in \(t,u_0\) on the left and powers of \(t-1\) through degree 13 on the right (higher terms zero). The lower bounds are \(.04376,.13829\). For the quartic on the left take \(.09\le q_*\le.145\), Bernstein degrees \((22,5)\) on quarters of \([0,1]\); the corresponding bounds are \(.00504,.00814,.00834,.00812\). The two denominators are positive and increasing on the used pieces, the quotient \(w/g\) is twice continuously differentiable at 1, and the right-hand comparison and its transformed operator tend to the same finite limit as in R168. R159's one-dimensional differential comparison proves (142.4).

## 5. Paying the outer price on a radial band

Normally use \(J\le .30(x-.066)^2\) from G141. For \(.30<x\le.38\) and \(1.025\le z=s^{1/10}\le1.05\) we will instead cover the entire price by unspent angular gain:
\[
                   4(Y_x-Y)\ge (W+.031/s)G\ge W G+b s^3\nu_* J.       \tag{142.5}
\]
Indeed \(F'(a)=0\) for \(a\le.47\) and for \(.47<a\le.725\),
\[
 F'(a)/(a(a-x))\le 28(.725-.47)^4/[.725(.725-.38)]<.474 ,
\]
by monotonicity. Thus \(J\le .474\sum a_i^2(a_i-x)^2=.474V\), giving the second inequality.

For the first, here \(v=1-s^{-2}\in[.38,.624]\). Retain in T141 §1's angular integral the exponential \(e^{v y^2/2}\ge1+vy^2/2+v^2y^4/8\) rather than just the constant. In its five intervals up to 2 the lower bounds for the integrand without this exponential at the .40 row are \(.909,.779,.578,.344,.143\); the interval masses are bounded below as follows for the three coefficients, by T140's same alternating moment formula:
\[
 \begin{pmatrix}
 .150&.168&.200&.185&.138\\
 .050&.108&.190&.244&.240\\
 .009&.035&.091&.162&.211
 \end{pmatrix}.
\]
Since \(C\Gamma(5/2)>.744\), the angular gain divided by G is at least
\(s^{-5}(.346+.266v+.129v^2)\ge s^{-5}(.34+.031/(1-v)^2)\)
by concavity of the difference and the two endpoints. This proves (142.5), including \(V=0\) by the undiscounted comparison.

## 6. Outer radial comparison

Use V100 §3's \(T_\pm\), with \(p_0\) from V101 and the following substitutions for \(.30\le x\le.38\):
* Replace the standalone \(.15(x-.066)^2\) by
\[
       .30(x-b)^2-(.10+.30 b s^3)(x-.066)^2,
\]
omitting the \(.30 b s^3\) in the band (142.5). Use \(.0052\) in place of \(.0045\).
* In \(\mathfrak h\) use \(.135,.011\) instead of \(.15,.017\), respectively.
* With \(u=bx\), set \(g_-=g(s(1+u/2))\) from (142.4), using the quartic for \(s\le.75\). Take \(g_+=g_-+u^2s\,c(s)/8\), with \(c(s)=.81\) for the quartic and \(c(s)=.165+.66s\) otherwise. These bracket \(g(s/S)\) by \(1+u/2\le1/S\le1+u/2+u^2/8\) and differentiation.

These substitutions are lower bounds on the desired residual by (142.3)–(142.5) and the same sign choices as in V100. For completeness, using V100's tensor binomial rule with \(0\le b\le.065,\ .30\le x\le.38,\ B=b^2/2,b^2\), the coefficient minima exceed the following lower bounds:
\[
\begin{array}{c|c|c|c}
\text{expression}&\text{degrees }(b,x,\text{radial})&\text{radial cuts}&\text{lower bounds}\\\hline
 T_-g_-g_+&(11,11,15)&s:0,.35,.50,.75&.000734,.000729,.00232\\
 T_-g_-g_+&(7,7,11)&s:.75,1&.00769\\
 z^{15}T_+g_+&(5,5,75)&z:1,l&.00949\\
 z^{15}T_+g_+&(5,5,75)&z:l,1.025,1.04,1.05,1.065,\infty&
 .00267,.00453,.00714,.01756,.03865
\end{array}
\]
Here \(l=1.0015\), and ordinary powers about 1.065 replace the last radial Bernstein transform. The price is omitted precisely on the second and third intervals of the last row. This proves (142.2) also on the outer range, hence (142.1) and the asserted exclusion. We have only given scalar polynomial sign reductions in addition to the geometric argument, not an unrestricted solution or an exclusion of the large-angle regime.
