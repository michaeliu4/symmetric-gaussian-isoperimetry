# G162. Pressure-efficient Jacobi pairing and enlarged actual half window

The conclusions of G160–161 hold with
\[
                \boxed{\Delta_0=.000285,\qquad N_0=440000.}
\]
In particular this gives the value in every prescribed dimension \(N\ge N_0\) for \(|m-1/2|\le\Delta_0\), and reduces these dimensions to the dimension-free profile outside that interval, **not** computing the latter throughout. The transfer does not assume a paired-hazard contact. It uses actual spherical-pressure rigidity only through .005 (G158–159).

The main modification is geometric. Couple two ordinary even Jacobi tests with independently varying slopes. Matching their primitive to the T127 curvature drift permits a much smaller f slope to the left of the unit sphere than to the right. This maintains an integrated lower bound for the centered square, while lowering the uncentered cubic cost at the worst angular fraction. A direct consequence for the realized dimension-free profile is
\[
         0<b<17.5\Delta\quad(0<\Delta\le\Delta_0)
\]
for every supporting pressure b. The small univariate and bivariate sign checks, plus the analytic S98k supersolution check in three variables, use rational polynomial coefficients, not geometric enumeration or numerical quadrature. See **geometry-G162-replay** and **geometry-G162-output**; every cleared sign uses the transform in G126.

### 1. Pressure aperture and geometry

Use just G152's **first** slope, \(r=3,\ g=B+3.49t\), with \(x_0=\Delta_0,\ B=.066199\) and the same seven/eight crossing anchor. Lower bounds on the Bernstein minima for \(L,c_+-L,g,g',y,g-y,W\) are
\[
 .54973,\ .001340,\ .066199,\ 3.49,\ .03087,\ .03532,\ .000523
\]
in degrees \(2,2,1,0,2,2,14\). This time already
\(p_0+\int_0^Xg+1.5x_0^2-c_+>.000001298\).
The argument of G152 therefore puts every negative right slope below \(b_*:=.0662\) on and just beyond the closed interval. We use ordinary convex essential cores at regular masses there (G029); \(P_{\rm G}=I_\infty(1/2+\Delta)\ge c-b\Delta\) by concavity and B053, \(c=1/\sqrt\pi\).

Recheck the geometric estimates in G160 §2 as follows. With \(3b\) on the outside of (124.4), \(X<.150\). The T124 and T124a directional proofs remain valid using \(v_0(1.30b)/b>1.42\) and \(v_0'>-.08\) in that range: \(1.329\cdot1.30+.75\cdot1.42+(1-2.72b_*)^2/(2+b_*)>3.11\), and the alternative lower bound \(16\cdot1.42/9>2.52\) exceeds \(1.30+\sqrt{1.30/(1-b_*/2)}<2.46\). Thus T125 applies. The T129 §4 bracket is \(>.40\): on \(u\le.89\) the b derivative of f there is at most \(.0632u^2+.936u^4-u\le0\); at \(b=b_*\) the two quartic coefficient minima exceed .00579,.00175. For \(u\ge.89\) nothing changes. Hence
\[
 \zeta\le7.5b,\quad X\le b\zeta/(1-3b)<9.36b^2,\quad
 G=E(1+s)(s-1)^2<17.74 b^2
\]
using \(G\le b\zeta(x+\sqrt x),\ x=X/(b\zeta)\le(1-3b)^{-1}\).
The T126 clipping loss is at most
\[
 .075\cdot17.74b_*^2\left(\frac{2}{1-3b_*}+\frac{9.36b_*^2}{(1-3b_*)^2}\right)<.0150.
\]
Thus (126.1) holds with 1.016 in place of 1.015, and \(1.016b_*/(1-4b_*)<.092\).

### 2. A two-speed centered test

Use \(h(1)=1.15,\ f(1)=.67,\ P(1)=1-h(1)^2+f(1)^2=.1264\). Set
\[
 P'=f'^2+(1+.092s)h'^2,\quad H_*=h^2-f^2+sP
\]
with h,f continuous piecewise affine, slopes on the consecutive intervals given below.
\[
\begin{array}{c|rrrrrrrr}
 \text{right end}&.2&.4&.62&.85&1&1.05&1.18&1.4\\
 -h'&.08&.22&.305&.355&.379&.485&.465&.455\\
 f'&.03&.09&.13&.16&.17&.665&.665&.665\\\hline
 \text{right end}&1.65&2&2.5&3&4&5&\infty\\
 -h'&.45&.285&.22&.14&.10&.06&0\\
 f'&.665&.61&.61&.60&.60&.60&.60
\end{array}
\]
Here \(P(0)=.02366882096>0,\ h(0)=1.41560<1.42\), and
\(f\ge.67+.17(s-1)\). Therefore
\[
 Ef\ge.67-.085(X+G),\qquad b(Ef)^2/U>.217 b^2
\]
by §1, \(2(1-Es)=X+E(s-1)^2\), and \(bU\le2\).
Applying ordinary even stability to \(f-(Ef)u/U\), we have
\[
 E(1-s^2)f^2\ge b(Ef)^2/U - E f'^2|\nabla s|^2.
\]
Apply the extended (126.1) to h and add the drift of s tested against P, subtracting the displayed stability inequality. As in T127 the P' term cancels **both** derivative costs, and \(-PK/s\le0\). With \(Y_\alpha\) exactly T127's integral (\(C=1.5\) there), set
\[
 \Psi=(1-s^2)H_*-b\alpha s^2
       \left[\frac{1.016\,s h^2}{1-b\min(\alpha s,4)}+P\right]
       -4(Y_\alpha-1).
\]
The normal tube inequality \(E\sum_i\alpha_i^2Y_{\alpha_i}\ge(c-1.5b\Delta)/P_{\rm G}\), \(\alpha_i=\kappa_i/s\), gives
\[
 E\sum_i\alpha_i^2\Psi_{\alpha_i}+.217 b^2
 <4\left(1-\frac{c-1.5b\Delta}{P_{\rm G}}\right).                     \tag{162.1}
\]
No gradient coefficient beyond the clipping threshold was estimated by replacing \(\kappa_i\) by 4 in its numerator: here \(1+1.016b\kappa_i/[1-b\min(\kappa_i,4)]\le1+.092s\).

### 3. Radial reserves

The pointwise bounds needed in (162.1) are
\[
 \Psi\ge .12 b^2\quad (0<b\le.0662),\qquad
 \Psi\ge .36 b^2\quad (0<b\le.0091).                                \tag{162.2}
\]
On all sectors except the low-angle central sector we prove the latter with the larger pressure cap.

**Low curvature, \(0\le s\le.8\).** Extend G126's initial supersolution as in G160: in case II the \(\theta=1\) row at \(b_*\) has lower bounds \(.0969,.208,.673,49.65,1822\). Use G151's \(A_0,B_0\), and \(U=(1-s^2)H_*+4,\ M=1.074s h^2+P\), since \(1.016/(1-.8b_*)<1.074\). At collected degrees the lower bounds for the coefficients of \(pU^2-32,\ p^9[16(-A_0)(-4B_0)-M^2]\), \(p=1+s^2\), are respectively
\[
 (.293, .235, .135, .0415),\qquad
 (24.35,28.86,45.08,32.69)
\]
on the four intervals cut at \(.2,.4,.62\). The latter proves absorption of the pressure term by completing the square. Since \(U>0\) and \(p(U+4\sqrt{2/p})<21\) by \(h\le1.42,\ P\le.1264\), the first gives a reserve \(>.0415/21>.36b_*^2\).

**High curvature, \(s\ge1.65\).** Keep Q of T128. The four residual minima for \(b\le b_*\) are at least \(.001,.00998,.187,.001\). In the expressions \(N_0,N_1\) there replace \(B\) by \(b_*\), 1.015 by 1.016, use §2's splines, and subtract \(.36 b_*^2 p^4\) in \(N_0\), \(.36 b_*^2 w p^4\) in \(N_1\). The consecutive lower bounds at collected degree are
\[
 \begin{array}{c|rrrrrr}
 N_0&2.91&207&2488&16170&317733&.069\\
 N_1&4.63&25.9&333&2255&55660&.0219 .
 \end{array}
\]
The final column uses powers of \(s-5\). This proves the sign by the same affine endpoint comparison.

**Intermediate angles.** In S98k use \(b=b_* t\) and keep the same normalized variables and polynomials except for the following **additive** correction in the upper angular chamber only:
\[
 U_1\longmapsto U_1+t(.00015+.001 z),\qquad z=(\alpha-.35)/.65.
\]
The ODE residual has cleared coefficient minimum \(>.00000649\); initial margins \(>.00066\), and positivity at infinity follows directly from the nonnegative correction. For the scalar use \(\Psi-.36b^2\), clearing as in S98k with \(x=s/(1+s), w=1-x\), multiplier \(w^5(w-b\alpha x)\). In particular with \(h_1=wh,\ f_1=wf,\ P_1=w^2P\), the cleared H numerator is \(w(h_1^2-f_1^2)+xP_1\). Use the consecutive spline intervals from .8 to 1.65 when \(\alpha\in[.35,1]\), and from 1.2 to 1.65 when \(\alpha\in[0,.35]\). Minimum coefficients exceed .00000270 and .0000291, respectively. The exact degrees/transforms and the original two Chebyshev rows are given in the replay.

**Central angles, \(.8\le s\le1.2,\ 0\le\alpha\le.35\).** V87 §1 is valid here: its supersolution residual does not require a pressure bound, its comparison at zero holds coefficientwise, and both signed weights remain positive. Also \(1-b\alpha s>.97\). Use G160's exact tangential quadratic in \(r=\alpha/b\) with \(r_0=2.3\), upper endpoint \(.35/Z\). With \(Z=.0662,.0091\) the two coefficient triples in descending order are approximately
\[
 (.074684,-.297032,.324217),\quad (.025068,-.114623,.131615).
\]
Use the exact expressions, verifying \(Q_1<0,\ -Q_1(.35/Z)-2Q_0>0\). Then use G151's A,B with 1.016 in place of 1.015, this note's \(P,H_*,h\), and
\(D_1=-\varepsilon-Q_0+D/Z^2+(6-2F_u)/p\), where \(\varepsilon=.12,.36\) respectively. The D polynomials are positive by the coefficient test after division by \((s-1)^2\) on the two intervals meeting 1 (minimum after this rule on the five intervals \(>.00177\)). With eight equal subdivisions per spline interval as in G160, the minima for \(p^3 A,\ p^4(4AD_1-B^2)\) are bounded below respectively by \(.913,.0937\) in the first case and \(1.14,.261\) in the second. This gives (162.2) by completing the square.

### 4. Transfer

By (162.1) and the first reserve, \(.337 b^2<6b\Delta/c\), hence \(b<31.56\Delta<.0091\) since \(6/(.337c)<31.56\). Indeed \(31.56\cdot.000285<.0091\). The second reserve now gives
\[
 .577 b^2<\frac{6(b\Delta-\Delta^2)}{c-1.5\Delta^2}
 \le 10.636(b\Delta-\Delta^2)
\]
since \(P_{\rm G}\le c-1.5\Delta^2\) by T120. At \(b/\Delta=17.5\) the left side strictly exceeds the right side, and their difference increases thereafter. So \(b<17.5\Delta<.005\) through a slightly larger interval. Extend to arbitrary supporting pressures by right limits as in G160 (one can replace 17.5 by 17.49 in the strict numerical test before passing to limits).

Apply G158–159 and G150 at \(C=\inf_j C_j(b),\ \gamma=b\) with no knot condition. This gives the same central value and classification as in G160. For \(K=440000\), \(u=1/\sqrt{K-1}\) gives \(u/3+.37u^3<.000503<.000505<\sqrt\pi\Delta_0\). The rank transfer of G161 applies since \(160000<K\). This proves the claims.