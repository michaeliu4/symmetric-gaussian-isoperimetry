# G158. A projected support charge through .005 at arbitrary pressure

Retain all the hypotheses of G145, V88 and V94 with corrected V105 clipping, so the core is ordinarily even stable, compact, smooth, convex, centrally symmetric, actually minimizing on the larger side and \(0<b\le .005\). No optimizing knot is assumed. All expectations are normalized surface expectations. We use the symbols of G146 and V94, in particular \(s=|A|,\ q=s^2,\ \alpha=A/s,\ x=\operatorname{tr}\alpha^3,\ V=\operatorname{tr}\alpha^4-x^2,\ G=s^4V,\ K=s^2|\nabla\alpha|^2,\ B=b/Eu,\ \Lambda=1-Eq-B,\ H_0=E(1+s)(s-1)^2,\ \mathcal D=(1+s)(s-S)^2,\ S^2+bxS=1\).

Take \(w=.008+.064\min(q,1)\) and
\[
 W=\begin{cases}
 .72{\cal B}_{1.14}&x\le.10,\\
 .655{\cal B}_{.8}&.10<x\le.20,\\
 .42{\cal B}_{0}&.20<x\le.30,\\
 0&x>.30,
 \end{cases}
\quad
 {\cal B}_\theta=
 \begin{cases}
 (2/(1+q))^{5/2}&s\le1,\\
 s^{-5}\exp(\theta(1-s^{-2}))&1<s\le2,\\
 0&s>2 .
 \end{cases}
\]
Then
\[
 .615^2\Lambda\le .998 E[(w+W)G+.006K+.00022{\cal D}].              \tag{158.1}
\]
Compared to G146, the angle at which the price is earned now matters: weight beyond .10 is obtained against the **real-angle** kernel (T140, T145; \(C\ge1/\sqrt\pi,\gamma=b\)). There is no additional interpolation expense there.

## 1. Projection and concentration

Use \(M=EA,\ Z=EA^2,\ D=M-bZ\). As in G146, for \(L:D=0,\ |L|_F=1\) put \(y=L:\alpha\), \(t=\operatorname{tr} LDL^\top/(.498b)\ge1\). By V88, \(\Lambda\le\sup_L(L:Z)^2/(.498t)\), with the zero functional trivial. We claim
\[
 E q y^2\le 5.8 b^2+.009 b(t-1).
\]
Use the T146 projection onto the tangential columns, with \(W_0=\alpha+x\nu\nu^\top,\ C_0=EsW_0/Es,\ e_L=L:C_0\). Then
\[
 y-e_L=L^\top:(W_0-C_0)\Pi-\nu^\top L C_0\nu,\qquad
 \|s(y-e_L)\|_2\le \sqrt{5.1}b+\|sLC_0\nu\|_2
\]
by G145. Here \(E q\nu\nu^\top=Z\preceq .009I\) and \(E\nu\nu^\top\preceq Z/(1-.104b)\) by T125 and G145. Also \(M\succeq .499 b I,\ |M|_{\rm op}<.095,\ M\preceq D/(1-.104b)\), so
\[
 |L(M-.499bI)|_F^2\le .095\cdot.499 b(t-1),\qquad
 |E s x\nu\nu^\top|_{\rm op}\le \sqrt{14\cdot.009/(1-.104b)}\, b .
\]
Consequently \(\|sLC_0\nu\|_2\le .0812 b+.0207\sqrt{b(t-1)}\) by \(Es>.9996\). This bounds the q-centered variance of y by \((2.34b+.021\sqrt{b(t-1)})^2\). The q-unshifted moment follows by \(Es y=bL:Z\) and
\[
 |Eqy|^2/Eq\le [2b^2\cdot.009+2H_0 E qy^2]/Eq .
\]
Indeed \(2.34^2/5.77+.021^2/.009<.999\); one may instead use \(2.34^2/5.77+.021^2/.00899<.999\), giving the claimed coefficients since \(H_0\le5.9b^2,\ Eq>.9997\).

Put \(m=Esx/Es\le3.75b,\ \tau=mS(m)\). As in G146, \(Eq(x-m)^2\le[(4/3) EK+bE\mathcal D]/(2-1.25 b)\) by V95, using \(s^3\le1.25q+\mathcal D\). Thus
\[
 \|sx-\tau\|_2\le.83\sqrt{EK}+.09\sqrt{E\mathcal D}.
\]
Indeed \(|S'|\le .0025\) and \(\|x-m\|_2\le2\|s(x-m)\|_2+2.03\sqrt{E\mathcal D}\) by splitting at .5.

To control the reciprocal on exceptional angles put \(J=(j-.27)_+,\ j=\arcsin(\min(x,.30)^{1/3})\). As in T146, \(q|\nabla j|^2\le K\) and j as a function of x is concave. Since \(Eq x/Eq\le b\sqrt{14/Eq}\), the q-mean of j is below .27. Apply the V95 centered ground estimate with \(j-Esj/Es\), of absolute value below .74, to obtain
\[
              E q J^2\le(EK+.55 b H_0)/(2-1.25b) .
\]
Here J dominates \(0,.21,.35,.46\) respectively on the four W pieces by elementary sine bounds.

## 2. The reciprocal and conclusion

The following is a pointwise inequality:
\[
 \frac1{w+W}\le 1.263+1.30(q-1)+.30(q-1)_+
                       +135(1+s)(s-1)^2+80 q J^2 .
\]
For a short verification substitute the four J constants. Bound \({\cal B}_\theta\) below by \(16/[(1+q)^2(3+q)]\) up to one, then by \([q^2+\theta q(q-1)]/s^9\) through two. Clear the positive denominators and subtract the denominator. At the collected degree the Bernstein coefficients on consecutive intervals cut by \(0,.1,.2,.4,.8,.95,1,1.1,2\) and powers about 2 on the final ray are at least .000296 (G158-replay). Integration with \(E(q-1)_+\le\sqrt{2H_0}\) gives \(E[1/(w+W)]<1.29088\).

Use \((1-b\tau)L:Z=E[(A^2-sxA):L+s(sx-\tau)y]\) from G146, then Cauchy with the three asserted weights. After division by t the coefficient is maximal at \(t=1\) since \(.009 b(.83^2/.006+.09^2/.00022)<.007\). It is at most
\[
 \frac{.615^2}{.498(1-3.75\cdot.005^2)^2}
 [1.29088+5.8\cdot.005^2(.83^2/.006+.09^2/.00022)]<.998 .
\]
This proves (158.1).

## 3. Primitive and clipping

Take G153 with \(e=.615\) replacing .607 (including the terminal slope), delay .005, identical right-hand h slopes with the first switch postponed to 1.005, and \(Q(1)=.1351,\ Q'=f'^2+(1+.00511s)h'^2\). Put
\[
 P=Q-.00042+(\pi(x)+.00042)\operatorname{clip}((s-.35)/.25,[0,1]).
\]
Assume \(|\pi|\le.00042,\ |\pi'|\le.012,\ \pi\) constant above .060. Then \(P_s\ge Q'\) pays the full derivative cost in V94 since \(h'=0\) above 4 and \(1+.00511s\ge1/(1-bs)\) through 4. As in G147 the mixed \(P_x\) derivative costs at most \(.0045 K/s\) times the displayed ramp, since \(3\sqrt{V/k_x}\le.372\) through x=.060. On \([0,1]\), after subtracting .00042 and .0045 times the ramp from Q, the result exceeds
\[
             s[.006+.62\cdot.00805+1.781\cdot.064 q].
\]
The collected Bernstein coefficients of the difference exceed .000027 on cuts \(0,.1,.16,.2,.35,.60,.85,1\). On the right the analogous inequality with \(1.781q\) replaced by .62 is immediate by the slopes. Accordingly V93 gives a credit \(E[(w+.00005)G+.006K]\). V94's pointwise clip costs at most \(.00005G+.00068\mathcal D\) since \(b^2 h^2/d_4(4)^3<.00005\), \(h<.319\) on \(s>4\), \(.005\cdot.319^2/.98+.032\cdot.005<.00068\), and \(b^2\|R_h\|_F^2\le.32 b\) as in G147. Thus the scalar margin sufficient to combine V94 with (158.1) is **\(WG+.00095\mathcal D\)**. This sign is separate.
