<!-- Author exact enclosure; independent replay pending; not an integrated exclusion above .50. -->

# R177. A single two-sided ODE enclosure at the four outer integer-angle nodes

Use the paired pressure-knot hypotheses of R176 (\(0<b\le.065,\ |\gamma/b-1|\le.004\) and T139, T131 secant). Put \(F_j(s)=4(1-Y_x(s))\) at \(x=1/\sqrt j\), \(j=1,2,3,4\). The piecewise rational functions below satisfy
\[
 \boxed{\quad P_j(s)\le F_j(s)\le P_j(s)+.010,\qquad 0\le s<\infty.\quad}
\]
Hence T137 supplies a lower bound on the true signed cost for every \(x=\operatorname{tr}\alpha^3\in[.50,1]\) by linearly interpolating the P's. No corresponding upper bound on the actual cost of a nonconstant spectrum is asserted. This result does not pay the mixed spatial costs.

## 1. A boundary anchor independent of j

Write \(c=1/\sqrt\pi\), and denote T131's total and exterior multipliers by \(\mathsf Y,\mathsf D\) at curvature \(\xi\) and tangent dimension \(d=(1-b\xi)/\xi^2\). We have
\[
                     c\le C\le c(1+.253b^2).
\]
Indeed the secant expression \((C-\gamma/2)\mathsf Y+\gamma\mathsf D\) is at most one at zero by concavity through the two active pressure nodes. At zero \(\mathsf Y=\sqrt\pi e^{b^2/4}\), \(\mathsf D/\mathsf Y=1-\Phi(b/\sqrt2)\), so \(C\le c e^{-b^2/4}+\gamma(\Phi(b/\sqrt2)-1/2)\), giving the upper bound.

At the active smaller curvature T139 gives \(1/\sqrt d<b\), so \(\xi<b\). Thus \(\sqrt\pi\le \mathsf Y\le\sqrt\pi \exp(b^2/[4(1-b^2)])\) by T131 on the log normalization. Tangency at zero and T131 §B yield
\[
 \mathsf D(\xi)\le\mathsf D(0)+b\mathsf D'(0)
 \le \sqrt\pi/2-b/2+\sqrt\pi b^2/8+b(1/6+\sqrt\pi b/8)
 \le\sqrt\pi/2-.304b.
\]
For the second inequality use \(e^{-bt}\le1-bt+b^2t^2/2\) in the exterior integral at zero, and discard \(e^{-bt}\) on differentiating it in curvature there. Consequently \(m-1/2\ge.17b\), so \(C=1/\mathsf Y+\gamma(m-1/2)\ge c\).

At radius parameter \(s=0\),
\[
 Y_x(0)=\sqrt{2\pi}e^{b^2/2} C-\gamma\int_0^\infty e^{-t^2/2}\sinh(bt)\,dt .
\]
The integral lies between \(b\) and \(b e^{b^2/2}\) by the linear lower bound and shifting the two half-lines. Substitution yields \(-1.659<F_j(0)<-1.649\) (use \(1+b^2/2\le e^{b^2/2}\le1+.501b^2\)). Also \(F_j(\infty)=4\).

## 2. The barriers

Each block gives j, side and divisor, followed by two integer rows A and B. Use coefficients \((A+\beta B)/\mathrm{divisor}\) in the ordinary Bernstein basis \(\binom ni z^i(1-z)^{n-i}\), in increasing i, \(n=\text{row length}-1,\ \beta=b/.065\). Side L uses \(z=s\le1\), side R uses \(z=(s-1)/(s+1)\) for \(s\ge1\).

```
1 L 1000000
-1659000 -1659000 -1640530 -1603671 -1544766 -1494478 -1259721 -1568889 -524244 -1465043 -320920 -828444 -351714 -337327 -174046 -56302 61083 171637 276385
0 0 22 526 -761 9999 -9557 20262 27252 -1336 40172 10476 26768 20093 20968 19566 18298 16855 15311
1 R 8000000
2211080 5982008 9809368 13607368 17502608 21479136 25434032 28906144 31984000
122488 66904 -16112 -103200 -171512 -211104 -203664 -89904 0
2 L 1000000
-1659000 -1659000 -1616156 -1531043 -1397633 -1247101 -989021 -790353 -578325 -375520 -188032 -11743 152602
0 0 52 767 3206 4292 17972 12349 17648 16524 16124 15082 13745
2 R 8000000
1220816 5165096 9346848 13538568 17703920 21874360 25570472 29090696 31942000
109960 77872 14728 -62272 -117144 -150712 -88888 -70200 0
3 L 1000000
-1659000 -1659000 -1596209 -1469942 -1289270 -1038717 -779956 -543093 -310279 -95407 104120
0 0 77 1316 3293 11799 12291 14036 13922 13204 12035
3 R 7000000
728840 4719380 9096535 13475532 17708341 21791763 24976364 27986000
84245 60865 3178 -72345 -107352 -94668 -50946 0
4 L 1000000
-1659000 -1659000 -1580469 -1423184 -1198594 -905665 -644911 -384251 -143779 78652
0 0 124 1200 5907 10821 11931 12405 11886 10844
4 R 7000000
550564 4554322 9008286 13503105 17771019 21814912 25029977 27986000
75908 57152 6545 -64260 -98056 -79366 -46340 0
```

All barriers have value \(-1.659\) and derivative zero at \(s=0\), and at infinity lie between 3.990 and 4. Their values at the interface agree, and the final left Bernstein difference multiplied by its degree equals the initial right difference times half its degree after division, so the s derivatives agree.

## 3. Uniform sign and verification

With \(p=1+s^2,\ R=b/p+2xs/p^2\) the R159 equation is
\[
 \mathcal L F_j=4(1+(b-\gamma)R),\qquad
 \mathcal L f=-j^{-1}(s^2 f'/p)'+[p/s+xb(s^2-1)/p]f'+(1+bR)f .
\]
The two expressions
\[
        D=4(1-.004bR)-\mathcal L P_j,\qquad
        .010-.032 bR-D
\]
are positive. This gives the desired enclosure by the maximum principle on the two-sided domain: a negative minimum of either difference violates its strictly positive differential inequality. At a join use either one-sided second derivative, since the first derivative is continuous. Endpoint bounds exclude escape.

Here are details to check the signs. On L multiply both expressions by \(p^2\); the apparent \(1/s\) divides out. On R use \(v=1+z,\ y=1-z,\ s=v/y\) and multiply by \(v(v^2+y^2)^2\), with \((P_j)_s=y^2(P_j)_z/2,\ (P_j)_{ss}=y^4(P_j)_{zz}/4-y^3(P_j)_z/2\). Expand in Bernstein degrees \((6,1,n+8)\) on \(\beta\in[0,1]\), x in the interval of width \(10^{-10}\) starting at \(1,.7071067811,.5773502691,.5\) respectively, and equally spaced subintervals of the z unit interval as indicated; \(j^{-1}\) is kept exact. The following are strict lower bounds on all coefficients for the two expressions:
\[
\begin{array}{c|rrr|rrr}
 &\#L& D& \text{second}&\#R&D&\text{second}\\\hline
 1&16&.001186&.001354&2&.00825&.00483\\
 2&4&.000454&.001037&2&.02073&.00801\\
 3&4&.000575&.001145&2&.00797&.01926\\
 4&2&.000749&.002921&2&.00801&.02962
\end{array}
\]
These are fixed polynomial identities, verifiable using multiplication and the monomial binomial rule of R176 §2. An optional rational replay and a machine-readable transcription of the four coefficient pairs accompany this note. They neither sample the Gaussian integral nor enumerate curvature spectra.
