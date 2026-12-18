# R092. Rank-independent short support bounds on the proposed rank-four arc

Rank R93, applicable to [G084](G084-CHI4-NEXT-ARC-CONTACT-APERTURE.md). The eight two-triangle signs, and the nondecreasing sign of a and a′ under the normalized coordinate convention, were independently checked by the coordinator with exact BigInt arithmetic. See [replay](R092-rational-short-pole-replay.js). These are uniform supporting-radius bounds only, not geometric contact exclusions.

## R93 (Rank). All-rank short supports at the χ₄ knot

For a compact smooth centrally symmetric convex stationary core with \(H=u-b,\ 0<b\le b_+,\ p=P/m\le.895753\), no stability or circumradius assumption, every support radius exceeds \(R\) under the following bounds. Here \(m\) is the Gaussian mass of the core. Columns \(b_+,R,10^8(A_1,\ldots,A_{10})\) in S75's convention.

    0.415 2.6 123335498 179734085 30081695 681177459 -1830172527 1515459763 3724476482 -10000000000 8910296213 -2874303397
    0.427 2.55 119421231 160427421 47803751 464068989 -1116190431 220319773 4781978659 -10000000000 8345955300 -2610382636
    0.437 2.5 114902331 145418787 46422196 348194928 -696668415 -587284540 5461701200 -10000000000 7974776067 -2436207425
    0.448 2.4 104303132 123012940 13008405 315053485 -410611853 -1403504471 6310632283 -10000000000 7390214229 -2142334855
    0.47 2.22 87252489 81438223 51371204 -130526271 1027488725 -3928976780 8320890055 -10000000000 6390999271 -1694447395
    0.48 2.14 80089719 68680102 43241987 -163269575 1166563787 -4226037818 8595881810 -10000000000 6215972300 -1606868395
    0.49 2.06 73273528 56225962 50046072 -258472017 1472228256 -4756915957 9019650590 -10000000000 6001873992 -1510193970
    0.502 1.96 65143005 43547500 53169341 -337753511 1741340765 -5231009231 9397839696 -10000000000 5811962639 -1424144906

Proof. Write \(s=x\cdot e,\ z=\nu\cdot e\) for an arbitrary axis and assume \(|s|\le R\) on the core. Set \(t=s/R,\ x_0=t^2,\ a=s(1+\sum A_i x_0^i)\). From the coordinate drift and Gaussian divergence theorem applied to the field along \(e\) with coefficient \(sM(s)=e^{s^2/2}\int_0^s e^{-y^2/2}\,dy\), one has
\[
 E[1+sa-a'+a'z^2-(ba+psM(s))z]=0.
\]
Take \(s\ge0\) by symmetry. Both \(a/s\) and \(a'\) are at least 1 coefficientwise in degree 14 on each of eight equal subintervals of the \(x_0\) interval. Thus the most adverse choice uses \(|z|,b_+,p=.895753\). As \(R^2/23<1/3\), use \(M_+(s)=\sum_{i=0}^9 s^{2i}/(2i+1)!!+1.5s^{20}/21!!\) as upper bound. On \(z\le t\) put \(z=t v\) and divide by \(t^2\), obtaining
\[
 R^2+v^2-Rv(b_++pM_+(Rt))
 +\sum_i A_i\{x_0^i[R^2-b_+Rv+(2i+1)v^2]-(2i+1)x_0^{i-1}\}.
\]
For \(t\le z\), normalize instead by \(z^2\), replacing \(x_0^iv^j\) by \(y^i w^{2i+2-j}\), \(y=z^2,w=t/z\). For both use eight equal intervals in the first variable and knots \(0,.60,.80,.93,1\) in the second. The degree \((14,9)\) and \((14,24)\) Bernstein coefficients respectively, over all rectangles and both triangles at once, exceed in row order

    .04705 .02308 .00693 .00733 .00365 .00263 .00273 .00504.

These are direct binomial inequalities as in S75/R90. Thus the integrand is positive except at the zero pair, contradicting its vanishing integral. Since the axis was arbitrary, the support bound follows. This is a uniform aperture lemma, not a classification.
