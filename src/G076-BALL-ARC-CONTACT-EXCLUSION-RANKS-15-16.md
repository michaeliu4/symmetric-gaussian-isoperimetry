# G076 (Geometry G75). Exclusion of effective ranks 15 and 16 by signed radial support transport

In [G074's ball-contact scope](G074-RANK-THREE-BALL-ARC-CONTACT-APERTURE.md) there is no core of rank 15 or 16. No free-line estimate or classification of projective minimizers is needed for this exclusion. Use [S081 (Stability S74)](S081-BALL-ARC-SHORT-SUPPORT.md)'s unconditional short-support estimate \(u\ge h=1.9\): indeed \(P/m\le.85588,\ b\le.5<.53\). Here and below all perimeter normalizations are probabilistic.

Put \(d=n-1,\ U=Eu,\ t=r^2=|x|^2,\ X=x-u\nu,\ A=d\nu,\ q=|A|^2\), with \(E\) normalized Gaussian boundary average. The relevant ranges from G74 and the consequent moment bounds are
\[
\begin{array}{c|cc|ccc|c}
 n& b_0&b_1& y_0& U_0&L_0&3-Eq<\\\hline
15&.486&.500&.06168&3.87&16.2&2.1324\\
16&.483&.486&.06184&4.10&16.6&2.1179 .
\end{array}
\]
Indeed \(b_0\le b\le b_1\), and R71's quartic \((2+y-ndy^2)^2-(3-2dy)^2(y^2+4y(1-y)/b_0^2)\) at \(y_0-z\) has ascending coefficients exceeding \((.00012,16.8,411,975,56593)\) for both rows. Thus \(y=\lambda_{\min}(E\nu\nu^\top)>y_0\); R71 then gives the last column, \(U\ge(n+2)b/(3-Eq)\ge U_0 b/b_0\), and \(\max r\le\sqrt{(n+1)/y}<L_0\).

**The signed test.** Radial projection gives \(E[u/\mathcal L]=1/P\), \(\mathcal L=r\rho_n(r)\). The lower knot estimate gives \(P\le j_3(a)<C=.528617\) (here use \(a>.6176348\) as in S74). The field \(X\) has Gaussian surface divergence \(d-t+bu\), so that
\[
 E[(4-u)(t-d-bu)]=-E A(X,X)\le0.                       \tag{75.1}
\]
The sign in this correction is useful: an exterior excursion with abnormally small support must be paid by a compensating excursion. Subtracting the surface divergence of \(YX/\mathcal L\), where \(Y=Y(r)\), from \(1-Cu/\mathcal L\) and adding the trace and (75.1) corrections gives, for \(w,v\ge0\),
\[
 0\ge E[\mathcal Q/\mathcal L],\qquad
 \mathcal Q=[(1-n/t)Y+Y'/r]u^2-(C+bY)u+Y-rY'+\mathcal L W,
\quad W=1+w(U_0b/b_0-u)+v(4-u)(t-d-bu).
\]
A single correction over the entire pressure range of each rank gives the contradiction \(\mathcal Q>0\).

**Scalar details.** Set \(D=(r+4)/4,\ Y=\sum_{i=0}^9 c_i((r-4.5)/D)^i\). The following are \(10^8(c_0,\ldots,c_9,w,v)\), in rank order.

    29310794 44113360 -52296681 -24630368 48097566 2866929 -19693617 2881636 2872975 -773063 5721183 1177763
    27118708 51377232 -50828284 -35958578 51215263 8457162 -22628304 2336815 3478809 -874892 6697963 1070596

For \(r\ge7.5\) use \(\mathcal L W\ge-.0006\), since \(1+w(U_0b/b_0-u)>0\), \(t-d-bu>0\), \(v<.012\), and \(r^3\mathcal L\) decreases there with value below .041 at 7.5. For \(r\le7.5\), choose the nearest integer \(y=2,\dots,7\) and use the Taylor polynomial \(P_y=\sum_{i=0}^{14}a_i(r-y)^i\) with
\[
 (i+1)y a_{i+1}=(n-y^2-i)a_i-2y a_{i-1}-a_{i-2},
\]
negative indices zero, and the two rows of \(10^{15}a_0\) below at \(y=2,\dots,7\).

    26183830846252 941165215539959 2126748965391939 671492639817457 42280517764158 641841817661
    13748346233561 741266546645093 2233384511209551 881451740169968 66600704904767 1179541777470

Then \(|\mathcal L-P_y|<10^{-6}\): the displayed seeds are within \(10^{-13}\) of the exact values by direct substitution of \(\mathcal L=\alpha_n r^n e^{-r^2/2}\), \(\alpha_{15}=\sqrt{2/\pi}/135135,\ \alpha_{16}=1/645120\), e.g. using the exponential on \(y^2/64\) through degree 25 then its reciprocal to power 32. The exact expansion on \(|z-y|\le2\) has modulus below \(2.3e^4<130\), since \(|\mathcal L(z)|=\mathcal L(|z|)e^{(\mathrm{Im}\,z)^2}\). The Cauchy remainder is at most \(130(1/4)^{15}/(1-1/4)\), and rounding scales the whole polynomial by relative error below \(2\cdot10^{-10}\). It is enough to check both signs of \(\ell=P_y\pm10^{-6}\) and both endpoint pressures, by separate affinity. In the tail put \(\ell=0,\ e=.0006\); elsewhere \(e=0\).

For ease of checking the arithmetic put \(J=D^{10},\ M=D^9Y,\ Y_0=DM,\ Y_1=DM'-9M/4\), and set
\[
 A_0=(t-n)Y_0+rY_1+vb tJ\ell,\quad
 Z=CJ+bY_0+J\ell[w+v(t-d+4b)],\quad
 C_0=Y_0-rY_1+J\{\ell[1+wU_0 b/b_0+4v(t-d)]-e\}.
\]
Thus \(tJ\mathcal Q\) with the indicated replacement is \(A_0u^2-tZu+tC_0\). Use either test

* I: \(h^2 A_0-htZ+tC_0,\ A_0-rZ+C_0,\ 2h A_0-r(r+h)Z+2rC_0>0\) (the three angular Bernstein coefficients on \([h,r]\), with positive normalizations);
* II: \(A_0,\ 4A_0C_0-tZ^2>0\).

The following are simultaneous strict lower bounds for the coefficients in degree 64 on the indicated intervals, over both ranks and all indicated endpoints. For each polynomial \(p\), write \(p(l+(q-l)z)=\sum p_j z^j\) on the row \([l,q]\); the coefficients are \(\sum_{j\le i}p_j\binom{i}{j}/\binom{64}{j}\), \(0\le i\le64\). The entries are deliberately rounded down.

    [1.9,2.5]    I     .97       .27       1
    [2.5,3.05]   I     2.4       50        63
    [3.05,3.5]   II    382       253
    [3.5,4.5]    II    738       18960
    [4.5,5.5]    II    4551      2178650
    [5.5,6.5]    II    32242     4529860
    [6.5,7.5]    I     49483     83344     77831
    [7.5,10]     I     14008     327510    339200
    [10,13]      II    6501722   97047000000
    [13,L₀]      II    60778372  1116787000000

This proves the exclusion. The same argument with these constants does not cover rank 14.

Independent replay reproduced both covariance quartics and the four pressure-endpoint radial sign packages with both Taylor choices and the tail bound. The tighter lower-knot bracket .6176348 < τ₃₄ < .6176349 and P<.528617 were checked directly by outward scalar bounds. This is an exclusion of ranks 15 and 16 at the indicated ball contacts, not a whole-arc proof.
