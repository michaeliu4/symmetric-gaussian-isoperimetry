# V150. Corrected R160 derivative and a common copositive proof

**Erratum and scope.** This replaces the mixed derivative formula and the polynomial signs in R160, the associated check in B095 §2, and the R160 invocation in V134 §1. The **claimed radial comparisons are unchanged**, but the old N calculation is not valid as written. The angular, pressure, and support hypotheses establishing the parameters in those three references are still required. This lemma does not by itself verify a new spatial comparison.

Use R159–160 notation. In particular \(a\) is the scalar angle, \(b\) pressure, \(\sigma^2+ba\sigma=1\), \(k=3.15a^2+2.60ab+2.55b^2\), \(B=\sqrt{1+\sigma^2}\), \(C_0=4+a^2b^2\), \(p=1+s^2,\ v=1/\sqrt p,\ e=\lambda/b\), \(w=1-Bv\), \(f=w(C_0-kw)\). At \(b=0\) take \(\lambda=e=0\). Write \(T=C_0-k-e,\ U=B(C_0-2k),\ Z=kB^2\), so \(f-e=T-Uv-Zv^2\).

## 1. The correction

For \(R=b/p+2as/p^2\) and
\[
 Ly=-a^2(s^2 y'/p)'+[p/s+ab(s^2-1)/p]y'+(1+bR)y
\]
the identity is
\[
 \frac{p^2}{s}(Lf-\lambda R)'=-2kB^2+a^2 A+b^2D+ab\,N/\sqrt{1-v^2},
\]
\[
 \begin{split}
 A&=-Uv(6-35v^2+35v^4)-12Zv^2(2-9v^2+8v^4),\\
 D&=-2T+3Uv+4Zv^2,\\
 N&=2Tv(4v^2-3)-U(2-19v^2+20v^4)-2Zv(3-19v^2+18v^4).
 \end{split}
\]
In particular there is **no \(v^2\) factor before the U term of N**. Indeed \(p^2\partial_s/s=-\partial_v/v\). Before taking this derivative the coefficient of ab in \(Lf-\lambda R\) is \(\sqrt{1-v^2}\,J\), where
\(J=Uv^2(1-4v^2)+2Zv^3(1-3v^2)+2Tv^3\), so \(N=J-(1-v^2)J'/v\). The pure coefficients before differentiation are \(-(s^2 f'/p)'\) and \(v^2(T-Uv-Zv^2)\), giving A and D directly.

## 2. Retain the joint quadratic form

Assume \(4\le C_0\le4.003,\ 1.395\le B\le1.415\), and any one of these rows:
\[
\begin{array}{c|cccc|l}
 &k\le K&B^2\ge m& |e|\le E&a/b\le R_0&\text{use}\\\hline
1&.060&1.993&.25&\infty&\text{R160 original}\\
2&.200&1.975&.25&\infty&\text{through }a=.153,\ b=.15\\
3&.262&1.970&.04&\infty&\text{B095 full }a\le.20,\ .10<b\le.15\\
4&.379&1.955&.06&1.47&\text{V134}\\
5&.445&1.948&.07&1.20&\text{available for }a\le.24,\ .20\le b\le.22 .
\end{array}
\]
The last column is an application guide, **not** an assertion that the e bound follows from a and b alone. At the first four uses, the cited earlier bounds on e, including the full B095 §1 bound, suffice. For row 4 use \(.22/.15<1.47\). The last row still requires a separate input on e.

Use the intervals ending successively at
\[
 0,.40,.55,.65,.70,.725,.75,.775,.80,.825,.85,.90,.94,.97,1 .
\]
At each endpoint j round \(\sqrt{1-j^2}\) down to \(10^{-6}\) and take the piecewise affine interpolant, which is a lower bound by concavity. On each interval let H denote this interpolant. For any polynomial Q write \([Q]_i\) for its **degree-seven** Bernstein coefficient on the interval. Put \(H_i=[H]_i\), \(N_i=[N]_i\), and for \(H_i>0\) define
\[
 A_i=[HA]_i/H_i,\qquad D_i=[HD]_i/H_i .
\]
In particular multiply A,D by the chord **before** taking coefficients. For the resulting quantities, with
\[
 X_i=2m(3.15)-A_i,\qquad W_i=2m(2.55)-D_i,
 \qquad Y_i=2m(2.60)-N_i/H_i
\]
one has \(X_i,W_i>0\) and \(X_i a^2+Y_i ab+W_i b^2>0\) if \(a+b>0\), for \(H_i>0\). At the sole index with \(H_i=0\), \(N_i\le0\).

Here are the full arithmetic details. All three A,D,N are affine in k at fixed \(B,C_0,e\). Thus it suffices to take \(k=0,K\) and at each of those endpoints the vertices of
\[
 [4-k-E,4.003-k+E]\times[1.395(4-2k),1.415(4.003-2k)]\times[mk,2k]
\]
for \((T,U,Z)\). Interpolate **the quadratic forms**, not their discriminants. For the degree-six coefficients the coefficient of \(v^j\) at index i on \([l,h]\) is
\[
 \sum_{r=0}^j\binom jr l^{j-r}(h-l)^r\binom ir/\binom6r .
\]
Elevate N to degree seven by mixing indices \(i,i-1\) with weights \((7-i)/7,i/7\), respectively. For \(HA,HD\) use the same weights multiplied respectively by \(H(l),H(h)\), giving their actual product coefficients. For \(Y_i\ge0\) nothing else is needed. For \(Y_i<0\), if \(R_0\) is finite and \(2X_iR_0+Y_i\le0\), take the right endpoint of the decreasing quadratic; otherwise check \(4X_iW_i-Y_i^2>0\). V150.py gives these rational lower bounds:
\[
 \begin{array}{c|rrrr}
 & X_i&W_i&4X_iW_i-Y_i^2\ {\rm when\ used}
 &X_i R_0^2+Y_i R_0+W_i\ {\rm when\ used}\\\hline
1&1.259&.580&14.247&-\\
2&.965&.277&5.348&-\\
3&.847&.578&6.119&-\\
4&.584&.285&7.064&.496\\
5&.440&.130&9.990&.482
 \end{array}
\]
The placeholder 1000 in V150.txt means the endpoint test was not used.

For clarity, putting \(P=2mk-a^2 A-b^2D\), we have proved **both** \(HP>0\) and \(HP-abN>0\) on \(0\le v<1\) for \(a+b>0\): the first follows just from \(X_i,W_i>0\), and the second uses also the quadratic test. The possible zero chord at \(v=1\) is harmless since \(N(1)=2T-3U-4Z<0\). In particular \(P>0\), whence \(\sqrt{1-v^2}P\ge HP>abN\). Thus \((Lf-\lambda R)'<0\), and applying the signed ODE argument of R159 yields exactly (160.1). At \(a=b=0\) this is the direct Gaussian equality.