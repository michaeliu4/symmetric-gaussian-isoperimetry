# R43. Pressure induction through rank ten at half mass

**Scope.** Assume the pressure width and contact statements in Reflections R35–40, R42, R44 and R47. No projective isoperimetric classification is used. The following scalar induction gives
\[
 I_{10}(1/2)>.56424>1/\sqrt\pi .
\]
Here \(I_n\) is the symmetric Gaussian profile with probability perimeter. Thus no set depending on at most ten Gaussian coordinates attains the infimum over all dimensions at half mass: growing-rank balls give the opposite upper limit \(1/\sqrt\pi\). This does not settle an arbitrary fixed rank. The induction uses eight analytic joins rather than a search over geometric objects.

## 1. Pressure comparisons needed

Use \(W_n(\mu)\) for Reflections' even pressure width, and write
\[
 R_j(s)=\tfrac12(s+\sqrt{s^2+4(j-1)}),\quad
 m_j(\mu)=1-F_j(R_j(\mu)),\quad
 B_j(\mu)=\rho_j(R_j(\mu))+\mu(1/2-m_j(\mu))
\]
for \(\mu>0\) and any real \(j\ge1\), with \(\rho_j,F_j\) the \(\chi_j\) density and CDF. Thus \(m_j\) is an **exterior** mass, and \(R_j\) here denotes a pressure radius. Set
\[
 \alpha^{\mathrm{rad}}_j(\mu)=1/(2-\mu/R_j(\mu)).
\]
We use \(W_n(0)=\rho_n(\sqrt{n-1})\), \(W_n>\mu/2\), \(W_n=B_1\) for all sufficiently large pressures, and the pressure identity \(W_n(\mu)=I_n(1/2)\) at the nonnegative pressure selected by a half minimizer. These are the same inputs as in Reflections R44. At every C² lower test \(\psi\) with \(\psi''>0\), a realization has \(P=W_n-\mu\psi'\), \(m=1/2-\psi'\), where \(P\) is perimeter and \(m\) is volume. The following alternatives will be used:

* By Reflections R47 either \(\psi''/P\le h_n(\mu)=(1-\mu/\sqrt{\mu^2+4(n-1)})/2\), or the realization is the exterior of a smooth compact convex factor of rank \(j\le n\) times a split space.
* In the latter case \(j=1,2\) force \(W_n=B_j\), by stationarity and the planar classification of stable ovals as used in Reflections R42. For \(j\ge3\), \(\mu\le2/\sqrt{j+1}\) and \(\psi''/P\le(j+1)/(2j)\) by Reflections R39–40. The second inequality is automatic for \(\psi''/P\le1/2\).
* At a contact with \(\psi''/P=\alpha^{\mathrm{rad}}_p(\mu)>1/2\), the support estimate and the convex exterior Jensen integral of Reflections R44 imply
\[
                   m/P\ge m_p(\mu)/\rho_p(R_p(\mu)) .                 \tag{43.1}
\]
This comparison works for real \(p>1\).

The key additional observation is that at a **split convex realization** with \(3\le j<n\),
\[
                         W_j(\mu)\le W_n(\mu).                        \tag{43.2}
\]
Indeed the rank-\(j\) exterior has exactly the same Gaussian mass and perimeter as its product, and satisfies the same stationary pressure equation. Its signed parallel sweep in rank \(j\) has corrected cost at most its initial value, by the ordinary normal Jacobian estimate of Reflections R36. Apply the same rank-\(j\) recovery there, without a graph modification, to get the inequality for the phase-field width. This uses no reverse comparison by lifting diffuse paths and no assumption that the limiting widths are monotone in dimension.

## 2. Construction and order of the barriers

For \(3\le n\le10\), in order, take
\[
 p_n=2,\ 2.25,\ 2.45,\ 2.60,\ 2.75,\ 2.85,\ 2.95,\ 3.05.
\]
Define
\[
 a_n=2\sqrt{(p_n-1)/(n^2-1)},\quad b_n=2/\sqrt{n+1},\quad
 \alpha_n=(n+1)/(2n),\qquad H(s)=\rho_{10}(R_{10}(-s)).
\]
These are scalar pressure joins, not mass slopes. Here \(0<a_n<b_n\), \(a_n\) decreases, and \(\alpha^{\mathrm{rad}}_{p_n}(a_n)=\alpha_n\). Put
\[
 C_n=\frac{\rho_n(\sqrt{n-1})}{\rho_{p_n}(\sqrt{p_n-1})},\quad
 M_n=C_n\rho_{p_n}(R_{p_n}(a_n)) e^{\alpha_n a_n^2/2},\quad
 J_n=\frac{M_ne^{-\alpha_n b_n^2/2}}{H(b_n)} .
\]
With the bookkeeping convention \(G_2(\mu)=\rho_1(\mu)\), define
\[
 G_n(\mu)=
 \begin{cases}
 C_n\rho_{p_n}(R_{p_n}(\mu)),&0\le\mu\le a_n,\\
 M_n e^{-\alpha_n\mu^2/2},&a_n\le\mu\le b_n,\\
 J_nH(\mu),& b_n\le\mu\le\sigma_n,\\
 G_{n-1}(\mu),&\mu\ge\sigma_n .
 \end{cases}                                                       \tag{43.3}
\]
The joining equation is \(J_nH(\sigma_n)=G_{n-1}(\sigma_n)\). For \(n=3\) it matches the slab at \(\sigma_3>1\); for \(4\le n\le10\) we have
\[
              a_{n-1}< b_n<\sigma_n<b_{n-1}.
\]
Thus the preceding function in this equation is precisely \(M_{n-1}e^{-\alpha_{n-1}s^2/2}\), not a later tail. The enclosures in §5 establish the crossings in those intervals. Uniqueness there follows since \(-(\log H)'/\mu=h_{10}<1/2\).

In fact \(G_n\le G_{n-1}\) everywhere. On \([0,\sigma_n]\), the ratio \(G_n/G_{n-1}\) is nondecreasing to one. Indeed its logarithmic derivative divided by \(\mu\) is the preceding exponent \(-(\log G_{n-1})'/\mu\) minus the current one. Up to \(a_n\) compare the two radial exponents using \(p_n>p_{n-1}\); from \(a_n\) to \(a_{n-1}\) use that the preceding radial exponent increases and is at least \(\alpha_n\) already at \(a_n\). From there to \(b_n\) compare \(\alpha_{n-1}>\alpha_n\), and finally \(h_{10}<\alpha_{n-1}\) until \(\sigma_n\). For \(n=3\) compare all three exponents against 1.

Write
\[
 L_n(\mu)=\mu/2+\mu\int_\mu^\infty G_n(s)\,ds/s^2,\quad
 L_n(0)=G_n(0),\quad m_{0,n}=1/2-L_n'.
\]
We have \(L_n-\mu L_n'=G_n\), \(m_{0,n}'=G_n'/\mu\), and \(L_n\) is strictly convex and C¹ on \((0,\infty)\), C² at \(a_n\). In particular the exact order \(L_n\le L_{n-1}\) holds for all pressures, with equality on \([\sigma_n,\infty)\). Here \(L_2=B_1\) is just a convention; it is **not** a proposed lower bound for \(W_2\).

## 3. Base comparison with the disk and slab

We show \(L_3\le\min(B_1,B_2)\). The slab comparison follows from \(G_3\le G_2\). For \(\mu\ge1.1\) use \(B_1\le B_2\), with \(B_2(1.1)-B_1(1.1)>.003\), as in Reflections R42. For \(0\le\mu\le1\), we have \(G_3\le\rho_2(R_2)\): the ratio starts at \(C_3<1\), stays constant until \(a_3\), then increases, and at 1 has numerator below .427 and denominator above .437. For \(1\le\mu\le1.1\) the same ratio increases, ending below \( .409/.404\). Thus \(G_3-\rho_2(R_2)<.006\) there, using \(\rho_2(R_2)\le .438\). Integrating
\[
 ((B_2-L_3)/\mu)'=(G_3-\rho_2(R_2))/\mu^2
\]
backwards from \(1.1\) proves the disk comparison everywhere. The same obstacle bounds hold for every \(L_n\) by monotonicity.

## 4. Induction

Suppose \(3\le n\le10\) and \(W_j\ge L_j\) has been proved for \(3\le j<n\). On the open set
\[
 \mathcal O_n=\{W_n<\min(B_1,B_2,L_{n-1})\}
\]
(where \(L_2=B_1\) for the base), every convex split lower-contact alternative is impossible by §1: for \(j\ge3\) use \(W_n\ge W_j\ge L_j\ge L_{n-1}\). Hence every C² lower test there satisfies
\[
 \psi''\le \alpha(\mu)(W_n-\mu\psi'),\qquad
 \alpha(\mu)=\begin{cases}\alpha_n,&\mu\le b_n,\\ h_{10}(\mu),&\mu>b_n.\end{cases}
\]
Indeed only the full-rank convex alternative can remain and it requires \(\mu\le b_n\); for the other alternative \(h_n\le h_{10}\). When \(\psi''\le0\) the inequality is automatic since \(W_n>\mu/2\) and every lower-test slope has absolute value at most \(1/2\) by the width Lipschitz bound.

Use Reflections R40's coordinate \(x(\mu)=\int_\mu^\infty \exp(-\int_0^s t\alpha(t)\,dt)\,ds/s^2\). Then \(W_n/\mu-1/2\) is concave in \(x\) on each component of \(\mathcal O_n\), with the step at \(b_n\) handled by continuous upper approximations as in R40. Meanwhile \(L_n/\mu-1/2\) is convex in \(x\) on \([a_n,\infty)\) in the pressure variable, since \(-(\log G_n)'/\mu\ge\alpha\) there, including all inherited arcs. This also follows directly by differentiating in \(x\), with continuous first derivatives at joins.

If \(c=\min_{\mu\ge0}(W_n-\mu/2)/(L_n-\mu/2)<1\), then \(0<c<1\), since the ratio is one at 0 and eventually one by the slab interval. Any minimizing point is in \(\mathcal O_n\). It cannot be above \(a_n\), since the nonnegative concave difference in the preceding coordinate would vanish all the way to the component's larger-pressure endpoint, where \(W_n\ge L_n\). Thus \(0<\mu\le a_n\). At the C² lower contact \(\psi=\mu/2+c(L_n-\mu/2)\) we have \(P=cG_n,\ m=c m_{0,n}\) and \(\psi''/P=\alpha^{\mathrm{rad}}_{p_n}\). But
\[
              m_{0,n}=C_nm_{p_n}+D_n,\qquad D_n<0
\]
throughout this first arc by §5. This contradicts (43.1), and proves \(W_n\ge L_n\). The same proof when \(n=3\) has no previous width input, only the two explicit obstacles of §3 and the no-split argument for ranks 1 and 2.

Finally \(m_{0,10}(0)>.5\), \(m_{0,10}(.187)<.5\). The minimum of \(L_{10}\) is therefore in \((0,.187)\) and has value \(G_{10}(\mu)>G_{10}(.187)>.56424\). This proves the claim.


## 5. Elementary scalar enclosures

Put
\[
 Z(s)=F_{10}(R_{10}(-s)),\qquad
 A_n(x,y)=M_n\sqrt{\pi\alpha_n/2}\,[F_1(\sqrt{\alpha_n} y)-F_1(\sqrt{\alpha_n} x)] .
\]
Writing \(T_n=m_{0,n}(b_n)\), direct integration of \(-G_n'/\mu\) gives
\[
\begin{aligned}
 T_3&=1-F_1(\sigma_3)+J_3[Z(b_3)-Z(\sigma_3)],\\
 T_n&=T_{n-1}+A_{n-1}(\sigma_n,b_{n-1})+J_n[Z(b_n)-Z(\sigma_n)]\quad(n>3),\\
 D_n&=T_n+A_n(a_n,b_n)-C_n[1-F_{p_n}(R_{p_n}(a_n))].
\end{aligned}
\]
These enclosures have radius \(10^{-7}\) in the \(\sigma^*\) column and \(4\cdot10^{-6}\) in the \(T^*,D^*\) columns. The two sign columns are enclosures of radius \(0.2\) for \(10^9[J_nH(s)-G_{n-1}(s)]\) at \(s=\sigma^*\mp10^{-7}\) respectively.

| n | \(\sigma^*\) | left | right | \(T^*\) | \(D^*\) |
|---:|---:|---:|---:|---:|---:|
|3|1.1958946|−40.6|15.2|.2645509|−.0005130|
|4|.9054643|−10.4|9.4|.2943831|−.0004127|
|5|.8231852|−10.4|4.6|.3163868|−.0002960|
|6|.7617675|−3.6|8.5|.3333784|−.0003646|
|7|.7123582|−5.2|4.8|.3470172|−.0001807|
|8|.6722495|−3.8|4.8|.3582312|−.0003158|
|9|.6379073|−4.5|3.0|.3676795|−.0003104|
|10|.6084407|−3.9|2.8|.3757755|−.0002087|

For the endpoint and disk comparisons, the following values are within \(5\cdot10^{-6}\):
\[
\begin{array}{ll}
 m_{0,10}(0)=.5545436\ldots,\qquad m_{0,10}(.187)=.4997336\ldots,
 &G_{10}(.187)=.5642520\ldots,\\
 G_3(1)=.4262466\ldots,\qquad \rho_2(R_2(1))=.4370074\ldots,
 &G_3(1.1)=.4081253\ldots,\qquad \rho_2(R_2(1.1))=.4046557\ldots,\\
 B_1(1.1)=.6872390\ldots,&B_2(1.1)=.6914683\ldots.
\end{array}
\]
Here decimals indicate rounded centers of intervals, not claimed initial digit strings.

For reproducibility only short scalar estimates are required. The following rules suffice to check the displayed intervals by substitution.

* Use \(3.14159265358979<\pi<3.14159265358980\) (for example by Machin's formula and alternating arctangent through degree 25). Bound positive square roots by squaring endpoints to 17 decimal places. For logarithms first extract powers of two into the interval \([1,2]\) and use \(2\sum_{i=0}^{23} w^{2i+1}/(2i+1)\), \(w=(x-1)/(x+1)\), with error at most \(2|w|^{49}/(49(1-w^2))\). For the exponential on \([-6,6]\) truncate at degree 66, with error bounded by \(404\cdot6^{67}/67!\); subdivide any larger argument by halving.
* For \(\log\Gamma(x)\) shift to \(y=x+16\) by the gamma recurrence and use
\[
 (y-\tfrac12)\log y-y+\tfrac12\log(2\pi)
 +1/(12y)-1/(360y^3)+1/(1260y^5)-1/(1680y^7)+1/(1188y^9)
\]
with ordinary alternating Stirling error bounded by \(691/(360360 y^{11})\).
* For \(F_j(r)\) set \(z=r^2/2\le5\) and use
\[
 \frac{e^{-z}z^{j/2}}{\Gamma(1+j/2)}
 \sum_{i=0}^{40}\frac{z^i}{(1+j/2)\cdots(i+j/2)}
\]
with empty product one; the omitted sum is at most the last term times \((5/41)/(1-5/41)\). Evaluate the recurrence for \(T_n\) using the stated \(\sigma^*\), not recursively rounded \(T^*\). Each \(\sigma_n\) affects two terms of slopes below one in absolute value since the needed \(M_n,J_n\) are below one and the relevant densities are below one. The accumulated error from the joins is less than \(16\cdot10^{-7}\), already covered above.
  
No geometric enumeration enters. The limited range matters: the \(G_n\) joins require the prescribed overlap and a favorable sign of \(D_n\); neither is asserted for arbitrary dimensions.
