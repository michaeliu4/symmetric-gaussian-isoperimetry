# G090. The remaining rank-eleven and rank-twelve prospective rank-four contacts

In this Geometry G86 packet use [G088](G088-CHI4-CONTACT-EXCLUSION-RANKS-FOURTEEN-AND-FIFTEEN.md), [G089](G089-CHI4-CONTACT-EXCLUSION-RANK-THIRTEEN-AND-RANK-TWELVE-UPPER.md), and [R097–100](R099-100-SHIFTED-COVARIANCE-PRICES.md). All eight exact rational pressure rows were independently rerun and the noncommuting moment identity cold-checked. [Replay](G090-rational-sign-replay.py) · [Output](G090-rational-sign-replay.out).

## G86. Tilt the shape tensor by the normal tensor: ranks 11 and 12

Under G81's contact hypotheses, including the corresponding pressure aperture for lower-knot winners, G82–86 now exclude **every rank \(n\ge11\)**. Rank 10 is excluded for \(b\le.47\); this section does not exclude all lower ranks or give the whole profile. The gain here is geometric: incorporate projected surface second moments into the spectral test instead of paying for an anisotropic mass moment by itself. The additional angular observable need not be radial.

Use G85's \(W,\omega,f,\phi\) notation; \(\mu\) in f may be **any** centering. Put \(S=E x\nu^\top,\ M=E\nu\nu^\top,\ \zeta=.4\) (distinguished from G83's radial multiplier), and
\[
 \widetilde f=(1-b\zeta)f-\zeta Lt/(nu).
\]
Writing \(\vartheta=x/r\), polar projection and the Gaussian coordinate identities give
\[
 n E_\sigma[\vartheta\vartheta^\top F_{n+2}]=mI-PS,\qquad
 n E_\sigma[\vartheta\vartheta^\top Lt/(nu)]=P E xx^\top=P(I-M+bS).
\]
Hence, with a circle denoting traceless part,
\[
 \|\Pi_2\widetilde f\|_2^2=\frac{n+2}{2n}P^2\|(S-\zeta M)^\circ\|_F^2\le\frac{n+2}{2n}P^2 A_*.
\]
The prices here are R97–99's, not R96's unshifted ones. No derivative of \(\widetilde f\) enters. Subtracting an arbitrary constant \(\delta_0\) in the projection mismatch is harmless. Thus in G85's D replace \(u(\phi-\alpha f)^2\) with
\[
 u B^2+2B d_0 t +d_0^2 t(u+J_3),\qquad
 B=\phi-\delta_0-\alpha(1-b\zeta) f,\quad d_0=\alpha\zeta L/n.
\]
Indeed this majorizes \(u(\phi-\delta_0-\alpha\widetilde f)^2=u(B+d_0t/u)^2\) since \(t/u\le u+J_3\); with the price just given we still have \(E[D/L]\le0\). The added pressure dependence is concave in b in D, so no new interpolation correction is needed. The mass endpoint test in G85 is unchanged.

The additional excluded closed strips are the following. Use R94's radii 15.1 and 15.9, respectively, R95's h through .50, S83 thereafter. In the last rank-11 row the price is weakened from R99's .017 to .037.

    n    b₀       b₁      h      A*
    11   .455     .47     2.24   .066
    11   .47      .49     2.08   .060
    11   .49      .50     2      .049
    11   .50      .52     1.83   .045
    11   .52      .555    1.81   .037
    11   .555     .577    1.81   .037
    12   .455     .47     2.24   .060
    12   .47      .49     2.08   .053

The ROWS literal of G090-rational-sign-replay.py lists \(n,b_0,b_1,h,\mu,A_*,\zeta,\lambda\), then \((a_0,a_1,c_0,\ldots,c_6,\delta_0,\alpha)\) as exact decimals and the same G84 48 integers in units \(10^{-14}\), all scaled moduli below 2, \(0\le\theta<2,\ z=0\). All G85 bounds through the Taylor perturbation still apply except \(10<\lambda<20\), and now \(|\delta_0|<.05\). In particular \(t<253,\ J_3<4000,\ |B|<340,\ |d_0|<.025\), so the first derivatives of the new D in L and T are below \(2\cdot10^8\) in modulus, contributing below \(10^{-8}\) within the existing reserve. Degree remains at most 89 in r after multiplication by \(r^3J\) and substitution of u, and at most four in the angular variable. The same degree 96 and 4 downward Bernstein check as G85 gives \(B_i(Jv)>.000018 B_i(J)\), normalized angular coefficients above \(10^{-5}\) at bisection depth at most six on every row (G090-rational-sign-replay.out). The strict signs yield the claimed exclusions.