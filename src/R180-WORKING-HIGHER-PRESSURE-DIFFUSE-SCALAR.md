<!-- Candidate scope b≤.10 and x≤.10 under T133; standalone cold audit and global higher-pressure integration pending. -->

# R180. A diffuse all-radius junction at pressure up to .10

At a T133 knot of ranks k and \(k+1\) with \(0<b\le.10\), write \(I_*=[1/\sqrt k,1/\sqrt{k-1}]\). By R179, \(k\ge101\), so \(I_*\subset(0,.10]\). Retain R159–166 notation:
\[
 \sigma_z^2+bz\sigma_z=1,\quad \xi(z)=z\sigma_z,\quad
 Z_z=Y_z(\sigma_z),\qquad d_z=-4Y_z'(\sigma_z)/(2\sigma_z+bz).
\]
Here the prime on \(Y_z\) is its radial derivative. For each real z in \((0,.10]\), R160 holds **unchanged**, with \(k_z=3.15z^2+2.6zb+2.55b^2\), \(H_z=d_z/g_z(s)\) and \(\delta_z=s^2+bzs-1\):
\[
       4(1-Y_z(s))\ge 4(1-Z_z)+\delta_z H_z .                       \tag{180.1}
\]
For \(0<x=\sum\alpha_i^3\le.10\), with nonnegative normalized curvatures \(\sum\alpha_i^2=1\), let the overline denote the usual linear interpolation in z between x's own adjacent nodes \(\ell,a\), where \(a=j^{-1/2},\ \ell=(j+1)^{-1/2},\ j=\lfloor x^{-2}\rfloor\). Set \(V=\sum\alpha_i^4-x^2,\ G=s^4V\). With T145 and R166's same \(\widetilde H=\overline H+.001b^2s\theta(s)\), where \(\theta\) is one up to .4, zero from .6 and affine between,
\[
 \boxed{\,4(1-Y_\alpha)\ge4\overline{(1-Z)}
              +\delta_x\widetilde H+.705\,{\cal B}_{1.14}(s)G,\qquad
         4\overline{(1-Z)}\ge.29\,\operatorname{dist}(x,I_*)^2.\,}    \tag{180.2}
\]
Here \({\cal B}_{1.14}\) uses the full T145 scaling, including above 2. At real z outside \(I_*\), the same .29 height reserve holds through .106, and .26 through .30. The estimate is a pressure-kernel input, **not an integrated exclusion**.

## 1. Height and slope

Throughout \(0\le z\le.10\), write Y for the T131 total pressure integral and D for its exterior integral. By R179,
\[
 c\le C\le.566,\quad |1-\gamma/b|\le.000852,\quad C-\gamma/2\ge.514,\qquad c=1/\sqrt\pi.
\]
In T131 notation \(Z_z=(C-\gamma/2)Y(\xi)+\gamma D(\xi)\). As in T139, the T131 formula for \(\partial_{\xi\xi}J\), the L bounds and \(D''<0\) give the height reserves above by subtracting affine secants in \(\xi\). In detail on \(0\le z\le h=.106,.30\),
\[
 -Y''/\sqrt\pi\ \ge\ e^{-h^2/12}
 \left[\frac{1-5.6 h^4}6-\frac{.0001}{2(1-.10h)}
                   -\frac{h^2}{36(1-.10h)^4}\right]
 > .166,\ .155,
\]
respectively. Multiply by \(2\cdot.514\sqrt\pi(1-.1h)^2\), using \(\xi'\ge1-bz\). At integer nodes there is no point strictly inside \(I_*\), so interpolation preserves the convex quadratic distance.

The following estimates will also be useful, with ordinary z derivatives:
\[
 .99913\le Z_z\le1.0001,\qquad
 -.172z+.109 b\le Z_z'\le-.147z+.17b.                            \tag{180.3}
\]
Indeed \(\xi'\in[.99,1]\), \(.995z\le\xi\le z,\ 1.77<Y<1.78\), and
\[
 -\frac{\xi}{6(.99)^2}\le\partial_\xi\log Y
 \le-.166\xi+\frac{b^3}{12\cdot.99}
\]
by T131. For D the upper derivative bound is \(D'(0)\le1/6\), since differentiating \(D'(0)=\int_0^\infty e^{-t^2-bt}t^2(b/2+t/3)\,dt\) in b gives \(-b\int e^{-t^2-bt}t^3\,dt/3\) by parts. The lower bound is
\[
 D'(\xi)\ge\int_0^\infty(t^3/3)e^{-t^2-(b+2\xi)t}dt
 \ge e^{-.30\cdot3\sqrt\pi/4}/6
\]
by Jensen. These give the derivative estimates. The minimum of Z is at an endpoint by concavity in \(\xi\); \(Z_{.10}\ge e^{-.01/12}\) by the J bound and increasing L and D relative to the upper active endpoint. At zero
\[
 Z_0\ge (1+b^2/6-.020b^4-1.000852b^2/2)e^{b^2/4}>.99913
\]
by R179. The upper bound follows from the derivative and the spacing of the two equality nodes, at most .0005. As always, every integer-node height is at most one.

For both real and integer z in this interval one has
\[
 Z_z(1+.120z^2)-.00175 b\cdot.52(z+b)
 \ \le\ d_z\ \le\
 Z_z(1+.130z^2)+.00175 b\cdot.52(z+b).
\]
In particular \(.99899<d_i<1.00135\) at integer nodes and \(|4(bZ_z-\gamma)/(bd_z)|<.008\) everywhere. To check, use (161.2) with \(1\le u=1/\sigma_z\le1.0051,\ u-1\le.503 bz,\ \tau(u)\le.502,\ \gamma\le.1001\). Its \(D_0\) lies in \(1+[.122,.127]z^2\), using
\(4u/(u+1)^2=1-(u-1)^2/(u+1)^2,\ 0<T_2(u)\le.016\).
The remainder is below \(.0023 z^2\); on the lower side use directly \(D_0\ge1+(.125-.00064-.00158)z^2\). Also \(0\le D_1\le.52(z+b)\).

## 2. Same double contact and the local divided difference

R160's sign proof now uses \(B^2\ge1.99,\ k_z\le.083\), and the enlarged independent intervals \(3.87\le T\le4.041,\ 5.39\le U\le5.66,\ 0\le Z\le.178\) for the three *auxiliary coefficients* in that proof, not the height. The D term there is at most 9.952; the same degree-six Bernstein checks for \(12.5-A\) and \(10.3L-N\) have respective minima at least
\[
  (10.90,.294,.768),\qquad (3.12,.451,.398,3.39).
\]
Since \(2\cdot1.99(3.15,2.55,2.6)>(12.5,9.952,10.3)\), the double-contact argument gives (180.1).

For local adjacent nodes one has
\[
 .05a+.09b\le (d_a-d_\ell)/(a-\ell)\le.13a+.22b.                 \tag{180.4}
\]
Here are details to reproduce the error bounds. In R166 take
\[
 D_*=Z_z[D_0+bD_1-4u(21/2048)z^6]-\gamma[D_1-4uz^5T_3(u)] .
\]
Use only the endpoint errors of R164 at actual integer angles. The two errors divided by \(a-\ell\ge.495a^3\) total at most \(41 a^5+132\gamma a^4\le.0041a+.0133b\) by \(Z_i\le1\). In differentiating \(D_*\), the multiplier on \(Z_z'\) is in \([.999,1.013]\); the terms remaining after \(Z_z D_0'+(b Z_z-\gamma)D_1'\) are at most \(.001 z\) in absolute value. The R164 derivative bounds
\[
 |D_0'-z/4|\le.014z,\qquad |D_1'|\le.54
\]
still hold: with \(u'\le.503 b\), the contributions to the first bound divided by z are at most \(.0013,.0020,.0064,.0021\) in sequence, and the rational bounds on \(T_i,T_i'\) used there hold to \(u=1.0051\). Insert (180.3), using \(\ell\ge.995a\), to get (180.4).

## 3. Interpolating H

Writing \(G_z=1/g_z\) as in R164, its log derivative there gives
\[
 (1+s^2)G_z<4.085,\qquad
 \partial_z\log G_z\ge-1.61a-1.72b .
\]
Indeed \(|w|\le1,\ 0\le w'\le.354b,\ k_z\le.083,\ s+\sigma\ge.995\). For \(s\le.4\) one still has \(w<0,\ G_z\le1.70,\ \partial_z\log G_z\ge-1.02b\). Thus the divided difference of H is bounded below by \(-1.75 b\) for \(s\le.4\), and by \(-7.5(a+b)/(1+s^2)\) thereafter. At \(s=S(x)=\sigma_x\) we also record the partial derivative holding s fixed, including the corresponding one-sided derivatives at knots:
\[
             .04a-.33b\le\partial_x\widetilde H
                               \le.15a-.12b .                      \tag{180.5}
\]
Indeed \(|w|\le.0026,\ .99\le G_z\le1.01,\ .349b\le-B'\le.354b\) give
\(-.005a-.40b\le\partial_z\log G_z\le .010a-.36b\) in R164, and (180.4) suffices.

By R136 and R164, the loss for interpolating \(\delta_z H_z\) is at most \(1.75 b^2s\cdot1.04 x^2V\) for \(s\le.4\). Use \(V\le.0365,\ \delta_x\le-.836\): the same adjustment of \(\widetilde H\) as R166 pays this price, and it stays favorable up to .6. For \(s\ge.4\) the loss is bounded by \(.00157sV/(1+s^2)\). In units of \(G{\cal B}_{1.14}(s)\) this is below .0055 up to one, and .00157 beyond.

## 4. Chord price

In the argument of R163 and V97 §3, on the positive part of \((.5-c_\pm z^2)_+\) (here \(z=s|t|\)), after removing the two Gaussian factors the outward multiplier is still at most one, and the inward multiplier has logarithm at most
\[
 .24z+.0165z^2-z^3/30+(b/s)z
       < .294+(b/s)z.
\]
The cubic bound is by direct differentiation on \([0,2.14]\). Write \(v=z/\sqrt\tau,\ \tau=2s^2/(1+s^2)\). Since \(1-\gamma/(2C)\le e^{-.882b}\) and \(\sqrt\tau/s\le\sqrt2\),
\[
 - .882b+(b/s)z \le .05v^2+10 b^2-.882b\le .05v^2+.012.
\]
Consequently the second derivative of \(Y_z(s)\) in its real **angle** is at least \(-.496\tau^{5/2}/s\) for angles at most .10: in V97's bound the constant is now
\[
 .566\,\Gamma(5/2)\left(1.09+e^{.306}\cdot .95^{-5/2}\right)/4<.496.
\]
The interpolation price divided by \(G{\cal B}_{1.14}\) is at most \(2\cdot .496\cdot1.04\cdot.01\) below one and at most \(2^{5/2}e^{-1.14}<1.81\) times this above one (differentiate in \(s^{-2}\)). Subtracting these and §3's costs from T145's .728 leaves more than .705 for all s. This proves (180.2).