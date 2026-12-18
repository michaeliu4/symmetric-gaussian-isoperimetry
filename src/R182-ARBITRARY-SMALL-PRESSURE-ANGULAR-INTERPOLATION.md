# R182. Perturbative angular interpolation at arbitrary small pressure

Use R180 notation, but assume only
\[
  0\le b\le .001,\qquad c=\pi^{-1/2}\le C\le c+.3b^2,\qquad
  \gamma=b,\qquad 0<x\le .012.
\]
No selected knot, active-height equality or node sign is assumed. With \(A=4/[h(h+\sqrt2)]\), \(h=\sqrt{1+s^2}\), the R180 angular multiplier \(\widetilde H=\overline{d_z G_z}+.001 b^2 s\theta(s)\), \(G_z=1/g_z\), satisfies
\[
 |\widetilde H-A|<.00035,\qquad
 |\partial_s\widetilde H-A'|<.0005,
 \quad
 |\widetilde H(S(x),x)-A(S(x))|<.00003,\quad
 |\partial_x\widetilde H(S(x),x)|<.00214.                    \tag{182.1}
\]
Here \(S(x)=\sigma_x\), the last derivative holds s fixed, one-sided values are allowed at corners, and θ is as in R180.

Indeed, \(\ell\le z\le a\le.01201\) for adjacent nodes about x. Apply (180.3)'s derivative proof directly. At zero,
\[
  Z_0=[C\sqrt\pi-b\sqrt\pi(\Phi(b/\sqrt2)-1/2)]e^{b^2/4}
   \in 1+[-.251,.784]b^2.
\]
Integrating \(-.172 z+.109 b\le Z_z'\le-.147 z+.17 b\) and maximizing the resulting upper quadratic yields
\[
 1-.0000127< Z_z<1+.000001.
\]
By R180 §1's (161.2) bound, now with \(|b Z_z-\gamma|\le.0000127 b\),
\[
 d_z= Z_z (1+[.120,.130]z^2) \ \pm\ .0000127b\cdot.52(z+b).
\]
Keeping the positive quadratic term against \(-.086z^2\) gives \(1-.000001<d_z<1+.000020\). R180 §§2–3 carry over verbatim for (180.4)–(180.5): the factor \(Z_i\le1.000001\) instead of 1 on the endpoint expansion in R164 is absorbed since \(2\cdot4\cdot1.0051\cdot(5/2)\cdot1.000001/.495<41\); the other coefficient \(2\cdot4\cdot 1.0051\cdot16\cdot.502/.495<132\). Thus \(|\partial_x\widetilde H|\le.15a+.33b<.00214\) at the requested radius.

For the radial estimates R160 gives
\[
 G_z/A=(1+[(zb)^2-k_z w]/4)\frac{h+\sqrt2}{h+B}
             (1+bz/(s+\sigma_z))^{-1},
 \qquad B=\sqrt{1+\sigma_z^2},\quad w=1-B/h.
\]
Here \(k_z<.00049,\ 0\le\sqrt2-B<.0000043,\ |w|\le1,\ |\partial_s w|\le.545\).
Consequently \(|G_z/A-1|\le.000139\) and \(|\partial_s(G_z/A)|\le.00009\): the three product-rule summands are bounded respectively by .000067, .000001 and .000013. At \(s=S(x)\), \(|w|<.000004\); the second and third factors differ from 1 in opposite directions, giving \(|G_z/A-1|\le.0000062\). Use \(A\le1.658,\ |A'|\le1.658\) globally, \(A(S(x))<1.00002\), and the correction and its slopes bounded by \(4\cdot10^{-9}\), to get (182.1).
