# R52. Rank-aware gluing and conditional pressure induction through rank fifteen

Assume R43–44a's width, ordinary stability, gluing and contact inputs, the ordinary indefinite exclusion of Reflections R57 at \(\mu\ge .86\), and the rank-three corrected cost bound
\[
               W_{\rm core}=P-\mu(m-.5)>B_2(\mu)
               \qquad(.913<\mu\le1)
\]
for compact convex exterior cores of ordinary minimizers. This last bound is supplied above .932 by Reflections R55 and R58 and below .932 by the internally checked Reflections R60 using Rank R51; this scalar calculation assumes those inputs and does not independently establish them. No new recovery of sign-changing fronts is used. As before this extension excludes finite ranks from dimension-free half attainment; it does not identify the minimizing shape or sharp perimeter at a fixed dimension.

**A sharper gluing point.** At each \(3\le n\le15\), call an ordinary minimizer inherited if it is the exterior of a smooth compact convex factor of rank strictly less than \(n\) times free space, including the exterior strip. At any positive pressure of such a minimizer of mass at most \(1/2\) we have
\[
 W_n=\widehat W_n\ \ge\ \min(B_1,B_2,L_{n-1})
 \tag{52.1}
\]
assuming R43's induction for the lower ranks. Indeed the first equality is Reflections R50. The rank-one and rank-two cases give exactly \(B_1,B_2\) respectively. At rank \(3\le j<n\) recover the quotient signed-distance sweep, as in (43.2), to get \(W_n\ge W_j\ge L_j\ge L_{n-1}\).

Choose a half minimizer with nonnegative multiplier \(\mu_0\), using complementation if necessary. Its multiplier is \(<.86\): otherwise the ordinary inward normal estimate in Reflections R36 gives
\[
 \tfrac12\le I_n(.5)\int_0^\infty e^{-.86t-t^2/2}\,dt
 <.588\cdot .708<.5,
\]
since \(I_n(.5)\le W_n(0)\le\rho_3(\sqrt2)<.588\) and the integral equals \((1-F_1(.86))/\rho_1(.86)<.708\).

Let \(a_*\) be the supremum of \(\{\mu_0\}\) together with the positive pressures of **noninherited** ordinary minimizers at masses \(\le1/2\). Put \(b_3=.913\), \(b_n=2/\sqrt{n+1}\) for \(n\ge4\). We have \(a_*\le\max(b_n,.86)\). Indeed above .86 only the convex exterior branch survives by R57 and the orientation arguments of R44a. For \(n\ge4\) a noninherited realization on this branch is full-rank so Reflections R39 gives \(\mu\le b_n\). In rank three that cap is 1, and above .913 the corrected cost bound contradicts \(W_n\le B_2\).

Set \(W_n^*=W_n\) through \(a_*\), and \(\widehat W_n\) thereafter. The two values agree at \(a_*\) by Reflections R50 and continuity, including \(a_*=0\) since \(W_n(\mu_0)=I_n(.5)=\widehat W_n(\mu_0)\). Above \(a_*\), this curve is locally affine on
\[
 \mathcal O_n=\{W_n^*<\min(B_1,B_2,L_{n-1})\}.
\]
Two distinct maximizing masses on a subinterval would force a differentiability mass between them with multiplier in that subinterval, contradicting (52.1). Consequently on \(\mathcal O_n\) each positive-curvature lower test of \(W_n^*\) touches \(W_n\) and has pressure at most \(\max(b_n,.86)\). All split convex contacts are excluded by R43 §4. Thus R43's coefficient can be taken to be \(\alpha_n\) through \(b_n\), then \(h_{15}(\mu)\) if \(b_n<\mu\le .86\), then zero for \(\mu>\max(b_n,.86)\). For \(n=3\), the cap .913 on the test pressure itself (not on arbitrary width realizations) justifies dropping directly from \(\alpha_3\) to zero. This sharpens the earlier common tail, retaining the same original induction order. The half pressure included in the gluing definition avoids reliance on an empty-supremum convention.

**Joins.** In R43 §2, §5 take
\[
 H(s)=\rho_{15}(R_{15}(-\min(s,.86))),\quad
 Z(s)=F_{15}(R_{15}(-\min(s,.86))),
\]
and
\[
 (p_3,\ldots,p_{15})=(2.4998,\ 2.8413,\ 3.1052,\ 3.3233,\ 3.5094,\ 3.6716,\ 
 3.815,\ 3.9434,\ 4.0593,\ 4.1649,\ 4.2617,\ 4.3509,\ 4.4335).
\]
The overlaps \(a_{n-1}<b_n<\sigma_n<b_{n-1}\) hold for \(4\le n\le15\); notably \(a_3<.866<b_4<\sigma_4<.905<.913\). All \(G_n/G_{n-1}\) increase until joining, as in R43, since the common tail exponent is at most \(1/2\). The convexity in the transformed coordinate on inherited arcs follows as well: until \(b_n\) these arcs have not begun; afterwards their exponent is at least the common tail exponent. For \(n=3\) use \(G_3(.913)<.45356<.46382<\rho_2(R_2(.913))\), and \(G_3/\rho_2(R_2)\) increasing to .913. On \([.913,\sigma_3]\) use the tangent to \(B_2\) at .95:
\[
 B_2-L_3>.45259-.45356+.913(.28783-.28609)>.00061 .
\]
Above \(\sigma_3>1\), \(L_3=B_1\le B_2\) as in R48. This proves the disk comparison, including backward propagation as in R43 §3.

Use the enclosure conventions of R43 §5 (the R48 series through term 48 suffices, \(z\le7\)); \(J_n<.994,\ M_n<.599\), and accumulated join error is below \(26\cdot10^{-7}\).

| n | \(\sigma^*\) | left | right | \(T^*\) | \(D^*\) |
|---:|---:|---:|---:|---:|---:|
|3|1.0628748|−46.0|50.4|.2878387|−.0000402|
|4|.9041168|−15.2|39.8|.2905320|−.0000400|
|5|.8331326|−5.6|8.6|.3117985|−.0000398|
|6|.7679187|−4.1|7.1|.3284033|−.0000399|
|7|.7169663|−2.8|6.5|.3417878|−.0000401|
|8|.6754138|−3.3|4.6|.3528552|−.0000399|
|9|.6405480|−3.4|3.5|.3621957|−.0000401|
|10|.6106811|−3.6|2.4|.3702114|−.0000399|
|11|.5846914|−3.5|1.9|.3771857|−.0000402|
|12|.5617874|−1.5|3.3|.3833244|−.0000401|
|13|.5413943|−2.4|2.0|.3887811|−.0000400|
|14|.5230787|−2.2|1.9|.3936725|−.0000399|
|15|.5065066|−1.7|2.1|.3980896|−.0000400|

All \(D_n<0\). The ratio-minimum argument of R43 §4 therefore gives \(W_n\ge W_n^*\ge L_n\) for these ranks. The final enclosures of radius .000005 have centers
\[
 m_{0,15}(0)=.5438443,\qquad m_{0,15}(.1518)=.4999720,\qquad G_{15}(.1518)=.5642050 .
\]
Hence under the stated inputs \(I_{15}(.5)>.564199>1/\sqrt{\pi}\), by the same first-arc minimum argument.


Audit: independent reads checked the width/dual gluing at both positive and zero endpoints, ordinary-pressure exclusions, transform cap, disk tangent and all thirteen scalar-join enclosures. The geometric and analytic contacts in the established earlier width framework remain explicit dependencies. No nonattainment assertion about rank sixteen or exact prescribed-rank half values follows.
