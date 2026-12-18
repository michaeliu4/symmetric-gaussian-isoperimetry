# Rank eleven: projected negative normals and ordinary dual gluing

Independent internal checks of the projection, R44a dependency path and all scalar join/mass margins. The preferred R44a argument uses [ordinary profile gluing](R048-050-SIGNED-FRONTS-AND-DUAL-GLUING.md) rather than the proposed signed recovery at a touching width realization. See [R43](RANK-R043-PRESSURE-INDUCTION-THROUGH-TEN.md) for the preceding induction and elementary interval rules. The statement is a lower bound, not an exact profile.

## R44. Projecting the negative normals, and a conditional eleventh rank

This supplements R43, not its premises. The matrix argument needs the ordinary hypotheses of Reflections R49. Its application to arbitrary positive-curvature **width** contacts below uses the additional signed-test recovery of Reflections R48, as well as R49 and all R43 dependencies.

### Projection lemma

Let \(H-v=\mu\ge1\) with \(v=x\cdot\nu\), and use the notation of Reflections R49:
\[
 T=E\nu\otimes x,\quad M=E\nu\otimes\nu,\quad E x\otimes x=I-M-\mu T,
 \quad b=3-Eq,\quad V=\operatorname{tr}T.
\]
Under R49's signed even stability and cutoff hypotheses, there is **no** indefinite \(T\) with \(V>0\) in ambient dimension \(n\le12\).

Indeed R49 shows that \(T\) could only have exactly two negative directions. Let \(N\) be their span, \(D=-T|_N,\ M_0=M_{NN},\ C=M_{N,N^\perp}\), and denote the eigenvalues of \(M_0\) by \(m\le l\), with \(S=m+l<1\). Put \(A_0=I+2M_0,\ x_0=2/b\). By R49, \(0<b\le3\) and \(D\succeq\mu A_0/b\). Project the vector of negative-direction normals using
\[
                  Y=\nu_N+x_N/(\sqrt3\,\mu).
\]
Crucially \(E Y\otimes\nu_{N^\perp}=C\) because the cross block of \(T\) is zero. Moreover
\[
 E Y\otimes Y
 =M_0+\frac{I-M_0}{3\mu^2}-\left(\frac2{\sqrt3}-\frac13\right)\frac{D}{\mu}
 \preceq c A_0,\quad c=\frac13-\left(\frac1{\sqrt3}-\frac16\right)x_0.
\]
Consequently \(c\ge0\), \(2/3\le x_0\le1/(\sqrt3-1/2)<.81166\) and
\(C^\top A_0^{-1}C\preceq c M_{N^\perp,N^\perp}\) by Cauchy (including \(c=0\)). Substitution into R49.1, discarding the contribution from nonnegative eigenvalues as there, yields
\[
 1\le f(m)+f(l)+x_0+(1-S)c,\qquad f(z)=z^2/(1+2z).                  \tag{44.1}
\]
Also by coordinate Cauchy as in R49, \(t=\langle D e,e\rangle\) along the least \(M_0\) eigenvector satisfies \(t^2\le m(1-m+\mu t)\), \(t/\mu\ge(1+2m)x_0/2\), so
\[
                 x_0\le g(m)=\frac{m+\sqrt{4m-3m^2}}{1+2m}.
\]
The function \(g\) increases through \(m=.32\), since its derivative has numerator proportional to \(\sqrt{4m-3m^2}+2-7m\), positive on that interval. Thus \(m>.14\) as \(g(.14)<2/3\).

Suppose \(S\le.82\). The function \(f(m)+f(.82-m)\) decreases for \(m\le.41\) by convexity, and \(x_0+(1-S)c\) increases in \(x_0\). Now:
* For \(.14<m\le.25\), use \(f(m)+f(l)<.212\), \(x_0\le g(.25)<.768\), \(1-S<.72\). The right side of (44.1) is below \(.212+.768+.72(.019)<1\).
* For \(.25\le m\le.32\), use \(f(m)+f(l)<.1935,\ x_0\le g(.32)<.797,\ 1-S\le.5\). The right side is below \(.1935+.797+.5(.007)<1\).
* For \(.32\le m\le.41\), use \(f(m)+f(l)<.18744\) and maximize the last two terms at \(c=0\), obtaining less than \(.18744+.81166<1\).

Hence \(S>.82\). R49's earlier bound \(b\le2/(1-f(m)-f(1-m))\) implies \(b<2.81\) using \(m>.14\). Thus \(\operatorname{tr} D\ge 2\mu(1+S)/b>1.29\). But \(T_+=T|_{N^\perp}\) has trace \(z=V+\operatorname{tr} D>1.29\); Cauchy would give
\[
 z^2\le(1-S)(n-2-(1-S)-\mu z)<.18(10-1.29)<1.29^2 ,
\]
a contradiction.

### Application to pressure

Assume R48's signed testing at width lower contacts. In dimensions \(3\le n\le11\) on \(W_n<\min(B_1,B_2)\) there is no lower test of positive curvature for \(\mu>1\). Indeed by R47–48 the case \(V>0\) would have indefinite \(T\), now excluded; \(V=0\) is impossible. The case \(V<0\) gives a convex factor, hence a rank at most two by R39, impossible by the slab and disk obstacles. In particular we can take exponent zero above 1.

Run R43 from scratch for \(3\le n\le11\) with the following changes only.

* Add \(p_{11}=3.15\). Use
\[
 H(s)=\rho_{11}(R_{11}(-\min(s,1))),\quad Z(s)=F_{11}(R_{11}(-\min(s,1))).
\]
The tail exponent replacing \(h_{10}\) is \(h_{11}\) below 1 and zero above 1. The same property \(\alpha^{\rm rad}_{p_n}(a_n)=\alpha_n\) and the monotone ratio proof are unchanged. There is now a second downward exponent step at 1 when \(n>3\), treated exactly like the first step by continuous upper approximation. The function \(G_3\) is constant between 1 and \(\sigma_3\).
* In the disk comparison, the interval \(1\le\mu\le1.1\) now has \(G_3-\rho_2(R_2)<.427-.404=.023\). The backward integration loss is below \(.0023\), still below \(.003/1.1\). Elsewhere nothing changes.
* The R43 §5 rules give the following replacements with the same error radii. Here the largest new CDF argument \(z=r^2/2\) remains at most 5.

| n | \(\sigma^*\) | left | right | \(T^*\) | \(D^*\) |
|---:|---:|---:|---:|---:|---:|
|3|1.1197731|−46.9|48.5|.2628105|−.0022535|
|4|.9056365|−7.5|12.0|.2926427|−.0021530|
|5|.8233052|−10.7|4.1|.3146465|−.0020363|
|6|.7618829|−7.4|4.4|.3316381|−.0021049|
|7|.7124700|−2.9|7.0|.3452770|−.0019210|
|8|.6723753|−4.5|3.9|.3564910|−.0020560|
|9|.6380361|−3.8|3.5|.3659393|−.0020505|
|10|.6085738|−4.5|2.0|.3740353|−.0019488|
|11|.5828929|−2.0|3.8|.3810703|−.0017807|

The total join rounding loss is now below \(18\cdot10^{-7}\). The computed centers \(m_{0,11}(0)=.5515715,\ m_{0,11}(.177)=.4998470,\ G_{11}(.177)=.5642839\) again have error radius \(.000005\). Therefore, conditionally on the stated additional inputs,
\[
                        I_{11}(1/2)>.56427>1/\sqrt\pi.
\]
As in R43, this excludes finite-rank attainment of the dimension-free half infimum up to rank eleven. It is not the prescribed-rank sharp value. The projection lemma alone reaches ambient 12, but the scalar obstacle has not been proved to pass the target there. Reflections R50 may allow a separate route to this conclusion replacing R48; it is not assumed here.

### R44a. Preferred replacement of R48 by ordinary minimizers and R50

The same rank-eleven result follows without invoking the signed AC deformation at tangencies. Retain R43's original inputs, ordinary-minimizer stability S1–S7, the ordinary part of Reflections R49 and the width–profile gluing argument of Reflections R50. Use the scalar interior-versus-exterior sphere comparison at the end of Reflections R48 (which is independent of the signed deformation).

For each \(3\le n\le11\) let \(a_*\) be the supremum of the positive pressures realized by ordinary symmetric minimizers of mass in \((0,.5]\) that are **neither exteriors of strips nor exteriors of disks**, allowing free factors. Then \(a_*\le1\). Indeed \(V>0\) with indefinite \(T\) at \(\mu>1\) is excluded by the projection lemma. If \(T\succeq0\) and \(V>0\), S7 forces an interior sphere excluded by the elementary pressure comparison. The case \(V=0\) is impossible by ordinary centered dilation, \(Q(v)=-2E v^2-\mu V\ge0\), since \(v\equiv0\) would give a conical regular interface with nonzero constant mean curvature. For \(V<0\), S6 applied to the complement gives a compact smooth convex factor up to splitting; R39 and \(\mu>1\) force its rank to be at most two. Rank one is the excluded strip, and rank two the excluded disk by the same classification as R43.

Put \(\widehat W_n(\mu)=\max_{0\le v\le1/2}(I_n(v)-\mu(v-1/2))\). If the defining pressure set for \(a_*\) is empty, at every differentiability mass \(v\in(0,.5)\) an ordinary minimizer has positive multiplier and thus is a strip or disk. By continuity \(I_n\) is the pointwise smaller of the two exterior perimeters on this interval. Equivalently \(I_n(v)=\min\{\rho_i(F_i^{-1}(1-v)):i=1,2\}\). In this case it is enough to note that \(W_n(0)=\rho_n(\sqrt{n-1})\) and \(\widehat W_n(0)=I_n(.5)\) may differ, so one should **not** substitute \(\widehat W_n\) at zero blindly. Instead this empty case is impossible: the exterior disk has perimeter \(\sqrt{\log 2/2}>.5887\) at half, the strip even larger, while \(W_n(0)\le\rho_3(\sqrt2)=2\sqrt{2/\pi}/e<.588\) and \(I_n(.5)\le W_n(0)\). The strip inequality at half follows already from \(\Phi^{-1}(.75)<.7\).

Otherwise \(0<a_*\le1\). Use \(W_n^*=W_n\) on \([0,a_*]\), \(\widehat W_n\) thereafter. As in R50 the two agree at \(a_*\) by continuity and equality at each realized pressure. Above \(a_*\), on any interval where \(\widehat W_n<\min(B_1,B_2)\), this dual is affine: two distinct maximizing masses would enclose a differentiability mass whose multiplier is in that interval. This is impossible because a strip or disk minimizer would attain the corresponding \(B_i\). Thus in R43–44 use \(W_n^*\) in place of \(W_n\):
* \(W_n^*>\mu/2\) by ordinary Gaussian isoperimetry, it is \(1/2\)-Lipschitz, and it equals \(B_1\) eventually by R50's final affine-tail argument (beyond \(1.1\) the slab obstacle is lower).
* On the strict open set of §4 a positive-curvature lower test must be at \(\mu\le a_*\). It is then automatically a lower test of the original \(W_n\), also at \(a_*\) because \(W_n\ge W_n^*\) with equality there. At a split convex contact of rank \(3\le j<n\) we therefore have \(W_n^*=W_n\ge W_j\ge W_j^*\ge L_j\ge L_{n-1}\), impossible in that open set.
* This gives exactly the same exponent bound as in R44 above, including zero for \(\mu>1\), without any new slope discontinuity. In fact the lower tests at \(a_*\) just discussed already suffice for the coordinate concavity criterion; equivalently R50 gives no derivative jump there.

All scalar estimates and the endpoint comparison of R44 are unchanged. Thus \(W_n\ge W_n^*\ge L_n\), which gives the stated conditional rank-eleven exclusion under the alternative dependency chain. In particular no signed-test assertion at a touching width interface is needed beyond R47's dilation procedure.
