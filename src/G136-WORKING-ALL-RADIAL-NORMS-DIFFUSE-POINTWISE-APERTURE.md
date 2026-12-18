# G136. All radial norms at a diffuse positive-pressure knot, by exact centering

Use G135 notation, assumptions (135.1), ordinary even volume stability and central symmetry. Then
\[
 \boxed{\qquad p=\kappa_{\max}/|A|\le .1\ \text{everywhere}
  \quad\Longrightarrow\quad E Y\le1 .\qquad}                       \tag{136.1}
\]
There is **no radial norm restriction** and no unused-line hypothesis. Equality on a connected essential chamber requires a centered sphere. In particular, by B061 and T131–133, a positive maximizing knot at \(0<b\le.065\) must have **some** point where \(p>.1\). This does not exclude such points. The angular calculations use R160–164 and T137/R116 as in G135. Only the simple ordinary-stability identities of T124 through (124.2) are needed.

## 1. The nodal multiplier

Put \(r=7/8,\ l=1/(2+r)=8/23,\ \sigma=\sigma_z,\ D_z=d_z/Z_z\) at each integer node \(z\le.1\). Use the piecewise-linear interpolation M of
\[
                    M_z=\sigma^r(D_z-l\sigma^2).
\]
Then
\[
 .998\le D_z\le1.003,\qquad M\ge.64,\qquad |M'|\le.065 .          \tag{136.2}
\]
Here are the details on the unequal nodal heights. In the modal estimate of G135 keep \(\pi^{-1/2}e^{.01/12}<.56466\), giving \(Z_z>.989\). R161 applied with weight \(\gamma/Z_z\le .0661\) gives the D bounds. The R164 recurrence for the normalized derivative now uses \(D_*(z)\) there with \(\gamma\) replaced by \(\gamma/Z_z\) at each endpoint. For **fixed** such tilt, its bounds use only \(.94b\le\gamma/Z_z\le1.06b\); the two endpoint error bounds are uniform, using the larger normalized tilt in both. The variation in the normalized tilt adds less than .0004 to the divided-difference bound. Indeed the T131 formula
\(Z=(C-\gamma/2)Y^{\rm tot}+\gamma D^{\rm ext}\) with pressure curvature \(\xi=z\sigma_z\) gives \(|Z'|\le.57\cdot.032+.06526\cdot.71<.065\) from T131 §§B–C (the estimates are also in R165). Here \(0<\xi'\le1,\ |\partial_\xi Y^{\rm tot}|<.032\) by the digamma bounds, and \(D^{\rm ext}_\xi\le\int_0^\infty (bt^2/2+t^3/3)e^{-t^2/2}\,dt<.71\). Hence the divided difference of \(\gamma/Z_z\) has magnitude at most .0044 by the endpoint lower bounds; its coefficient in \(D_*\) is bounded by \(.51(z+b)+4(1.0033)z^5\cdot.05<.085\). Thus \(|\Delta D_z/\Delta z|\le .28\cdot.1+.05\cdot.065+.0004<.032\) by the estimates for (164.2). The contribution to \(M'\) from varying \(\sigma\) with D fixed is
\[
 -\frac{b\sigma^r}{\sqrt{4+b^2z^2}}(rD-\sigma^2),
\]
in magnitude below .0325, proving (136.2).

## 2. Cancellation of the volume constraint

Use the smooth \(\sigma_x\) at the actual x (not interpolated), and set
\[
 f=s-\sigma_x,\quad P=s^{-1-r}M(x)+ls,\quad q=s^2,\quad Q=Eq,\quad X=1-Q .
\]
The centered stability inequality for f implies
\[
 E|\nabla f|^2\ge E(1+q) f^2-\frac{[E(1+q)f]^2}{1+Q},
\]
by minimizing the weighted square over arbitrary constant shifts. The useful identity is
\[
 E(1+q)f=E(s\delta)-E(f^2/\sigma_x)=E(K/s)-E(f^2/\sigma_x).           \tag{136.3}
\]
Indeed \(\delta=(s-\sigma_x)(s+1/\sigma_x)\) and integrate the drift of s.

Both nonnegative quantities in the difference are small on average. As in G135 put \(k=33/17,\ K\ge k|\nabla s|^2\). Integrating \(\mathscr D\log s\) gives \(E\delta=E[(K-|\nabla s|^2)/s^2]\ge0\). T124's ordinary centered-dilation test gives \(X\ge0\), hence \(X\le b E sx\le.0065\). Write \(J=Es^3,\ m=Es\). The first inequality of (124.2) gives \(J-m\le\sqrt{Xb E\operatorname{tr} A^3}\le.0065\sqrt J\) since \(x\le.1\). Thus \(J<1.007\), \(E(K/s)=J-m+bE qx<.0131\), and \(E(s-1)^2\le E[(1+s)(s-1)^2]=J-m+X<.0131\). As \(\sigma_x\ge.99675\), \(E(f^2/\sigma_x)\le(\sqrt{.0131}+.00325)^2/.99675<.014\). Squaring the difference in (136.3) gives
\[
                 E|\nabla f|^2\ge E(.98+q)f^2-.014 E(K/s).            \tag{136.4}
\]

Integration of \(\mathscr D s\) against P gives
\[
 E\delta sP-E|\nabla f|^2
 =E\left[\frac PsK+(P_s-1)|\nabla s|^2+
 (P_x+2\sigma'_x)\nabla x\cdot\nabla s-(\sigma'_x)^2|\nabla x|^2\right]
 \ \ge\ .016 E(K/s).
\]
In detail \(s|\nabla x|\le.15\sqrt K\) by G135. Dividing the pointwise bracket by K where positive and using (136.2), \(P_s-1<0\), yields at least
\[
 s^{-2-r}\left[.64(1-(1+r)/k)-.15\cdot.065/\sqrt k\right]
 +l-(1-l)/k-\frac{.15\cdot.065}{\sqrt k\,s}
 -\frac{(.15\cdot.0325)^2}{s^2}
 \ge .0148s^{-2-r}+.01185-.007/s-.000024/s^2 .
\]
This exceeds \(.016/s\): multiply by s; for \(s\le1\) absorb the last cost into the first term and use the decreasing sum \(.01477s^{-1-r}+.01185s\); for \(s\ge1\) use \(.0148s^{-2}+.01185s\ge3(.0148\cdot .01185^2/4)^{1/3}\).
Consequently
\[
                  E[\delta sP-(.98+q) f^2]\ge .002 E(K/s).          \tag{136.5}
\]

## 3. Radial inequality at each integer node

We prove, writing \(t=s/\sigma\), \(\lambda=\sigma^2\in[.9935,1]\), \(\delta_z=s^2+bsz-1=(t-1)(1+\lambda t)\),
\[
 4(1-Y_z(s))-\delta_z(s^{-r} M_z+ls^2)+(.98+q)(s-\sigma)^2
 \ \ge\ .01(1+t)(t-1)^2 .                                         \tag{136.6}
\]
R160, applied as in G135, gives
\[
 4(1-Y_z(s))\ge4(1-Y_z(s)/Z_z)
 \ge D_z[(1+\lambda)^2w/\lambda-Lw^2],
\quad
 w=1-1/H,\ H=\sqrt{\frac{1+\lambda t^2}{1+\lambda}},\
 L=3.15z^2+2.6bz+2.55b^2\le.06 .
\]
Here \(|w|\le.55|t-1|\) by differentiation (maximum derivative at \(t=1/\sqrt{2\lambda}\)). Put \(H_0=\sqrt{(1+t^2)/2}\), \(A=D_z(1+\lambda)/2\in[.99,1.01]\). Since \(H-H_0\) has sign opposite \(t-1\),
\[
 \frac{(1+\lambda)^2}\lambda w
 =\frac{(1+\lambda)(t^2-1)}{H(H+1)}
 \ge 2(1+\lambda)(1-1/H_0).
\]
Further \((1+\lambda)(t^2-1)/2-\delta_z=(1-\lambda)(t-1)^2/2\), and \(\lambda\delta_z(t^2-t^{-r})\le(t^2-1)(t^2-t^{-r})\) on both sides of 1. Thus the left side of (136.6) is at least
\[
 A[4(1-1/H_0)-(t^2-1)t^{-r}]
 -l(t^2-1)(t^2-t^{-r}) + (.95+.986t^2)(t-1)^2 .
\]
Indeed \(.98\lambda-.06(1.003)(.55)^2>.95,\ \lambda^2>.986\).

For a short purely algebraic verification, \(H_0\ge Q_0/[10(1+t)]\), where \(Q_0=7t^2+6t+7\), by subtracting \((1+t)/2\) and rationalizing with \(H_0\le(1+t)/\sqrt2\). The coefficient of \(t^{-r}\) is \(-(A-l)(t^2-1)\). For \(t\ge1\) replace \(t^{-r}\) by the upper bound \((7+t)/(8t)\), and below 1 by the lower bound \(8/(1+7t)\), by weighted arithmetic and harmonic means applied to \(t^{1/8}\). Write these fractions as N/D. After subtracting the target and multiplying by \(Q_0D/(t-1)^2\) the polynomial is
\[
 F(t)=\frac{A[4(Q_0-10(1+t))D-(t^2-1)NQ_0]-l Q_0(t^2-1)(t^2D-N)}
 {(t-1)^2}+Q_0D[.95+.986t^2-.01(1+t)].
\]
For \(A=.99,1.01\), respectively, the coefficients in increasing powers of y are bounded below as follows (rounded down):
\[
\begin{array}{c|rrrrrr}
 F(1+y),\ t\ge1,\ .99&10&6&226&332&169&35\\
 F(1+y),\ t\ge1,\ 1.01&10&4&224&332&169&35\\
 (1+y)^5 F(1/(1+y)),\ t\le1,\ .99&10&24&231&340&184&30\\
 (1+y)^5 F(1/(1+y)),\ t\le1,\ 1.01&10&28&241&351&190&31
\end{array}
\]
The affine dependence on A proves (136.6) throughout. No subdivision of ranks or norm sizes is needed.

## 4. Angular interpolation

Interpolate (136.6) at x between adjacent available nodes \(a,\ell\) as in G135, with \(\theta=(a-x)(x-\ell)\le(.0005)^2/4\). The covariance of \(\delta_z\) with \(s^{-r}M_z\) costs at most \(.065^2 s^{1-r}\theta\). The cost in replacing \({\rm lin}_x(s-\sigma_z)^2\) by \(f^2\) is at most \(.00106(2+s)\theta\), before multiplying by \(.98+q\), since \(|\sigma'_z|\le.0325,\ |\sigma''_z|\le b^2/4\). Thus the total cost is below \(.012(1+s^3)\theta\) when \(\theta>0\). Off \([.98,1.02]\), \((1+t)(t-1)^2\ge.0002(1+s^3)\) at each node by \(t=s/\sigma\), so the radial reserve pays this cost, using the primal chord alone. Inside, use the R163 stronger chord with \(4({\rm lin}_xY_z-Y)\ge.710V,\ \theta\le1.04x^2V\), which more than suffices. Hence \(4(1-Y)\ge\delta sP-(.98+q)f^2\) everywhere. Combine with (136.5). The strictness or \(K=0\) and a farthest-point argument gives the equality statement as in G135.

**Independent checks.** Reflections and the coordinator cold-passed the exact volume centering, ordinary stability, pointwise Kato budget, unequal nodal heights and spectral interpolation. The coordinator independently reproduced all four rational power-coefficient arrays in (136.6) (smallest coefficient 4.0469565...). The normalized pointwise curvature cutoff is a genuine hypothesis, not implied for all convex minimizers.
