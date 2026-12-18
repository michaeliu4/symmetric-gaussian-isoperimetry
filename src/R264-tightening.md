# R264. One consequential reciprocal estimate

Use R263-moving-cost, S-OPTION-24 and T263a, then G307. For the same positive contact, \(.18\le b\le.20\), we have
\[
 y>.78,\quad 1-y>.607\gamma D,\quad D<.280,\quad
 \gamma<.65,\quad\lambda<.33,\quad \kappa<.50.
\]
We sharpen this directly to
\[
 D<.188,\qquad \gamma<.585,\qquad \lambda<.30,\qquad t<.61.        \tag{264.1}
\]
Only the mechanism of R263 is needed, at one fixed scalar choice; no new spectral or pressure premise is assumed.

First use \(g=.493,e=.020\) in S23's size bound as in R263 §1. With \(\ell=.60,\ \gamma_0=.65\) this gives \(D<.243924\). We can therefore take \(g=.494\), as
\([2+.04(2+.244\cdot.33)]g-.12g^2<1\).
Use
\[
 d_0=.244,\ \omega=.171,\ h=.152,\ \rho=.352,\ K=1.064,\quad
 m=.178,\quad n_0=.166,\quad R=.355 .
\]
Then the estimates (263.2) hold. Indeed \(r_0=.18612\), the translated cube comparison clears by \(>.0018\) and the top summand clears by \(>.000137,.000365\) respectively at \(y=.78,1\). Also \(K(1-ed_0)>1+\rho h\), \(\|N\|\le1.011\rho^2+ed_0<.14\). In the midpoint estimate use \(L_1=.0263,\ L_2=.00843,\alpha=.10\) and \((1-g)b\le.1012\); the larger norm bound is \(<.177\). The cost \(V\) is at most .027176, so \(\sqrt V<n_0\). The Sylvester correction gives
\[
 \|L_0-U\|\le[1.011K\rho/4+.20/.86]ed_0<.00161.
\]
In particular \(\|L_0\|\le R,\ \operatorname{Sym}L_0\succeq .465 b I\), and the extra charge in \(\|(L_0-aI)\nu\|_2/\sqrt D\) is at most \(.20e\sqrt{.244(.14)}/.86<.001\) relative to \(n_0\).

Apply R263 §2 with \(s=.010\) and replace .435 by .465 in \(B_1\). The resulting \(B_1,C_1\) are \(<.02304,.01242\), respectively. Retain the actual \(\gamma\) in \(V,\ .042\gamma\) and \(.20s(\kappa+\gamma)\). Since \(.20(.352+.20g)+.042+.002>.134\), (263.3) becomes
\[
 X\ge \gamma-E,\quad
 E=.05678-.134(.65-\gamma)-.0315\lambda+.01242\sqrt{\lambda/2},
\]
where \(.042+.78(.18)^2/2-.02304>.0315\). If \(\gamma\ge .585\), apply the T223.2 tangent at \(\lambda=\gamma/2\) as in R263. The square completion costs less than \(.0315^2(.65)\sqrt{.65/2}/4<.0001\). But
\[
 \gamma-\sqrt{\gamma/2}-.05678+.134(.65-\gamma)
        +.0315\gamma/2-.01242\sqrt{\gamma/4}-.0001>0
\]
already at .585 (margin \(>.00046\)) and increases. This is impossible.

Now if \(\lambda\ge.30\), T225 gives
\[
 \lambda\le.25125+E\le.25125+.05678-.134(.065)-.0315(.30)+.01242\sqrt{.15}<.30,
\]
as the right side is decreasing in \(\lambda\) there. Finally the size comparison at \(.585,.607,g=.494,e=.020\) gives \(D<.187125\). T262 at .61 has right side \(<.6095\), proving (264.1).